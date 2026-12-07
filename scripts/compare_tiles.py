#!/usr/bin/env python3
"""Compare the rasterio and terrio tiles with each other and with the source DEM.

For every tile of the scheme the script checks:

- grid: the tile has the scheme's CRS, edges and cell size exactly, and nodata -9999
- format: a valid Cloud Optimized GeoTIFF under rio-cogeo's rules and GDAL 3.13's
  rules (terrio.validate_cog), band statistics stored, file size under 3 GB
- accuracy: the tile against an independent reference computed here from the
  source DEM with numpy.
  - cut (same cell size, same grid): a direct read of the source window. Must
    match exactly, nodata included.
  - downsample (tile cells hold whole source cells, e.g. 100 ft from 4 ft): this
    script's own version of GDAL's widened bilinear kernel, a triangle weight that
    reaches one tile cell on each side of the tile cell centre, with nodata cells
    left out and the weights renormalised. A cell is nodata unless its valid source
    cells carry more than half of the kernel weight, as in GDAL.
  - resample (grids offset, e.g. the 100 ft v3 DEM onto the origin-anchored grid):
    bilinear interpolation of the four source cells around each tile cell centre,
    at every cell whose four neighbours are valid. Cells next to the DEM edge,
    where a neighbour is nodata, are counted separately.
- agreement: rasterio tile against terrio tile, cell by cell, and their nodata masks
- coverage: valid cells in all tiles against valid cells in the source DEM

It also measures what resampling did to the values: for down-sampled tiles the
difference from the plain average of the source cells inside each tile cell, and
for re-gridded tiles the difference from the source cell that contains each tile
cell's centre.

Tiles are read in strips of rows, so 4 ft tiles of 24,576 x 24,576 cells fit in
memory. Timing comes from each tiler's tile_report.csv and run_time.txt.
"""

from __future__ import annotations

import argparse
import csv
import math
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import rasterio
import terrio
from rasterio.windows import Window

sys.path.insert(0, str(Path(__file__).resolve().parent))
from tiling_common import (NODATA, Tile, load_tiles, output_path, relation,  # noqa: E402
                           same_horizontal_crs, scheme_crs_wkt)

STRIP = 2048  # rows read at a time
METHODS = ("rasterio", "terrio")


def check_file(path: Path, tile: Tile, crs_wkt: str) -> dict:
    """Grid, CRS, nodata, statistics, COG layout and size of one tile file."""
    with rasterio.Env(GTIFF_REPORT_COMPD_CS=True), rasterio.open(path) as d:
        t = d.transform
        tile_wkt = d.crs.to_wkt()
        grid_ok = (d.width == tile.width and d.height == tile.height
                   and same_horizontal_crs(crs_wkt, tile_wkt)
                   and t.a == tile.res and t.e == -tile.res and t.b == 0 and t.d == 0
                   and t.c == tile.xmin and t.f == tile.ymax)
        vertical_ok = "NAVD88" in tile_wkt
        tags = d.tags(1)
        nodata_ok = d.nodata == NODATA
        dtype = d.dtypes[0]
    cog_rio, err_rio, _ = terrio.validate_cog(str(path))
    cog_gdal, err_gdal, _ = terrio.validate_cog(str(path), profile="gdal")
    stats = {k: float(tags[f"STATISTICS_{k}"]) for k in ("MINIMUM", "MAXIMUM", "MEAN", "STDDEV")
             if f"STATISTICS_{k}" in tags}
    return dict(grid_ok=grid_ok, vertical_ok=vertical_ok, nodata_ok=nodata_ok and dtype == "float32", _stats=stats,
                stats_ok=all(k in tags for k in ("STATISTICS_MINIMUM", "STATISTICS_MAXIMUM",
                                                  "STATISTICS_MEAN", "STATISTICS_STDDEV")),
                cog_ok=bool(cog_rio and cog_gdal), cog_errors="; ".join(err_rio + err_gdal),
                bytes=path.stat().st_size)


def source_strip(src, tile: Tile, r0: int, r1: int, pad: int):
    """Source cells around tile rows r0:r1, as float64 with NaN for nodata.

    Returns the array and the source (row, col) of its first cell.
    """
    sx0, sy0, sres = src.transform.c, src.transform.f, src.transform.a
    col0 = math.floor((tile.xmin - sx0) / sres) - pad
    col1 = math.ceil((tile.xmax - sx0) / sres) + pad
    row0 = math.floor((sy0 - (tile.ymax - r0 * tile.res)) / sres) - pad
    row1 = math.ceil((sy0 - (tile.ymax - r1 * tile.res)) / sres) + pad
    win = Window(col0, row0, col1 - col0, row1 - row0)
    a = src.read(1, window=win, boundless=True, fill_value=src.nodata).astype("float64")
    a[a == src.nodata] = np.nan
    return a, row0, col0


def triangle_pass(a: np.ndarray, valid: np.ndarray, centres: np.ndarray, k: int, axis: int):
    """One direction of the widened bilinear kernel.

    centres are the tile cell centres in source-cell units along the axis, measured
    from the first source cell's leading edge. A source cell at distance d (in tile
    cells) from a centre gets weight max(0, 1 - |d|), so the kernel reaches one tile
    cell (k source cells) on each side. Returns the weighted sums of the values and
    of the weights of valid cells.
    """
    base = np.floor(centres).astype(int)
    num = 0.0
    den = 0.0
    for o in range(-k - 1, k + 2):
        idx = base + o
        w = np.clip(1.0 - np.abs((idx + 0.5 - centres) / k), 0.0, None)
        if not w.any():
            continue
        vals = np.take(a, idx, axis=axis)
        m = np.take(valid, idx, axis=axis)
        shape = (-1, 1) if axis == 0 else (1, -1)
        num = num + vals * w.reshape(shape)
        den = den + m * w.reshape(shape)
    return num, den


def reference(src, tile: Tile, r0: int, r1: int, rel: str):
    """Independent reference for tile rows r0:r1.

    Returns (ref, aux, src_valid):
    - ref is the expected tile value, NaN where it cannot be computed.
      cut: the source cell. resample: bilinear interpolation of the four source cells
      around the tile cell centre, NaN unless all four are valid. downsample: the
      widened bilinear kernel GDAL uses when the output cells are larger (a triangle
      reaching one tile cell on each side of the centre), with nodata cells left out
      and the weights of the valid cells renormalised.
    - aux is the value the tile is measured against to show the effect of resampling:
      the source cell containing the centre (resample), or the average of the source
      cells inside the tile cell, NaN if any is nodata (downsample).
    - src_valid is the number of valid source cells inside these tile rows.
    """
    sx0, sy0, sres = src.transform.c, src.transform.f, src.transform.a
    rows = np.arange(r0, r1)
    cols = np.arange(tile.width)
    x = tile.xmin + (cols + 0.5) * tile.res
    y = tile.ymax - (rows + 0.5) * tile.res

    if rel == "downsample":
        k = int(round(tile.res / sres))
        a, row0, col0 = source_strip(src, tile, r0, r1, pad=k + 2)
        valid = np.isfinite(a)
        a0 = np.where(valid, a, 0.0)
        cy = (sy0 - y) / sres - row0  # centres in source-cell units from the strip's top edge
        cx = (x - sx0) / sres - col0
        num_y, den_y = triangle_pass(a0, valid.astype("float64"), cy, k, axis=0)
        # the second pass needs the row sums of values and of weights separately
        num, _ = triangle_pass(num_y, np.ones_like(num_y), cx, k, axis=1)
        den, _ = triangle_pass(den_y, np.ones_like(den_y), cx, k, axis=1)
        # GDAL gives a cell a value only when valid source cells carry more than half of
        # the kernel weight; otherwise the cell is nodata (found from the tiles, see README)
        ones = np.ones_like(a0)
        tot_y, _ = triangle_pass(ones, ones, cy, k, axis=0)
        tot, _ = triangle_pass(tot_y, np.ones_like(tot_y), cx, k, axis=1)
        with np.errstate(invalid="ignore", divide="ignore"):
            ref = np.where(den > 0.5 * tot, num / den, np.nan)
        top = int(round((sy0 - (tile.ymax - r0 * tile.res)) / sres)) - row0
        left = int(round((tile.xmin - sx0) / sres)) - col0
        inner = a[top: top + len(rows) * k, left: left + tile.width * k]
        block = inner.reshape(len(rows), k, tile.width, k).mean(axis=(1, 3))
        return ref, block, int(np.isfinite(inner).sum())

    a, row0, col0 = source_strip(src, tile, r0, r1, pad=2)
    # fractional source index of each tile cell centre, measured from cell centres
    u = (x - sx0) / sres - 0.5 - col0
    v = (sy0 - y) / sres - 0.5 - row0
    nr = np.floor(v + 0.5).astype(int)
    nc = np.floor(u + 0.5).astype(int)
    nearest = a[np.ix_(nr, nc)]
    if rel == "cut":
        return nearest, nearest, int(np.isfinite(nearest).sum())
    i0 = np.floor(v).astype(int)
    j0 = np.floor(u).astype(int)
    fy = (v - i0)[:, None]
    fx = (u - j0)[None, :]
    q00 = a[np.ix_(i0, j0)]
    q01 = a[np.ix_(i0, j0 + 1)]
    q10 = a[np.ix_(i0 + 1, j0)]
    q11 = a[np.ix_(i0 + 1, j0 + 1)]
    ref = (q00 * (1 - fx) * (1 - fy) + q01 * fx * (1 - fy) + q10 * (1 - fx) * fy + q11 * fx * fy)
    return ref, nearest, int(np.isfinite(nearest).sum())


def compare_tile(dem: str, tile: Tile, dirs: dict, crs_wkt: str) -> dict:
    row = {"tile_id": tile.tile_id}
    paths = {m: output_path(d, tile) for m, d in dirs.items()}
    present = {m: p.exists() for m, p in paths.items()}
    stats = {}
    for m in METHODS:
        row[f"{m}_present"] = present[m]
        if present[m]:
            for k, v in check_file(paths[m], tile, crs_wkt).items():
                if k == "_stats":
                    stats[m] = v
                else:
                    row[f"{m}_{k}"] = v
    if len(stats) == 2 and stats["rasterio"].keys() == stats["terrio"].keys():
        row["stats_maxdiff"] = max((abs(stats["rasterio"][k] - stats["terrio"][k]) for k in stats["rasterio"]),
                                   default=0.0)

    with rasterio.open(dem) as src:
        rel = relation(src.transform.c, src.transform.f, src.transform.a, tile)
        row["method"] = rel
        acc = {m: dict(maxdiff=0.0, n=0, nodata_mismatch=0, valid=0, edge_valid=0) for m in METHODS}
        agree = dict(maxdiff=0.0, ndiff=0, mask_mismatch=0)
        shift = []  # tile minus aux (see reference), sampled
        src_valid = 0
        readers = {m: rasterio.open(paths[m]) for m in METHODS if present[m]}
        strip = 32 if rel == "downsample" else STRIP  # a downsample strip reads k times more source rows
        try:
            for r0 in range(0, tile.height, strip):
                r1 = min(r0 + strip, tile.height)
                ref, aux, n_src = reference(src, tile, r0, r1, rel)
                src_valid += n_src
                vals = {}
                for m, rd in readers.items():
                    t = rd.read(1, window=Window(0, r0, tile.width, r1 - r0)).astype("float64")
                    t[t == NODATA] = np.nan
                    vals[m] = t
                    ok = np.isfinite(t)
                    acc[m]["valid"] += int(ok.sum())
                    both = ok & np.isfinite(ref)
                    if both.any():
                        acc[m]["maxdiff"] = max(acc[m]["maxdiff"], float(np.abs(t[both] - ref[both]).max()))
                    acc[m]["n"] += int(both.sum())
                    # where the reference is complete, the tile must have a value too, and
                    # for a plain cut the masks must match exactly
                    acc[m]["nodata_mismatch"] += int((np.isfinite(ref) & ~ok).sum())
                    if rel == "resample":
                        acc[m]["edge_valid"] += int((ok & ~np.isfinite(ref)).sum())
                    else:
                        acc[m]["nodata_mismatch"] += int((ok & ~np.isfinite(ref)).sum())
                if len(vals) == 2:
                    a, b = vals["rasterio"], vals["terrio"]
                    fa, fb = np.isfinite(a), np.isfinite(b)
                    agree["mask_mismatch"] += int((fa != fb).sum())
                    both = fa & fb
                    if both.any():
                        d = np.abs(a[both] - b[both])
                        agree["maxdiff"] = max(agree["maxdiff"], float(d.max()))
                        agree["ndiff"] += int((d > 0).sum())
                if rel != "cut" and "rasterio" in vals:
                    t = vals["rasterio"]
                    ok = np.isfinite(t) & np.isfinite(aux)
                    step = 1 if rel == "downsample" else 97
                    shift.append((t[ok] - aux[ok])[::step])
        finally:
            for rd in readers.values():
                rd.close()

    row["source_valid_in_tile"] = src_valid
    for m in METHODS:
        row[f"{m}_valid"] = acc[m]["valid"]
        row[f"{m}_ref_cells"] = acc[m]["n"]
        row[f"{m}_ref_maxdiff"] = acc[m]["maxdiff"]
        row[f"{m}_nodata_mismatch"] = acc[m]["nodata_mismatch"]
        row[f"{m}_edge_valid"] = acc[m]["edge_valid"]
    row["agree_maxdiff"] = agree["maxdiff"]
    row["agree_cells_differing"] = agree["ndiff"]
    row["agree_mask_mismatch"] = agree["mask_mismatch"]
    if shift:
        signed = np.concatenate(shift)
        s = np.abs(signed)
        row["shift_n"] = int(s.size)
        row["shift_mean"] = float(signed.mean()) if s.size else 0.0
        row["shift_mean_abs"] = float(s.mean()) if s.size else 0.0
        row["shift_p99_abs"] = float(np.percentile(s, 99)) if s.size else 0.0
        row["shift_max_abs"] = float(s.max()) if s.size else 0.0
    return row


def strip_rows(width: int) -> int:
    """Rows per strip for counting valid cells, about 200 million cells at a time."""
    return max(1, int(2e8 // width))


def count_valid(dem: str, r0: int, r1: int) -> int:
    with rasterio.open(dem) as src:
        a = src.read(1, window=Window(0, r0, src.width, r1 - r0))
        return int((a != src.nodata).sum())


def timing(d: Path) -> dict:
    out = {}
    rt = d / "run_time.txt"
    if rt.exists():
        for line in rt.read_text().splitlines():
            k, v = line.split(" ", 1)
            out[k] = v
    rep = d / "tile_report.csv"
    if rep.exists():
        rows = list(csv.DictReader(open(rep)))
        out["tile_seconds"] = sum(float(r["seconds"] or 0) for r in rows)
        out["cpu_seconds"] = sum(float(r["cpu_seconds"] or 0) for r in rows)
        out["tiles_ok"] = sum(r["status"] == "OK" for r in rows)
        out["tiles_empty"] = sum(r["status"] == "empty" for r in rows)
        out["tiles_failed"] = sum(r["status"] not in ("OK", "empty") for r in rows)
        out["gb"] = sum(int(r["bytes"] or 0) for r in rows) / 1024**3
    return out


def fmt(x, nd=3):
    return "n/a" if x is None else (f"{x:.{nd}g}" if isinstance(x, float) else f"{x:,}")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dem", required=True)
    ap.add_argument("--scheme", required=True)
    ap.add_argument("--rasterio-dir", required=True)
    ap.add_argument("--terrio-dir", required=True)
    ap.add_argument("--out-dir", required=True, help="Folder for the comparison CSV and report")
    ap.add_argument("--name", required=True, help="Report name, e.g. upper-tennessee_100ft")
    ap.add_argument("--conus-scheme", default=None,
                    help="Optional ffrd-grid-tiling CONUS scheme to check that tile IDs and edges match it")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--limit", type=int, default=None, help="Compare only the first N tiles, for testing")
    ap.add_argument("--skip-source-count", action="store_true",
                    help="Do not count the valid cells of the whole source DEM (slow for the 4 ft DEM)")
    args = ap.parse_args()

    dirs = {"rasterio": Path(args.rasterio_dir), "terrio": Path(args.terrio_dir)}
    with rasterio.open(args.dem) as src:
        bounds, height, width = tuple(src.bounds), src.height, src.width
    tiles = load_tiles(args.scheme, bounds)[: args.limit]
    crs_wkt = scheme_crs_wkt(args.scheme)
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    print(f"Comparing {len(tiles)} tiles with {args.workers} workers")

    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        n = strip_rows(width)
        strips = [] if args.skip_source_count else [
            ex.submit(count_valid, args.dem, r, min(r + n, height)) for r in range(0, height, n)]
        futs = [ex.submit(compare_tile, args.dem, t, dirs, crs_wkt) for t in tiles]
        rows = []
        for i, f in enumerate(futs, 1):
            rows.append(f.result())
            print(f"[{i}/{len(futs)}] {rows[-1]['tile_id']}", flush=True)
        source_valid_total = sum(s.result() for s in strips)

    keys = sorted({k for r in rows for k in r}, key=lambda k: (k != "tile_id", k))
    csv_path = out_dir / f"{args.name}_comparison.csv"
    with open(csv_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)

    # ---- summary ----
    lines = [f"# Tiling comparison, {args.name}", ""]
    lines += [f"- Source DEM: `{args.dem}`", f"- Tile scheme: `{args.scheme}`",
              f"- Tiles in the scheme that overlap the DEM: {len(tiles)}", ""]
    if args.conus_scheme:
        import geopandas as gpd
        conus = gpd.read_parquet(args.conus_scheme).set_index("tile_id")
        local = gpd.read_parquet(args.scheme).set_index("tile_id")
        missing = local.index.difference(conus.index)
        common = local.index.intersection(conus.index)
        edge_diff = float(np.abs(local.loc[common, ["xmin", "ymin", "xmax", "ymax"]].values
                                 - conus.loc[common, ["xmin", "ymin", "xmax", "ymax"]].values).max())
        lines += [f"Scheme check against `{Path(args.conus_scheme).name}`: {len(common)} of {len(local)} "
                  f"tile IDs found, {len(missing)} missing, largest edge difference {edge_diff} ft.", ""]

    total = {m: sum(r.get(f"{m}_valid", 0) for r in rows) for m in METHODS}
    src_in = sum(r["source_valid_in_tile"] for r in rows)
    lines += ["## Results", "", "| Check | rasterio (GDAL) | terrio |", "| --- | --- | --- |"]

    def col(f):
        return " | ".join(f(m) for m in METHODS)

    present = {m: [r for r in rows if r.get(f"{m}_present")] for m in METHODS}
    lines.append("| Tiles written | " + col(lambda m: str(len(present[m]))) + " |")
    lines.append("| Grid matches the scheme | " + col(lambda m: f"{sum(bool(r[f'{m}_grid_ok']) for r in present[m])} of {len(present[m])}") + " |")
    lines.append("| Vertical CRS (NAVD88) kept | " + col(lambda m: f"{sum(bool(r[f'{m}_vertical_ok']) for r in present[m])} of {len(present[m])}") + " |")
    lines.append("| Nodata -9999, Float32 | " + col(lambda m: f"{sum(bool(r[f'{m}_nodata_ok']) for r in present[m])} of {len(present[m])}") + " |")
    lines.append("| Valid COG (rio-cogeo and GDAL rules) | " + col(lambda m: f"{sum(bool(r[f'{m}_cog_ok']) for r in present[m])} of {len(present[m])}") + " |")
    lines.append("| Statistics stored | " + col(lambda m: f"{sum(bool(r[f'{m}_stats_ok']) for r in present[m])} of {len(present[m])}") + " |")
    lines.append("| Largest file, GB (limit 3) | " + col(lambda m: f"{max((r[f'{m}_bytes'] for r in present[m]), default=0) / 1024**3:.3f}") + " |")
    lines.append("| Cells compared with the reference | " + col(lambda m: f"{sum(r[f'{m}_ref_cells'] for r in rows):,}") + " |")
    lines.append("| Largest difference from the reference, ft | " + col(lambda m: f"{max(r[f'{m}_ref_maxdiff'] for r in rows):.3g}") + " |")
    lines.append("| Cells with a reference value but nodata in the tile | " + col(lambda m: f"{sum(r[f'{m}_nodata_mismatch'] for r in rows):,}") + " |")
    lines.append("| Edge cells with a value but an incomplete reference | " + col(lambda m: f"{sum(r[f'{m}_edge_valid'] for r in rows):,}") + " |")
    lines.append("| Valid cells in all tiles | " + col(lambda m: f"{total[m]:,}") + " |")

    tm = {m: timing(d) for m, d in dirs.items()}
    lines.append("| Wall time, min | " + col(lambda m: f"{float(tm[m].get('wall_seconds', 'nan')) / 60:.2f}") + " |")
    lines.append("| Workers | " + col(lambda m: str(tm[m].get("workers", "n/a"))) + " |")
    lines.append("| Sum of tile times, min | " + col(lambda m: f"{tm[m].get('tile_seconds', 0) / 60:.2f}") + " |")
    lines.append("| Sum of tile CPU times (main thread), min | " + col(lambda m: f"{tm[m].get('cpu_seconds', 0) / 60:.2f}") + " |")
    lines.append("| Output size, GB | " + col(lambda m: f"{tm[m].get('gb', 0):.2f}") + " |")
    lines.append("")
    lines += ["## Agreement and coverage", ""]
    lines.append(f"- rasterio against terrio: largest cell difference {max(r['agree_maxdiff'] for r in rows):.3g} ft, "
                 f"{sum(r['agree_cells_differing'] for r in rows):,} cells differ, "
                 f"{sum(r['agree_mask_mismatch'] for r in rows):,} cells valid in one and nodata in the other.")
    sd = [r["stats_maxdiff"] for r in rows if "stats_maxdiff" in r]
    if sd:
        lines.append(f"- Stored band statistics (minimum, maximum, mean, standard deviation), rasterio against terrio: "
                     f"largest difference {max(sd):.3g} ft over {len(sd)} tiles.")
    if strips:
        lines.append(f"- Valid cells in the source DEM: {source_valid_total:,}, of which {src_in:,} lie inside the "
                     f"tiles ({source_valid_total - src_in:,} outside every tile). Counted in source cells.")
    else:
        lines.append(f"- Valid source cells inside the tiles: {src_in:,} (whole-DEM count skipped).")
    shifted = [r for r in rows if r.get("shift_n")]
    if shifted:
        n = sum(r["shift_n"] for r in shifted)
        mean_abs = sum(r["shift_mean_abs"] * r["shift_n"] for r in shifted) / n
        mean = sum(r["shift_mean"] * r["shift_n"] for r in shifted) / n
        p99 = max(r["shift_p99_abs"] for r in shifted)
        top = max(r["shift_max_abs"] for r in shifted)
        if shifted[0]["method"] == "downsample":
            lines.append(f"- Bilinear down-sampling against the plain average of the source cells inside each tile "
                         f"cell: mean difference {mean:+.3g} ft, mean absolute difference {mean_abs:.3g} ft, 99th "
                         f"percentile up to {p99:.3g} ft in a tile, largest {top:.3g} ft, over {n:,} cells "
                         f"(rasterio tiles; cells with any nodata source cell left out). The bilinear kernel reaches "
                         f"half a tile cell beyond the cell on each side, so it smooths more than the plain average.")
        else:
            lines.append(f"- Resampling onto the tile grid changed values by {mean_abs:.3g} ft on average (absolute "
                         f"change), with a 99th percentile of up to {p99:.3g} ft in a tile and a largest change of "
                         f"{top:.3g} ft. The change is the rasterio tile value minus the source cell that contains the "
                         f"tile cell's centre, for {n:,} sampled cells (every 97th).")
    errs = [f"{r['tile_id']} {m}: {r[f'{m}_cog_errors']}" for r in rows for m in METHODS if r.get(f"{m}_cog_errors")]
    if errs:
        lines += ["", "COG validation messages:", ""] + [f"- {e}" for e in errs[:20]]
    md = out_dir / f"{args.name}_comparison.md"
    md.write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    print(f"\nCSV: {csv_path}\nReport: {md}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
