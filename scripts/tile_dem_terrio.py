#!/usr/bin/env python3
"""Cut a DEM into the tiles of an ffrd-grid-tiling scheme with terrio.

terrio is a Rust reimplementation of GDAL's raster tools with Python bindings
and needs no GDAL install. This script does the same job as
tile_dem_rasterio.py with terrio, so the two can be compared for accuracy and
speed. It started from the team's draft "terrio script.py" and keeps its
approach (one call per tile, COG output, skip empty tiles, 3 GB check) with
these differences:

- The tile grid comes from the ffrd-grid-tiling scheme instead of snapping each
  tile outward to the DEM grid, so a tile covers exactly its scheme square.
- terrio.warp reads, resamples and crops in one call. Tiles on the source grid
  are cut with nearest-neighbour sampling, which copies values unchanged, and
  other tiles are resampled with bilinear interpolation (SOP Appendix B-02,
  Section 1.4.1.2.2), widened to the tile cell size when down-sampling, as in
  GDAL.
- terrio's COG writer ignores STATISTICS=YES, and adding statistics to a
  finished COG breaks its layout. The statistics are therefore computed from
  the tile in memory and written with it as GDAL STATISTICS_* band metadata.
- The draft read terrio's transform as an affine object (t.a, t.c). terrio
  returns a GDAL-order tuple, which this script uses.
- terrio keeps the DEM's full CRS, including its vertical part (NAVD88 in US
  survey feet), in every tile.

Example:
    python tile_dem_terrio.py --dem UpperTN_HUC4_100ft_v3.tif ^
        --scheme upper-tennessee_hydrology-tiles_204800ft_100ft_res.parquet ^
        --out-dir Results/terrio/100ft --basin upper-tennessee --workers 6
"""

from __future__ import annotations

import argparse
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import terrio

sys.path.insert(0, str(Path(__file__).resolve().parent))
from tiling_common import (COG_OPTIONS, NODATA, Tile, dem_name, elapsed, relation,  # noqa: E402
                           load_tiles, output_path, run_summary, same_horizontal_crs, scheme_crs_wkt,
                           tile_size_issue, timer, write_report, write_vrt)

# Same settings as the rasterio tiler. Compression is a separate argument in
# terrio, and statistics are written by this script (see the module notes).
WRITE_OPTIONS = {k: v for k, v in COG_OPTIONS.items() if k not in ("COMPRESS", "STATISTICS")}


def statistics(raster, strip: int = 2048) -> dict | None:
    """GDAL STATISTICS_* items for the valid cells, or None when there are none.

    Read in strips of rows so that a 4 ft tile is not copied whole. Strip means and
    sums of squared deviations are combined with Chan's formula; the standard
    deviation is the population value, as GDAL computes it.
    """
    n, mean, m2 = 0, 0.0, 0.0
    lo, hi = np.inf, -np.inf
    for r0 in range(0, raster.height, strip):
        a = raster.read(1, window=(0, r0, raster.width, min(strip, raster.height - r0)))
        v = a[a != NODATA].astype("float64")
        if v.size == 0:
            continue
        k, mk = v.size, v.mean()
        m2k = float(((v - mk) ** 2).sum())
        delta = mk - mean
        tot = n + k
        mean += delta * k / tot
        m2 += m2k + delta**2 * n * k / tot
        n = tot
        lo, hi = min(lo, float(v.min())), max(hi, float(v.max()))
    if n == 0:
        return None
    return {
        "STATISTICS_MINIMUM": repr(float(lo)),
        "STATISTICS_MAXIMUM": repr(float(hi)),
        "STATISTICS_MEAN": repr(float(mean)),
        "STATISTICS_STDDEV": repr(float(m2 / n) ** 0.5),
        "STATISTICS_VALID_PERCENT": f"{100 * n / (raster.width * raster.height):.4g}",
    }


def clip_tile(dem: str, tile: Tile, out_dir: str) -> dict:
    start = timer()
    out = output_path(out_dir, tile)
    out.parent.mkdir(parents=True, exist_ok=True)

    src = terrio.open_raster(dem, lazy=True)
    x0, xres, _, y0, _, _ = src.transform
    method = relation(x0, y0, xres, tile)

    raster = terrio.warp(
        src,
        te=(tile.xmin, tile.ymin, tile.xmax, tile.ymax),
        tr=(tile.res, tile.res),
        resampling="near" if method == "cut" else "bilinear",
        srcnodata=src.nodata,
        dstnodata=NODATA,
        ot="Float32",
    )
    stats = statistics(raster)
    if stats is None:
        sec, cpu = elapsed(start)
        return dict(tile_id=tile.tile_id, status="empty", method=method, seconds=sec, cpu_seconds=cpu,
                    bytes=None, valid_percent=0.0, file="")

    raster.write(str(out), driver="COG", compress=COG_OPTIONS["COMPRESS"], options=WRITE_OPTIONS,
                 band_metadata=[{"items": stats}])
    issue = tile_size_issue(out)
    sec, cpu = elapsed(start)
    return dict(tile_id=tile.tile_id, status=issue or "OK", method=method, seconds=sec, cpu_seconds=cpu,
                bytes=out.stat().st_size, valid_percent=float(stats["STATISTICS_VALID_PERCENT"]), file=out.name)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dem", required=True, help="Source DEM (GeoTIFF) in the scheme's CRS")
    ap.add_argument("--scheme", required=True, help="Tile scheme GeoParquet from ffrd-grid-tiling/tiles.py")
    ap.add_argument("--out-dir", required=True, help="Folder for the tiles, the report and the VRT")
    ap.add_argument("--basin", required=True, help="Basin name for the VRT, e.g. upper-tennessee")
    ap.add_argument("--workers", type=int, default=4, help="Tiles processed at the same time (default 4)")
    ap.add_argument("--limit", type=int, default=None, help="Process only the first N tiles, for testing")
    args = ap.parse_args()

    src = terrio.open_raster(args.dem, lazy=True)
    crs_wkt = scheme_crs_wkt(args.scheme)
    if not same_horizontal_crs(crs_wkt, src.crs_wkt):
        print("The DEM and the tile scheme use different coordinate systems. Reproject one first.")
        return 1

    tiles = load_tiles(args.scheme, tuple(src.bounds))[: args.limit]
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    print(f"{len(tiles)} tiles overlap the DEM. Writing to {out_dir} with {args.workers} workers.")

    rows, t0 = [], time.perf_counter()
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        futs = {ex.submit(clip_tile, args.dem, t, str(out_dir)): t for t in tiles}
        for i, fut in enumerate(as_completed(futs), 1):
            t = futs[fut]
            try:
                row = fut.result()
            except Exception as e:  # report and continue with the other tiles
                row = dict(tile_id=t.tile_id, status=f"FAILED: {e}", method="", seconds=None,
                           cpu_seconds=None, bytes=None, valid_percent=None, file="")
            rows.append(row)
            print(f"[{i}/{len(tiles)}] {t.tile_id} {row['status']} {row['method']} {row['seconds']} s", flush=True)
    wall = time.perf_counter() - t0

    write_report(rows, out_dir / "tile_report.csv")
    done = sorted((r for r in rows if r["status"] == "OK"), key=lambda r: r["tile_id"])
    by_id = {t.tile_id: t for t in tiles}
    vrt = out_dir / f"{dem_name(args.basin, tiles[0].res)}.vrt"
    write_vrt([out_dir / r["file"] for r in done], [by_id[r["tile_id"]] for r in done], src.crs_wkt, vrt)
    (out_dir / "run_time.txt").write_text(f"method terrio\nworkers {args.workers}\nwall_seconds {wall:.1f}\n")
    print(run_summary(rows, wall))
    print(f"Report: {out_dir / 'tile_report.csv'}  VRT: {vrt}")
    return 0 if all(r["status"] in ("OK", "empty") for r in rows) else 1


if __name__ == "__main__":
    sys.exit(main())
