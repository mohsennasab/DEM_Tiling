#!/usr/bin/env python3
"""Cut a DEM into the tiles of an ffrd-grid-tiling scheme with rasterio (GDAL).

This is the tiler for the GitHub repository method. ffrd-grid-tiling makes the
tile scheme and uses rasterio and GDAL for rasters (test_cog.py), but has no
step that cuts a DEM into the tiles, so this script adds one with the same
libraries.

For every tile in the scheme the script builds a GDAL warped VRT on the tile
grid and copies it to a Cloud Optimized GeoTIFF. GDAL streams the VRT block by
block, so a 24,576 x 24,576 cell tile is never held in memory whole.

- When the tile edges fall on source cell edges at the same cell size, the tile
  is a plain cut: nearest-neighbour sampling on an identical grid copies every
  value unchanged.
- Otherwise the source is resampled onto the tile grid with bilinear
  interpolation (SOP Appendix B-02, Section 1.4.1.2.2). When the tile cells are
  larger, as for 100 ft or 96 ft tiles from the 4 ft DEM, GDAL widens the
  bilinear kernel to the size of a tile cell, so each value is a weighted
  average of the 4 ft cells around it. Nodata cells are left out of the
  average, so a cell at the DEM edge gets the average of its valid cells.

The tiles keep the DEM's full CRS, including its vertical part (NAVD88 in US
survey feet), which GDAL drops unless GTIFF_REPORT_COMPD_CS is set.

Tiles without any valid cell are deleted and listed as empty in the report.
Output names are the tile IDs, e.g. T204800_R100_C+000015_R+000022.tif. A VRT
named after SOP Appendix B-06 (dem_<basin>_<resolution>.vrt) mosaics the tiles.

Example:
    python tile_dem_rasterio.py --dem UpperTN_HUC4_100ft_v3.tif ^
        --scheme upper-tennessee_hydrology-tiles_204800ft_100ft_res.parquet ^
        --out-dir Results/rasterio/100ft --basin upper-tennessee --workers 6
"""

from __future__ import annotations

import argparse
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import rasterio
import rasterio.shutil
from rasterio.enums import Resampling
from rasterio.transform import from_origin
from rasterio.vrt import WarpedVRT

sys.path.insert(0, str(Path(__file__).resolve().parent))
from tiling_common import (COG_OPTIONS, NODATA, Tile, dem_name, elapsed, relation,  # noqa: E402
                           load_tiles, output_path, run_summary, same_horizontal_crs, scheme_crs_wkt,
                           tile_size_issue, timer, write_report, write_vrt)

# By default GDAL drops the vertical part of a GeoTIFF's compound CRS. The DEMs
# carry NAVD88 heights in US survey feet, and this keeps it in the tiles.
GDAL_ENV = {"GTIFF_REPORT_COMPD_CS": True}


def clip_tile(dem: str, tile: Tile, out_dir: str) -> dict:
    start = timer()
    out = output_path(out_dir, tile)
    out.parent.mkdir(parents=True, exist_ok=True)
    with rasterio.Env(**GDAL_ENV), rasterio.open(dem) as src:
        method = relation(src.transform.c, src.transform.f, src.transform.a, tile)
        with WarpedVRT(
            src,
            crs=src.crs,
            transform=from_origin(tile.xmin, tile.ymax, tile.res, tile.res),
            width=tile.width,
            height=tile.height,
            resampling=Resampling.nearest if method == "cut" else Resampling.bilinear,
            src_nodata=src.nodata,
            nodata=NODATA,
            dtype="float32",
        ) as vrt:
            rasterio.shutil.copy(vrt, out, driver="COG", **COG_OPTIONS)

    with rasterio.open(out) as dst:
        valid = float(dst.tags(1).get("STATISTICS_VALID_PERCENT", 0) or 0)
    if valid == 0:
        out.unlink()
        for side in out.parent.glob(out.name + ".*"):
            side.unlink()
        sec, cpu = elapsed(start)
        return dict(tile_id=tile.tile_id, status="empty", method=method, seconds=sec, cpu_seconds=cpu,
                    bytes=None, valid_percent=0.0, file="")

    issue = tile_size_issue(out)
    sec, cpu = elapsed(start)
    return dict(tile_id=tile.tile_id, status=issue or "OK", method=method, seconds=sec, cpu_seconds=cpu,
                bytes=out.stat().st_size, valid_percent=valid, file=out.name)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dem", required=True, help="Source DEM (GeoTIFF) in the scheme's CRS")
    ap.add_argument("--scheme", required=True, help="Tile scheme GeoParquet from ffrd-grid-tiling/tiles.py")
    ap.add_argument("--out-dir", required=True, help="Folder for the tiles, the report and the VRT")
    ap.add_argument("--basin", required=True, help="Basin name for the VRT, e.g. upper-tennessee")
    ap.add_argument("--workers", type=int, default=4, help="Tiles processed at the same time (default 4)")
    ap.add_argument("--limit", type=int, default=None, help="Process only the first N tiles, for testing")
    args = ap.parse_args()

    with rasterio.Env(**GDAL_ENV), rasterio.open(args.dem) as src:
        dem_wkt = src.crs.to_wkt()
        bounds = tuple(src.bounds)
    crs_wkt = scheme_crs_wkt(args.scheme)
    if not same_horizontal_crs(crs_wkt, dem_wkt):
        print("The DEM and the tile scheme use different coordinate systems. Reproject one first.")
        return 1

    tiles = load_tiles(args.scheme, bounds)[: args.limit]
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
    write_vrt([out_dir / r["file"] for r in done], [by_id[r["tile_id"]] for r in done], dem_wkt, vrt)
    (out_dir / "run_time.txt").write_text(f"method rasterio\nworkers {args.workers}\nwall_seconds {wall:.1f}\n")
    print(run_summary(rows, wall))
    print(f"Report: {out_dir / 'tile_report.csv'}  VRT: {vrt}")
    return 0 if all(r["status"] in ("OK", "empty") for r in rows) else 1


if __name__ == "__main__":
    sys.exit(main())
