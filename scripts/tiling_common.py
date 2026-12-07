"""Shared pieces of the two DEM tilers: tile selection, grid checks, output names,
COG settings, the run report and the VRT mosaic.

The reading, resampling and writing of each tile are in tile_dem_rasterio.py
and tile_dem_terrio.py, so that the two libraries can be compared on the same
tiles with the same settings.
"""

from __future__ import annotations

import csv
import os
import time
from dataclasses import dataclass
from pathlib import Path
from xml.sax.saxutils import escape

import geopandas as gpd

NODATA = -9999.0
MAX_BYTES = 3 * 1024**3  # SOP Volume II, Section 3.4: 3 GB practical limit per terrain file

# COG creation options used by both tilers. Block size, compression and the
# average overview resampling follow test_cog.py in ffrd-grid-tiling.
# PREDICTOR=FLOATING_POINT is the COG driver's name for TIFF predictor 3.
# STATISTICS=YES stores band statistics, which HEC-RAS terrain creation needs.
COG_OPTIONS = {
    "COMPRESS": "DEFLATE",
    "PREDICTOR": "FLOATING_POINT",
    "BLOCKSIZE": "512",
    "OVERVIEWS": "AUTO",
    "OVERVIEW_RESAMPLING": "AVERAGE",
    "STATISTICS": "YES",
    "BIGTIFF": "IF_SAFER",
}

REPORT_FIELDS = ["tile_id", "status", "method", "seconds", "cpu_seconds", "bytes", "valid_percent", "file"]


@dataclass(frozen=True)
class Tile:
    tile_id: str
    xmin: float
    ymin: float
    xmax: float
    ymax: float
    res: float

    @property
    def width(self) -> int:
        return int(round((self.xmax - self.xmin) / self.res))

    @property
    def height(self) -> int:
        return int(round((self.ymax - self.ymin) / self.res))

    @property
    def gdal_transform(self) -> tuple:
        """Geotransform in GDAL order (x0, a, b, y0, d, e)."""
        return (self.xmin, self.res, 0.0, self.ymax, 0.0, -self.res)


def load_tiles(scheme: str | Path, dem_bounds: tuple | None = None) -> list[Tile]:
    """Tiles of a GeoParquet scheme written by ffrd-grid-tiling/tiles.py.

    With dem_bounds (xmin, ymin, xmax, ymax), only tiles that overlap the DEM
    are kept. Tiles that overlap it but hold no valid cells are found after
    writing and removed by the tilers.
    """
    gdf = gpd.read_parquet(scheme)
    tiles = [Tile(r.tile_id, r.xmin, r.ymin, r.xmax, r.ymax, r.resolution_ft) for r in gdf.itertuples()]
    if dem_bounds is not None:
        x0, y0, x1, y1 = dem_bounds
        tiles = [t for t in tiles if t.xmin < x1 and t.xmax > x0 and t.ymin < y1 and t.ymax > y0]
    return sorted(tiles, key=lambda t: t.tile_id)


def scheme_crs_wkt(scheme: str | Path) -> str:
    return gpd.read_parquet(scheme, columns=["geometry"]).crs.to_wkt()


def horizontal_crs(wkt: str):
    """The horizontal part of a CRS, which is the whole CRS unless it is compound."""
    from pyproj import CRS
    crs = CRS.from_wkt(wkt)
    return crs.sub_crs_list[0] if crs.is_compound else crs


def same_horizontal_crs(a: str, b: str) -> bool:
    """True when two CRS have the same horizontal projection parameters and units.

    Names are ignored: the ffrd-grid-tiling scheme calls the SOP projection
    "..._USGS_version" and the Upper Tennessee DEMs call it "..._FFRD". A vertical
    CRS (the DEMs carry NAVD88 in US survey feet) is ignored too.
    """
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return horizontal_crs(a).to_proj4() == horizontal_crs(b).to_proj4()


def relation(src_x0: float, src_y0: float, src_res: float, tile: Tile, tol: float = 1e-6) -> str:
    """How a tile relates to the source grid.

    "cut"        same cell size and the tile edges fall on source cell edges: the tile
                 is a plain cut and keeps every value
    "downsample" the tile cell size is a whole multiple of the source cell size and the
                 tile edges fall on source cell edges, for example 100 ft or 96 ft tiles
                 from the 4 ft DEM: every tile cell holds whole source cells
    "resample"   any other case, for example the 100 ft v3 DEM on the origin-anchored
                 100 ft grid: the source cells are re-gridded
    """
    k = tile.res / src_res
    cx = (tile.xmin - src_x0) / src_res
    cy = (src_y0 - tile.ymax) / src_res
    on_edges = abs(cx - round(cx)) < tol and abs(cy - round(cy)) < tol
    if on_edges and abs(k - 1) < tol:
        return "cut"
    if on_edges and k > 1 and abs(k - round(k)) < tol:
        return "downsample"
    return "resample"


def output_path(out_dir: str | Path, tile: Tile) -> Path:
    """Tile files are named by tile ID only, e.g. T98304_R4_C+000031_R+000047.tif."""
    return Path(out_dir) / f"{tile.tile_id}.tif"


def write_report(rows: list[dict], path: str | Path) -> None:
    rows = sorted(rows, key=lambda r: r["tile_id"])
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=REPORT_FIELDS)
        w.writeheader()
        w.writerows(rows)


def write_vrt(tif_paths: list[Path], tiles: list[Tile], crs_wkt: str, vrt_path: str | Path) -> None:
    """VRT mosaic of the tiles. HEC-RAS and GIS software can open it as one DEM.

    All tiles share one grid, so the VRT is written directly without gdalbuildvrt.
    Paths are relative to the VRT.
    """
    if not tif_paths:
        return
    vrt_path = Path(vrt_path)
    res = tiles[0].res
    x0 = min(t.xmin for t in tiles)
    y1 = max(t.ymax for t in tiles)
    x1 = max(t.xmax for t in tiles)
    y0 = min(t.ymin for t in tiles)
    width = int(round((x1 - x0) / res))
    height = int(round((y1 - y0) / res))
    parts = [
        f'<VRTDataset rasterXSize="{width}" rasterYSize="{height}">',
        f"  <SRS>{escape(crs_wkt)}</SRS>",
        f"  <GeoTransform>{x0!r}, {res!r}, 0.0, {y1!r}, 0.0, {-res!r}</GeoTransform>",
        '  <VRTRasterBand dataType="Float32" band="1">',
        f"    <NoDataValue>{NODATA}</NoDataValue>",
    ]
    for p, t in zip(tif_paths, tiles):
        rel = os.path.relpath(p, vrt_path.parent).replace("\\", "/")
        xoff = int(round((t.xmin - x0) / res))
        yoff = int(round((y1 - t.ymax) / res))
        parts += [
            "    <ComplexSource>",
            f'      <SourceFilename relativeToVRT="1">{escape(rel)}</SourceFilename>',
            "      <SourceBand>1</SourceBand>",
            f'      <SourceProperties RasterXSize="{t.width}" RasterYSize="{t.height}" DataType="Float32" BlockXSize="512" BlockYSize="512" />',
            f'      <SrcRect xOff="0" yOff="0" xSize="{t.width}" ySize="{t.height}" />',
            f'      <DstRect xOff="{xoff}" yOff="{yoff}" xSize="{t.width}" ySize="{t.height}" />',
            f"      <NODATA>{NODATA}</NODATA>",
            "    </ComplexSource>",
        ]
    parts += ["  </VRTRasterBand>", "</VRTDataset>", ""]
    vrt_path.write_text("\n".join(parts))


def timer():
    """Wall and CPU clocks for one tile."""
    return time.perf_counter(), time.process_time()


def elapsed(start) -> tuple[float, float]:
    return round(time.perf_counter() - start[0], 2), round(time.process_time() - start[1], 2)


def tile_size_issue(path: Path) -> str:
    size = path.stat().st_size
    return f"over 3 GB ({size / 1024**3:.2f} GB)" if size > MAX_BYTES else ""


def run_summary(rows: list[dict], wall: float) -> str:
    ok = [r for r in rows if r["status"] == "OK"]
    empty = [r for r in rows if r["status"] == "empty"]
    bad = [r for r in rows if r["status"] not in ("OK", "empty")]
    gb = sum(r["bytes"] or 0 for r in ok) / 1024**3
    return (f"{len(ok)} tiles written ({gb:.2f} GB), {len(empty)} empty tiles skipped, "
            f"{len(bad)} failed, wall time {wall / 60:.1f} min")


def dem_name(basin: str, res: float) -> str:
    """Basin DEM name from SOP Appendix B-06, Section 1.4: dem_<basin-name>_<resolution>."""
    r = int(res) if float(res).is_integer() else res
    return f"dem_{basin}_{r}ft"

