# DEM Tiling for FFRD Studies

This repository cuts FFRD base DEMs into Cloud Optimized GeoTIFF tiles that follow the tiling scheme of [fema-ffrd/ffrd-grid-tiling](https://github.com/fema-ffrd/ffrd-grid-tiling). It does the job two ways, once with rasterio (GDAL) and once with [terrio](https://pypi.org/project/terrio/), and compares the two for accuracy and speed. The first application is the Upper Tennessee River Basin (HUC-4 0601). From its 4 ft DEM the repository makes 4 ft tiles and down-sampled 100 ft and 96 ft tiles; the delivered 100 ft v3 DEM is tiled as well, for comparison.

## Contents

| Path | Purpose |
| --- | --- |
| `ffrd-grid-tiling/` | Copy of fema-ffrd/ffrd-grid-tiling at commit `0955316` (27 Feb 2026). Its code is not changed. It makes the tile scheme. |
| `scripts/tile_dem_rasterio.py` | Cuts a DEM into the tiles of a scheme with rasterio and GDAL, the libraries ffrd-grid-tiling uses. |
| `scripts/tile_dem_terrio.py` | The same with terrio. Started from the team's draft "terrio script.py". |
| `scripts/tiling_common.py` | Tile selection, grid test (cut, down-sample or re-grid), COG settings, file names, run report and VRT, shared by both tilers. |
| `scripts/compare_tiles.py` | Checks the tiles of both tilers against each other and against an independent calculation from the source DEM. |
| `scripts/check_100ft_alignment.py` | Checks 100 ft rasters against averages of the 4 ft DEM, to compare ways of making the 100 ft tiles. |
| `upper_tennessee/run_upper_tennessee.ps1` | Runs every step for one Upper Tennessee product: `4ft`, `100ft`, `96ft` or `100ft-from-v3`. |
| `environment.yml` | Conda environment. |

DEMs, tiles, tile schemes made for a study and comparison results are not in the repository. `.gitignore` keeps raster and VRT files out. For the Upper Tennessee they are kept in `F:\DEM Tiling`:

```
F:\DEM Tiling
├── DEMs\                       zipped source DEMs (inputs)
├── hydraulic model units\      Upper_Tennessee_MUs.shp (input)
├── Script\Terrio\              draft terrio script (reference only)
├── DEM_Tiling\                 this repository
├── Results\
│   ├── schemes\                tile schemes (GeoParquet) from ffrd-grid-tiling
│   ├── rasterio\               4ft, 100ft, 96ft, 100ft-from-v3: tiles, tile_report.csv, run_time.txt, VRT
│   ├── terrio\                 same, from terrio
│   ├── comparison\             <basin>_<product>_comparison.md and .csv, 100 ft alignment check
│   └── logs\                   console log of the full Upper Tennessee run
└── work\                       extracted DEMs while a run is going (deleted after)
```

## Requirements

```powershell
conda env create -f environment.yml
conda activate dem-tiling
```

The conda packages match the dependencies in `ffrd-grid-tiling/pyproject.toml` (Python 3.13, geopandas, pyarrow, rasterio). terrio 0.12.0 comes from PyPI. If a separate GDAL installation is on the Windows `PATH`, for example `C:\Program Files\GDAL`, remove it from `PATH` for the session; its DLLs conflict with the GDAL in conda, and rasterio fails to import.

## SOP standards applied

The FFRD SOP (December 2025 draft) sets these rules for base DEMs. The scripts follow them, and the comparison checks them.

| Topic | SOP requirement | Reference |
| --- | --- | --- |
| Projection | `USA_Contiguous_Albers_Equal_Area_Conic_FFRD`, NAD83, central meridian -96, standard parallels 29.5 and 45.5, latitude of origin 23, units `Foot` 0.3048 m (international foot) | Volume II, Section 3.2, Table 3.1 |
| Vertical datum | NAVD 88, feet | Volume II, Section 3.3 |
| Reference grid | Base cell size 4 ft or an exact multiple. Origin at false easting and northing 0,0. Every grid's origin and cell edges must fall on integer multiples of the base cell size. | Volume II, Section 3.4 |
| Resolutions | Full resolution (4 ft from QL2 lidar) and a 100 ft version down-sampled from it, both on the reference origin | Volume II, Table 3.2 |
| Resampling | Bilinear interpolation when reprojecting or resampling to a lower resolution | Appendix B-02, Section 1.4.1.2.2 |
| Tiling | Tiled delivery, 3 GB practical upper limit per file. HEC-RAS accepts a VRT of tiled GeoTIFFs. | Volume II, Section 3.4; Appendix B-02, Section 1.4.1.2.3 |
| Format | Cloud Optimized GeoTIFF | Volume II, Section 3.4 |
| Names | Basin DEM `dem_<basin-name>_<resolution>`, for example `dem_upper-tennessee_100ft`. Underscores separate fields, dashes separate words. | Appendix B-06, Section 1.4 |

The SOP projection uses the international foot. The tile scheme of ffrd-grid-tiling uses the same projection and unit, as do both Upper Tennessee DEMs. The Upper Tennessee hydraulic model units shapefile has the same Albers parameters in US survey feet, which places its features 6 to 11 ft away from the same features in the SOP projection. The shapefile is only used to choose tiles: `tiles.py` reprojects it to the SOP projection before it buffers it, and the file itself is not changed. The DEMs also carry a vertical CRS, NAVD88 height in US survey feet (EPSG:6360), which the tiles keep.

## How it works

1. `ffrd-grid-tiling/tiles.py` makes the tile scheme from the model units: it reprojects them to the SOP projection, buffers them by 10 miles (its default), lays a fishnet of square tiles anchored at origin 0,0 and keeps the tiles that touch the buffered area. Each tile has an ID `T<tile size>_R<resolution>_C<column>_R<row>`, for example `T98304_R4_C+000031_R+000047`. Columns count east and rows count north from the origin, so an ID always means the same square.
2. Each tiler keeps the scheme tiles that overlap the DEM and processes them in parallel. It compares the tile grid with the DEM grid and handles three cases (column `method` in `tile_report.csv`):
   - `cut`: same cell size and the tile edges fall on DEM cell edges. Every value is copied unchanged.
   - `downsample`: the tile cell size is a whole multiple of the DEM cell size and the tile edges fall on DEM cell edges, for example 100 ft or 96 ft tiles from the 4 ft DEM. Each tile cell holds whole DEM cells. Values come from bilinear interpolation, which GDAL and terrio widen to the size of a tile cell (see "Down-sampling" below).
   - `resample`: any other case, for example the 100 ft v3 DEM, whose cells are offset from the tile grid. The DEM is re-gridded with bilinear interpolation of the four nearest cells.
3. Each tile is written as a Cloud Optimized GeoTIFF: Float32, nodata -9999, DEFLATE compression with the floating-point predictor, 512 x 512 internal blocks, internal overviews built with average resampling, and band statistics, which HEC-RAS terrain creation needs. Block size, compression and overview resampling follow `ffrd-grid-tiling/test_cog.py`.
4. A tile without any valid cell is deleted and listed as `empty` in `tile_report.csv`. A tile over 3 GB is listed with a warning.
5. Tile files are named by tile ID only, for example `T98304_R4_C+000031_R+000047.tif`, so a file name matches the `tile_id` in the scheme. A VRT named after the basin DEM, `dem_upper-tennessee_4ft.vrt`, mosaics the tiles of one resolution and can be opened in HEC-RAS or GIS software as one DEM.

## Running

```powershell
cd DEM_Tiling\upper_tennessee
.\run_upper_tennessee.ps1 -Product 4ft            # 4 ft tiles, plain cut of the 4 ft DEM
.\run_upper_tennessee.ps1 -Product 100ft          # 100 ft tiles down-sampled from the 4 ft DEM
.\run_upper_tennessee.ps1 -Product 96ft           # 96 ft tiles down-sampled from the 4 ft DEM
.\run_upper_tennessee.ps1 -Product 100ft-from-v3  # 100 ft tiles re-gridded from the 100 ft v3 DEM
```

The script makes the scheme, extracts the source DEM from its zip file into `work\`, runs both tilers, runs the comparison and deletes the extracted DEM. `-Workers` sets the number of tiles processed at once (default 6) and `-KeepInput` keeps the extracted DEM, which saves the 40-minute extraction of the 4 ft DEM when several products are made in a row. The steps can also be run on their own:

```powershell
python ffrd-grid-tiling\tiles.py --boundary Upper_Tennessee_MUs.shp --tile-size 204800 --resolution 100 `
    --buffer-miles 10 --out upper-tennessee_hydrology-tiles_204800ft_100ft_res.parquet
python scripts\tile_dem_rasterio.py --dem UpperTN_4FT.tif `
    --scheme upper-tennessee_hydrology-tiles_204800ft_100ft_res.parquet `
    --out-dir Results\rasterio\100ft --basin upper-tennessee --workers 6
python scripts\tile_dem_terrio.py   (same arguments, --out-dir Results\terrio\100ft)
python scripts\compare_tiles.py --dem UpperTN_4FT.tif `
    --scheme upper-tennessee_hydrology-tiles_204800ft_100ft_res.parquet `
    --rasterio-dir Results\rasterio\100ft --terrio-dir Results\terrio\100ft `
    --out-dir Results\comparison --name upper-tennessee_100ft
```

`--limit N` on the tilers and on `compare_tiles.py` processes the first N tiles only, for a quick test. `compare_tiles.py --skip-source-count` skips counting the valid cells of the whole source DEM.

## Upper Tennessee settings

| Product | Source DEM | Tile size | Scheme | Tiles in scheme | Method |
| --- | --- | --- | --- | --- | --- |
| `4ft` | 4 ft | 98,304 ft, 24,576 x 24,576 cells | `upper-tennessee_hydraulics-tiles_98304ft_4ft_res.parquet` | 97 | cut |
| `100ft` | 4 ft | 204,800 ft, 2,048 x 2,048 cells | `upper-tennessee_hydrology-tiles_204800ft_100ft_res.parquet` | 27 | downsample |
| `96ft` | 4 ft | 196,608 ft, 2,048 x 2,048 cells | `upper-tennessee_hydrology-tiles_196608ft_96ft_res.parquet` | 31 | downsample |
| `100ft-from-v3` | 100 ft v3 | 204,800 ft, 2,048 x 2,048 cells | same as `100ft` | 27 | resample |

Source DEMs: `UpperTN_4FT.tif` (298,158 x 257,074 cells of 4 ft) and `UpperTN_HUC4_100ft_v3.tif` (11,926 x 10,283 cells of 100 ft). Both have their upper-left corner at 3,105,788 ft, 5,540,236 ft.

### 100 ft and 96 ft tiles from the 4 ft DEM

The 4 ft DEM's cell edges fall on multiples of 4 ft from the origin, so it sits on the SOP reference grid. 100 ft is 25 x 4 ft and 96 ft is 24 x 4 ft, and the tile edges are multiples of the tile size, so on the origin-anchored grid every 100 ft cell holds exactly 25 x 25 whole 4 ft cells and every 96 ft cell 24 x 24. Down-sampling the 4 ft DEM therefore puts the coarse tiles on the shared origin with no offset, as the SOP describes ("a down-sampling of the official full resolution DEM", Volume II, Section 3.4).

- Both are made with bilinear resampling, the SOP method for down-sampling (Appendix B-02, Section 1.4.1.2.2). When the output cells are larger than the input cells, GDAL widens the bilinear kernel to the size of an output cell: each tile value is a weighted average of the 4 ft cells within one tile cell of its centre, with weights falling linearly from the centre (a triangle that reaches 25 cells on each side at 100 ft). terrio does the same. `compare_tiles.py` recomputes this kernel on its own and compares every tile cell with it.
- At the edge of the DEM, nodata cells are left out of the average and the weights of the valid cells are scaled up. A tile cell gets a value only when its valid 4 ft cells carry more than half of the kernel weight; otherwise it is nodata. This rule was found from the tiles (cells above 50.15 % of the weight had a value, cells below 49.92 % did not) and is built into the comparison.
- Reading the whole 4 ft DEM (145 GB) takes most of the run time of each down-sampled product. See the timing in the results.

The `100ft` tiles are a new 100 ft product. Their values differ from the delivered `UpperTN_HUC4_100ft_v3.tif`, because the v3 cells cover squares offset by 88 ft and 36 ft from the origin-anchored grid. If v3 is the study's official 100 ft DEM, its owner should know about the change.

### Why both 100 ft and 96 ft

The SOP's down-sampled DEM is 100 ft (Volume II, Table 3.2). ffrd-grid-tiling's `generate-tiles.sh` makes its coarse "hydrology" scheme at 96 ft with 196,608 ft tiles, because `tiles.py` requires each tile side to hold a multiple of 512 cells and its tile sizes are powers of two times 3: 196,608 ft holds 2,048 cells of 96 ft but 1,966.08 cells of 100 ft. Both resolutions are made here. The 96 ft tiles use the repository's scheme unchanged; their tile IDs and edges match its CONUS scheme `schemes/hydrology-tiles_196608ft_96ft_res.parquet`. The 100 ft tiles use 204,800 ft (2,048 cells), the multiple of 51,200 ft nearest to 196,608 ft.

The 4 ft tiles use the repository's hydraulics scheme size, 98,304 ft. Their tile IDs and edges match its CONUS scheme `schemes/hydraulics-tiles_98304ft_4ft_res.parquet`. Both CONUS checks are made by `compare_tiles.py --conus-scheme`.

### The 100 ft v3 DEM

The delivered 100 ft DEM's cell edges fall at x = ...,788 ft and y = ...,236 ft. They are multiples of 4 ft, so it meets the SOP snapping rule, but they are not multiples of 100 ft. A 100 ft tile edge on the origin-anchored grid therefore falls 88 ft (east-west) and 36 ft (north-south) inside a row of v3 cells. The `100ft-from-v3` product re-grids v3 onto the tile grid with bilinear interpolation, which moves each cell centre 12 ft east-west and 36 ft north-south. It is kept to show what that costs; `check_100ft_alignment.py` compares it, the v3 DEM itself and the `100ft` tiles with averages of the 4 ft DEM.

Running `tiles.py` with `--origin-x 88 --origin-y 36` would instead put the tile edges on the v3 cell edges, and the tilers would cut v3 without resampling. The tile IDs would then be counted from that origin, so the same ID in a study using origin 0,0 would cover a square 88 ft and 36 ft away.

### Tiles and DEM coverage

The model units buffered by 10 miles match the extent of the DEMs to within about 40 ft, so the DEMs appear to have been cut with a similar buffer. Every valid cell of the 4 ft DEM lies inside a tile of each scheme (43,049,475,175 cells, none left out), so the `4ft`, `100ft` and `96ft` products hold all of the 4 ft data.

The 100 ft v3 DEM covers more ground than the 4 ft DEM. It has a small detached area in the northwest, around x 3,260,500 to 3,342,200 ft and y 5,111,900 to 5,141,600 ft, 11 to 25 miles from the model units and outside the 10-mile buffer, where the 4 ft DEM has no data. No tile of the 100 ft scheme touches it, so 20,596 v3 cells (0.03 % of its valid cells) are not in the `100ft-from-v3` tiles. The model units do not need this area. A larger `--buffer-miles` would include it.

## Results

Runs of December 2026 on one workstation, 6 workers, source DEMs on a local drive. The full reports are in `F:\DEM Tiling\Results\comparison` (`upper-tennessee_<product>_comparison.md` and `.csv`, `upper-tennessee_100ft_alignment.md`).

### Format checks

Every tile from both tilers, in all four products, passed every check: grid equal to the scheme square, horizontal CRS equal to the SOP projection, NAVD88 vertical CRS kept, Float32 with nodata -9999, valid COG under both the rio-cogeo and the GDAL rules, and band statistics stored. No tile was empty or failed. The 4 ft and 96 ft tile IDs and edges match the repository's CONUS schemes (97 of 97 and 31 of 31, edge difference 0 ft).

| Product | Tiles | Output size, GB | Largest file, GB (limit 3) |
| --- | --- | --- | --- |
| `4ft` | 97 | 105.9 | 1.57 |
| `100ft` | 27 | 0.22 | 0.014 |
| `96ft` | 31 | 0.24 | 0.014 |
| `100ft-from-v3` | 27 | 0.22 | 0.014 |

### Accuracy

`compare_tiles.py` recomputes every tile cell from the source DEM with its own code (plain copy for `cut`, the widened bilinear kernel for `downsample`, four-cell bilinear for `resample`) and compares it with both tilers' tiles.

| Product | Cells compared | Largest difference from the reference, ft | Reference has a value, tile is nodata | rasterio against terrio |
| --- | --- | --- | --- | --- |
| `4ft` | 43,049,475,175 | 0 | 0 | identical |
| `100ft` | 68,879,150 | 0.000244 | 12 | identical |
| `96ft` | 74,738,118 | 0.000244 | 777 (rasterio), 778 (terrio) | same values; 15 edge cells valid in one and nodata in the other |
| `100ft-from-v3` | 69,408,579 | 0.000244 | 0 | identical |

- The 4 ft tiles are exact copies of the 4 ft DEM.
- 0.000244 ft is one Float32 rounding step for elevations between 2,048 and 4,096 ft, so the down-sampled and re-gridded values match the reference to the precision of the file.
- The cells where the reference has a value and the tile is nodata all sit at the DEM edge, where the valid cells carry almost exactly half of the kernel weight. The tilers and the reference round the 50 % test differently there. At 96 ft, rasterio and terrio also break that tie differently in 15 cells, which is why their counts and stored statistics differ slightly (largest statistics difference 0.000376 ft). Inside the DEM the two give the same values.
- `100ft-from-v3` has 24,061 edge cells with a value where the four-cell reference has a nodata neighbour. GDAL keeps a cell when some of its neighbours are valid, so these are expected.

### Timing

| Product | rasterio wall time, min | terrio wall time, min | Sum of tile times, rasterio / terrio, min |
| --- | --- | --- | --- |
| `4ft` | 60.3 | 25.8 | 356.8 / 151.3 |
| `100ft` | 19.1 | 14.3 | 102.8 / 77.1 |
| `96ft` | 17.1 | 12.6 | 95.9 / 69.9 |
| `100ft-from-v3` | 0.19 | 0.12 | 0.60 / 0.27 |

terrio was faster in every product: 2.3 times at 4 ft and about 1.35 times for the down-sampled products. At 4 ft each tile is a plain copy, so the time goes into reading, compressing and writing 106 GB of COGs, and terrio does that work faster. The down-sampled products read the whole 145 GB 4 ft DEM, which takes most of their time in both tools, so the gap is smaller. Extracting the 4 ft DEM from its zip file took another 42 minutes, once for all three products made from it.

### Which 100 ft tiles

`check_100ft_alignment.py` compared each 100 ft candidate with the plain average of the 25 x 25 block of 4 ft cells inside each 100 ft cell, on the candidate's own grid, in 60 random windows of 200 x 200 cells (about 2.37 million cells):

| 100 ft raster | Mean difference, ft | Mean absolute, ft | RMS, ft | 99th percentile, ft | Largest, ft |
| --- | --- | --- | --- | --- | --- |
| v3 DEM on its own grid | -0.016 | 1.66 | 2.54 | 9.70 | 93.9 |
| v3 re-gridded onto the tiles (`100ft-from-v3`) | -0.016 | 1.56 | 2.38 | 8.86 | 68.4 |
| Down-sampled from 4 ft (`100ft`) | +0.000 | 1.07 | 1.50 | 4.63 | 25.8 |

- The `100ft` tiles are the closest to the 4 ft data. Their remaining difference from the block average comes from the bilinear kernel, which reaches half a cell beyond each 100 ft cell and so smooths a little more than a plain average (mean difference zero).
- The v3 DEM is not a block average of this 4 ft DEM on its own grid, nor a GDAL bilinear down-sampling of it: its differences are larger than those of the `100ft` tiles, and it covers ground where the 4 ft DEM has no data (see "Tiles and DEM coverage"). It was probably made from other source data, or with a different method such as point sampling; this check cannot tell which.
- Re-gridding v3 onto the tile grid moves values by 7.27 ft on average (absolute), with a 99th percentile up to 32.7 ft in a tile and a largest change of 124 ft. It does not make v3 worse against the 4 ft data, because the bilinear smoothing evens out some of its spikes, but it remains further from the 4 ft data than the `100ft` tiles.

For the Upper Tennessee, the `100ft` tiles (or `96ft` for the repository's hydrology scheme) are recommended over `100ft-from-v3`.

## Changes to the original repository

None of the original files are changed. `git log -- ffrd-grid-tiling` shows the copy added in one commit and nothing after it. The scheme options used for the Upper Tennessee are command-line arguments of `tiles.py`:

| What | Original | Upper Tennessee |
| --- | --- | --- |
| Boundary | `data/huc4-conus-simplified.gpkg` (all CONUS HUC-4) | `Upper_Tennessee_MUs.shp` |
| Coarse scheme | 196,608 ft tiles at 96 ft (`generate-tiles.sh`) | same for `96ft`; 204,800 ft tiles at 100 ft for `100ft` and `100ft-from-v3` |
| Fine scheme | 98,304 ft tiles at 4 ft | same |
| Buffer, origin | 10 miles, 0,0 | same |

ffrd-grid-tiling has no step that cuts a DEM into tiles. The scripts in `scripts/` add that step.

Points in the original repository that a user may trip over:

- The README gives the tile ID format as `C±#######_R±#######` (seven digits). The code writes a sign and six digits, for example `C+000031`.
- The letter `R` is used for both the resolution and the row in a tile ID (`T98304_R4_C+000031_R+000047`). The position tells them apart.
- `test_cog.py` labels its projection "US survey foot", but its WKT, like `tiles.py` and the README, uses the international foot (0.3048 m).
- The usage example in the `tiles.py` docstring calls the script `make_conus_tiling_geoparquet.py` and uses 32 ft cells.

## Notes on terrio

terrio 0.12.0 reimplements GDAL's raster tools in Rust and needs no GDAL install. Points found while writing `tile_dem_terrio.py` from the draft script:

- terrio's COG writer ignores `STATISTICS=YES`, and adding statistics to a finished COG with `terrio.edit_raster` breaks the COG layout. The tiler computes the statistics from the tile in memory and writes them with the tile. They match GDAL's to within 2e-10 ft.
- `Raster.transform` is a GDAL-order tuple `(x0, a, b, y0, d, e)`. The draft script read it as an affine object (`t.a`, `t.c`) and would fail at that line.
- The draft snapped each tile outward to the DEM grid, so a tile would not match its scheme square when the grids are offset.
- terrio reads and writes the DEM's compound CRS (Albers plus NAVD88). It does not read the vertical part of GeoTIFFs written by GDAL, although GDAL reads it from both.
- GDAL drops the vertical part of the CRS when it reads these GeoTIFFs unless `GTIFF_REPORT_COMPD_CS=YES` is set. `tile_dem_rasterio.py` and `compare_tiles.py` set it.
- terrio gave the same values as GDAL in every product and was faster in each (see "Timing").
