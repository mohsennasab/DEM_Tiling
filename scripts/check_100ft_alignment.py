#!/usr/bin/env python3
"""Check 100 ft rasters against the 4 ft DEM.

Any 100 ft grid whose cell edges fall on multiples of 4 ft holds whole 4 ft
cells, so the plain average of the 25 x 25 block of 4 ft cells inside a 100 ft
cell is a direct measure of that cell from the full-resolution data. This
script compares each candidate raster with those block averages, on the
candidate's own grid, in random sample windows. For the Upper Tennessee the
candidates are:

- the official 100 ft v3 DEM, on its own grid (offset 88 ft and 36 ft from the
  origin-anchored grid). This also shows how v3 was made from the 4 ft DEM.
- the v3 DEM re-gridded onto the origin-anchored tiles (bilinear)
- the tiles down-sampled from the 4 ft DEM (bilinear, as the SOP asks)

Blocks with any nodata cell are left out.

Example:
    python check_100ft_alignment.py --dem-4ft UpperTN_4FT.tif ^
        --candidate "Official v3=UpperTN_HUC4_100ft_v3.tif" ^
        --candidate "v3 re-gridded=Results/rasterio/100ft-from-v3/dem_upper-tennessee_100ft.vrt" ^
        --candidate "From 4 ft=Results/rasterio/100ft/dem_upper-tennessee_100ft.vrt" ^
        --out Results/comparison/upper-tennessee_100ft_alignment.md
"""

from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path

import numpy as np
import rasterio
from rasterio.windows import Window

NODATA = -9999.0


def block_mean(fine: np.ndarray, k: int) -> np.ndarray:
    """k x k block averages; NaN where any fine cell is NaN."""
    r, c = fine.shape[0] // k, fine.shape[1] // k
    return fine[: r * k, : c * k].reshape(r, k, c, k).mean(axis=(1, 3))


def read_float(ds, win: Window) -> np.ndarray:
    a = ds.read(1, window=win, boundless=True, fill_value=ds.nodata).astype("float64")
    a[a == ds.nodata] = np.nan
    return a


def coarse_vs_fine(fine, coarse, x0: float, y1: float, n: int) -> np.ndarray:
    """Differences coarse minus 4 ft block average for the n x n coarse cells whose
    upper-left corner is (x0, y1). x0 and y1 must lie on both grids."""
    fx, fy, fr = fine.transform.c, fine.transform.f, fine.transform.a
    cx, cy, cr = coarse.transform.c, coarse.transform.f, coarse.transform.a
    k = int(round(cr / fr))
    fcol, frow = (x0 - fx) / fr, (fy - y1) / fr
    ccol, crow = (x0 - cx) / cr, (cy - y1) / cr
    assert abs(fcol - round(fcol)) < 1e-6 and abs(frow - round(frow)) < 1e-6, "window not on the 4 ft grid"
    assert abs(ccol - round(ccol)) < 1e-6 and abs(crow - round(crow)) < 1e-6, "window not on the coarse grid"
    f = read_float(fine, Window(round(fcol), round(frow), n * k, n * k))
    c = read_float(coarse, Window(round(ccol), round(crow), n, n))
    d = c - block_mean(f, k)
    return d[np.isfinite(d)]


def summary(d: np.ndarray) -> str:
    a = np.abs(d)
    return (f"{d.size:,} cells | {d.mean():+.3f} | {a.mean():.3f} | {np.sqrt((d**2).mean()):.3f} | "
            f"{np.percentile(a, 99):.2f} | {a.max():.2f}")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dem-4ft", required=True)
    ap.add_argument("--candidate", action="append", required=True, metavar="LABEL=PATH",
                    help="A 100 ft raster or VRT to check, with a label. Repeat for each candidate. "
                         "The first one sets where the sample windows fall.")
    ap.add_argument("--out", required=True, help="Markdown report")
    ap.add_argument("--samples", type=int, default=60, help="Number of sample windows (default 60)")
    ap.add_argument("--size", type=int, default=200, help="Window size in 100 ft cells (default 200)")
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()

    cands = [c.split("=", 1) for c in args.candidate]
    n = args.size
    rng = np.random.default_rng(args.seed)
    diffs = {label: [] for label, _ in cands}
    used = 0
    fine = rasterio.open(args.dem_4ft)
    ds = {label: rasterio.open(path) for label, path in cands}
    first = ds[cands[0][0]]
    try:
        tries = 0
        while used < args.samples and tries < 50 * args.samples:
            tries += 1
            i = rng.integers(0, first.width - n - 2)
            j = rng.integers(0, first.height - n - 2)
            if np.isnan(read_float(first, Window(i, j, n, n))).mean() > 0.2:
                continue  # mostly outside the DEM
            x0, y1 = first.transform.c + i * 100.0, first.transform.f - j * 100.0
            for label, d in ds.items():
                # nearest corner on this candidate's grid inside the window
                gx, gy = d.transform.c, d.transform.f
                xc = gx + math.ceil(round((x0 - gx) / 100.0, 6)) * 100.0
                yc = gy - math.ceil(round((gy - y1) / 100.0, 6)) * 100.0
                diffs[label].append(coarse_vs_fine(fine, d, xc, yc, n - 1))
            used += 1
            print(f"[{used}/{args.samples}] window at {x0:.0f}, {y1:.0f}", flush=True)
    finally:
        fine.close()
        for d in ds.values():
            d.close()

    lines = [
        "# 100 ft alignment check against the 4 ft DEM",
        "",
        f"{used} random windows of about {n} x {n} cells of 100 ft. Each 100 ft value is compared with the plain",
        "average of the 25 x 25 block of 4 ft cells inside it, on that raster's own grid. Differences are the",
        "100 ft value minus the block average, in feet. Blocks with any nodata cell are left out.",
        "",
        "| 100 ft raster | Cells | Mean difference | Mean absolute | RMS | 99th percentile absolute | Largest absolute |",
        "| --- | --- | --- | --- | --- | --- | --- |",
    ]
    lines += [f"| {label} | {summary(np.concatenate(diffs[label]))} |" for label, _ in cands]
    lines += ["", f"- 4 ft DEM: `{args.dem_4ft}`"] + [f"- {label}: `{path}`" for label, path in cands]
    Path(args.out).write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    sys.exit(main())
