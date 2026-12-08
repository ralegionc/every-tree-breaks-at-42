"""Round 3 build: at-risk forest pixels and disturbances per 1 km cell x stand class x year.
Inputs: EFDA agent stack + forest mask (efda.py), Hansen treecover2000, GLCLU pre-storm height (round 1 crops),
30 m species probabilities (species30.py), round 1 domain (dom_h).
Output: data/derived/r3_height_<storm>.parquet and r3_species_<storm>.parquet with columns
  cx, cy (1 km cell, EPSG 3035 km index), cls, year, n (at risk), e1 (agents 1,3,4), e2 (agents 1,4)
Run: python src/patches.py [storms]
"""
import os
import sys
import glob
import numpy as np
import pandas as pd
import geopandas as gpd
import rasterio
from rasterio import features
from rasterio.warp import reproject, Resampling
from rasterio.windows import Window

sys.path.insert(0, os.path.dirname(__file__))
from config import RAW, DER, STORMS, MAIN  # noqa: E402
from cells import decode_height  # noqa: E402
from efda import year_range, storm_year  # noqa: E402

EFDA = RAW / "efda"
SP30 = RAW / "species30"
ROWS = 1000
SPECIES = ["spruce", "pine", "fir", "beech", "oak"]
SP_CLASS = {"spruce": 0, "pine": 1, "fir": 2, "beech": 3, "oak": 3}   # 3 = broadleaf
HBIN_EDGES = np.arange(6, 32, 2)          # 6-8 -> 0, ..., 28-30 -> 11, >=30 -> 12
LOOKBACK = 5


def warp_into(paths, dst_shape, dst_transform, resampling=Resampling.nearest, dtype="uint8", fill=0):
    out = np.full(dst_shape, fill, dtype=dtype)
    for p in paths:
        with rasterio.open(p) as src:
            tmp = np.full(dst_shape, fill, dtype=dtype)
            reproject(rasterio.band(src, 1), tmp, dst_transform=dst_transform, dst_crs="EPSG:3035",
                      resampling=resampling, src_nodata=src.nodata, dst_nodata=fill)
            m = tmp != fill
            out[m] = tmp[m]
    return out


def process(storm):
    y0 = storm_year(storm)
    ya, yb = year_range(storm)
    years = list(range(y0 - 5, y0 + 2))           # outcome years: Y-5 .. Y+1
    cfg = STORMS[storm]
    dom = gpd.read_file(DER / f"domain_{storm}.gpkg").geometry.iloc[0]
    dom_ea = gpd.GeoSeries([dom], crs=4326).to_crs(3035).iloc[0]
    tc_paths = sorted(glob.glob(str(RAW / "hansen" / f"{storm}_treecover2000_*.tif")))
    gl_paths = sorted(glob.glob(str(RAW / "glclu" / f"{storm}_*.tif")))
    sp_paths = {sp: SP30 / f"{storm}_{sp}.tif" for sp in SPECIES}
    H, S = [], []
    for ag_path in sorted(EFDA.glob(f"{storm}_*_agent.tif")):
        mk_path = str(ag_path).replace("_agent.tif", "_mask.tif")
        with rasterio.open(ag_path) as ag, rasterio.open(mk_path) as mk:
            W, Ht = ag.width, ag.height
            for r0 in range(0, Ht, ROWS):
                win = Window(0, r0, W, min(ROWS, Ht - r0))
                T = ag.window_transform(win)
                A = ag.read(window=win)                       # (12, h, w) years ya..yb
                fm = mk.read(1, window=win) == 1
                shape = fm.shape
                dm = features.rasterize([(dom_ea, 1)], out_shape=shape, transform=T, dtype="uint8").astype(bool)
                base = fm & dm
                if not base.any():
                    continue
                tc = warp_into(tc_paths, shape, T)
                base &= tc >= 30
                if not base.any():
                    continue
                gl = warp_into(gl_paths, shape, T)
                hgt = decode_height(gl)
                hb = np.digitize(np.nan_to_num(hgt, nan=-1), HBIN_EDGES) - 1        # -1 below 6 m or nan
                probs = np.stack([warp_into([sp_paths[sp]], shape, T) for sp in SPECIES])
                top = probs.argmax(0)
                spc = np.array([SP_CLASS[s] for s in SPECIES])[top]
                spc[probs.max(0) < 50] = -1
                rows_, cols_ = np.nonzero(base)
                xs = T.c + (cols_ + 0.5) * T.a
                ys = T.f + (rows_ + 0.5) * T.e
                cx = np.floor(xs / 1000).astype(np.int32)
                cy = np.floor(ys / 1000).astype(np.int32)
                ap = A[:, rows_, cols_]                          # (12, npix)
                dist = (ap >= 1) & (ap <= 4)
                valid = ap != 255
                h_ = hb[rows_, cols_]
                s_ = spc[rows_, cols_]
                for yr in years:
                    i = yr - ya
                    prior = dist[i - LOOKBACK:i].any(0)
                    risk = valid[i] & ~prior & (ap[i] != 2)
                    e1 = risk & np.isin(ap[i], (1, 3, 4))
                    e2 = risk & np.isin(ap[i], (1, 4))
                    for cls, out in ((h_, H), (s_, S)):
                        k = risk & (cls >= 0)
                        if not k.any():
                            continue
                        df = pd.DataFrame({"cx": cx[k], "cy": cy[k], "cls": cls[k].astype(np.int8),
                                           "e1": e1[k], "e2": e2[k]})
                        g = df.groupby(["cx", "cy", "cls"]).agg(n=("e1", "size"), e1=("e1", "sum"), e2=("e2", "sum"))
                        g = g.reset_index()
                        g["year"] = yr
                        out.append(g)
                print(f"  {ag_path.name} rows {r0}-{r0 + shape[0]} of {Ht}: {base.sum():,} forest px", flush=True)
    for name, parts in (("height", H), ("species", S)):
        d = pd.concat(parts, ignore_index=True)
        d = d.groupby(["cx", "cy", "cls", "year"], as_index=False)[["n", "e1", "e2"]].sum()
        d["storm"] = storm
        d.to_parquet(DER / f"r3_{name}_{storm}.parquet", index=False)
        print(storm, name, len(d), "rows,", int(d[d.year == y0].n.sum()), "px at risk in Y", flush=True)


def main(storms=None):
    for s in storms or MAIN:
        if not list(EFDA.glob(f"{s}_*_agent.tif")):
            print(s, "no EFDA crop yet", flush=True)
            continue
        if all((DER / f"r3_{k}_{s}.parquet").exists() for k in ("height", "species")):
            continue
        print(s, flush=True)
        process(s)


if __name__ == "__main__":
    main(sys.argv[1:] or None)
