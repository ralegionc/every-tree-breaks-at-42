"""Round 3 kill tests that need rasters or polygons:
K2  GLCLU pre-storm height vs GEDI-Landsat 2019 height on stable forest (every 20th row of the GEDI grid)
K4b Landes: EFDA damage-year share vs FORWIND (IGN) damaged share per 5 km patch
K5  Landes species legend: pine >= 60 %, spruce <= 5 % of species-classified forest
Run: python src/r3_checks.py  ->  data/derived/k2_r3.json, k45_r3.json
"""
import os
import sys
import glob
import json
import numpy as np
import pandas as pd
import geopandas as gpd
import rasterio
import shapely
from rasterio.windows import Window
from scipy.stats import spearmanr, pearsonr
from shapely.geometry import box

sys.path.insert(0, os.path.dirname(__file__))
from config import RAW, DER, MAIN  # noqa: E402
from cells import decode_height, storm_polys  # noqa: E402
import analysis_r3 as A  # noqa: E402

GEDI = "/vsicurl/https://gladxfer.umd.edu/Potapov/Forest_height_2019/Forest_height_2019_NAFR.tif"
STEP = 20
ENV = dict(GDAL_HTTP_MAX_RETRY="10", GDAL_HTTP_RETRY_DELAY="10", GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR",
           VSI_CACHE="FALSE")


def k2(storm, gedi):
    dom = gpd.read_file(DER / f"domain_{storm}.gpkg").geometry.iloc[0]
    gb = gedi.bounds
    xs, ys = [], []
    out = dict(glclu=[], gedi=[])
    for gp in sorted(glob.glob(str(RAW / "glclu" / f"{storm}_*.tif"))):
        tile = os.path.basename(gp)[len(storm) + 1:-4]
        tcp = RAW / "hansen" / f"{storm}_treecover2000_{tile}.tif"
        lyp = RAW / "hansen" / f"{storm}_lossyear_{tile}.tif"
        with rasterio.open(gp) as gl, rasterio.open(tcp) as tc, rasterio.open(lyp) as ly:
            b = gl.bounds
            if b.bottom >= 52.0:
                continue
            seg = box(b.left, b.bottom, b.right, min(b.top, 52.0)).intersection(dom)
            if seg.is_empty:
                continue
            x0, y0, x1, y1 = seg.bounds
            # GEDI rows inside the segment, every STEP-th row of the GEDI grid
            r_top = int(np.ceil((gb.top - y1) / 0.00025))
            r_bot = int(np.floor((gb.top - y0) / 0.00025))
            c0 = int(np.floor((x0 - gb.left) / 0.00025))
            c1 = int(np.ceil((x1 - gb.left) / 0.00025))
            if c1 <= c0 or y1 <= y0:
                continue
            for r in range((r_top // STEP + 1) * STEP, r_bot, STEP):
                lat = gb.top - (r + 0.5) * 0.00025
                gv = gedi.read(1, window=Window(c0, r, c1 - c0, 1))[0]
                lons = gb.left + (np.arange(c0, c1) + 0.5) * 0.00025
                rr = int((b.top - lat) / 0.00025)
                cc = ((lons - b.left) / 0.00025).astype(int)
                okc = (cc >= 0) & (cc < gl.width)
                if rr < 0 or rr >= gl.height or not okc.any():
                    continue
                win = Window(0, rr, gl.width, 1)
                glv = gl.read(1, window=win)[0][cc[okc]]
                tcv = tc.read(1, window=win)[0][cc[okc]]
                lyv = ly.read(1, window=win)[0][cc[okc]]
                gvv = gv[okc]
                inside = shapely.contains_xy(dom, lons[okc], np.full(okc.sum(), lat))
                h = decode_height(glv)
                m = inside & (tcv >= 30) & ((lyv == 0) | (lyv > 19)) & np.isfinite(h) & (gvv <= 60)
                out["glclu"].append(h[m])
                out["gedi"].append(gvv[m].astype(float))
    g1 = np.concatenate(out["glclu"]) if out["glclu"] else np.array([])
    g2 = np.concatenate(out["gedi"]) if out["gedi"] else np.array([])
    if len(g1) < 1000:
        return dict(n=int(len(g1)), validated=False, pass_=False, note="too few pixels below 52 N to validate")
    rho = float(spearmanr(g1, g2).statistic)
    mad = float(np.median(np.abs(g1 - g2)))
    return dict(n=int(len(g1)), spearman=rho, median_abs_diff=mad, median_glclu=float(np.median(g1)),
                median_gedi=float(np.median(g2)), median_diff_gedi_minus_glclu=float(np.median(g2 - g1)),
                validated=True, pass_=bool(rho >= 0.5 and mad <= 5))


def landes():
    D, base = A.periods("Klaus")
    d = A.load("height", "Klaus")
    d = d[d.year == D]
    d["px"], d["py"] = d.cx // 5, d.cy // 5
    p = d.groupby(["px", "py"])[["n", "e1"]].sum().reset_index()
    p = p[p.n >= 200]
    p["geometry"] = [box(x * 5000, y * 5000, (x + 1) * 5000, (y + 1) * 5000) for x, y in zip(p.px, p.py)]
    P = gpd.GeoDataFrame(p, crs=3035)
    dom_f = gpd.read_file(DER / "domain_Klaus.gpkg").to_crs(3035).geometry.iloc[1]
    P = P[P.geometry.centroid.within(dom_f)].copy()
    polys = storm_polys("Klaus").to_crs(3035)
    polys["geometry"] = polys.geometry.make_valid()
    ov = gpd.overlay(P[["px", "py", "geometry"]], polys[["dd", "geometry"]], how="intersection", keep_geom_type=True)
    ov["dmg"] = ov.area / 1e6 * ov["dd"]
    dm = ov.groupby(["px", "py"]).dmg.sum()
    P = P.set_index(["px", "py"])
    P["fw"] = (dm.reindex(P.index).fillna(0) / (P.n * 0.0009)).clip(0, 1)
    P["efda"] = P.e1 / P.n
    r, pv = pearsonr(P.efda, P.fw)
    # K5 species legend
    s = A.load("species", "Klaus")
    s = s[s.year == D].copy()
    cx_m = (s.cx + 0.5) * 1000
    cy_m = (s.cy + 0.5) * 1000
    s = s[shapely.contains_xy(dom_f, cx_m.values, cy_m.values)]
    sh = s.groupby("cls").n.sum() / s.n.sum()
    return dict(K4b=dict(patches=int(len(P)), r=float(r), p=float(pv), pass_=bool(r >= 0.5),
                         mean_efda=float(P.efda.mean()), mean_forwind=float(P.fw.mean())),
                K5=dict(shares={int(k): float(v) for k, v in sh.items()}, classes="0 spruce, 1 pine, 2 fir, 3 broadleaf",
                        pine=float(sh.get(1, 0)), spruce=float(sh.get(0, 0)),
                        pass_=bool(sh.get(1, 0) >= 0.6 and sh.get(0, 0) <= 0.05)))


def main(which=("k2", "landes")):
    if "k2" in which:
        res = {}
        with rasterio.Env(**ENV), rasterio.open(GEDI) as gedi:
            for s in MAIN:
                if s == "Gudrun":
                    res[s] = dict(validated=False, pass_=False, note="above 52 N, excluded from P1 by design")
                    continue
                res[s] = k2(s, gedi)
                print(s, res[s], flush=True)
        json.dump(res, open(DER / "k2_r3.json", "w"), indent=1)
    if "landes" in which:
        out = landes()
        print(out, flush=True)
        json.dump(out, open(DER / "k45_r3.json", "w"), indent=1)
    os._exit(0)


if __name__ == "__main__":
    main(sys.argv[1:] or ("k2", "landes"))
