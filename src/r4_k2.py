"""Round 4 K2: GLCLU pre-storm height vs a reference canopy height on stable forest inside the kept patches.
  latitude < 52:  GEDI-Landsat 2019 (Potapov, NAFR mosaic; one full row every STEP rows of the 0.00025 deg grid)
  latitude >= 52: ETH global canopy height 2020 (Lang et al. 2023; random 1024 x 1024 blocks of the 10 m COG tiles,
                  every 3rd pixel)
Stable forest: Hansen treecover2000 >= 30, EFDA forest mask, no EFDA disturbance (agents 1-4) in any stored year.
Pass: Spearman >= 0.5 and median absolute difference <= 5 m.
Run: python src/r4_k2.py [storms] -> data/derived/k2_r4.json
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
from pyproj import Transformer
from scipy.stats import spearmanr
from shapely.geometry import box

sys.path.insert(0, os.path.dirname(__file__))
from config import RAW, DER  # noqa: E402
from cells import decode_height  # noqa: E402
from r4_config import R4, epoch  # noqa: E402

R4RAW = RAW / "r4"
GEDI = "/vsicurl/https://gladxfer.umd.edu/Potapov/Forest_height_2019/Forest_height_2019_NAFR.tif"
ETH = "/vsicurl/https://libdrive.ethz.ch/public.php/webdav/3deg_cogs/ETH_GlobalCanopyHeight_10m_2020_{ns}{la:02d}{ew}{lo:03d}_Map.tif"
STEP = 40
NBLK = 40
ENV = dict(GDAL_HTTP_MAX_RETRY="10", GDAL_HTTP_RETRY_DELAY="10", GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR",
           VSI_CACHE="FALSE", GDAL_HTTP_USERPWD="cO8or7iOe5dT2Rt:")
TO_EA = Transformer.from_crs(4326, 3035, always_xy=True)
RNG = np.random.default_rng(42)
# K2_MODE=posthoc (not registered): ETH averaged over 3 x 3 pixels (30 m) instead of every 3rd 10 m pixel
POSTHOC = os.environ.get("K2_MODE") == "posthoc"


def kept_area(s):
    p = pd.read_parquet(DER / "r4_patches.parquet")
    p = p[p.keep & (p.storm == s)]
    u = shapely.union_all([box(x * 5000, y * 5000, x * 5000 + 5000, y * 5000 + 5000) for x, y in zip(p.px, p.py)])
    dom = gpd.read_file(DER / f"r4_domain_{s}.gpkg", engine="pyogrio").to_crs(3035).geometry.iloc[0]
    return gpd.GeoSeries([u.intersection(dom)], crs=3035).to_crs(4326).iloc[0]


def sample_ll(paths, lon, lat, fill=0):
    """Nearest-pixel values of EPSG:4326 rasters at points (reads the bbox window per raster)."""
    out = np.full(len(lon), fill, dtype=np.int32)
    for p in paths:
        with rasterio.open(p) as r:
            b = r.bounds
            m = (lon >= b.left) & (lon < b.right) & (lat > b.bottom) & (lat <= b.top)
            if not m.any():
                continue
            rr = ((b.top - lat[m]) / r.res[1]).astype(int)
            cc = ((lon[m] - b.left) / r.res[0]).astype(int)
            r0, c0 = rr.min(), cc.min()
            a = r.read(1, window=Window(c0, r0, cc.max() - c0 + 1, rr.max() - r0 + 1))
            out[m] = a[rr - r0, cc - c0]
    return out


def efda_stable(s, lon, lat):
    """True where the EFDA forest mask is 1 and no disturbance is recorded in any stored year."""
    plan = json.load(open(DER / "r4_efda_plan.json"))
    x, y = TO_EA.transform(lon, lat)
    ok = np.zeros(len(lon), bool)
    for c, v in plan.items():
        if s not in v["storms"]:
            continue
        with rasterio.open(R4RAW / "efda" / f"{c}_mask.tif") as mk, rasterio.open(R4RAW / "efda" / f"{c}_agent.tif") as ag:
            b = mk.bounds
            m = (x >= b.left) & (x < b.right) & (y > b.bottom) & (y <= b.top)
            if not m.any():
                continue
            idx = np.nonzero(m)[0]
            rr = ((b.top - y[m]) / 30).astype(int)
            cc = ((x[m] - b.left) / 30).astype(int)
            key = (rr // 600) * 100000 + cc // 600            # 18 km chunks keep windows small
            for k in np.unique(key):
                j = key == k
                r0, c0 = rr[j].min(), cc[j].min()
                w = Window(c0, r0, cc[j].max() - c0 + 1, rr[j].max() - r0 + 1)
                fm = mk.read(1, window=w)[rr[j] - r0, cc[j] - c0] == 1
                a = ag.read(window=w)[:, rr[j] - r0, cc[j] - c0]
                ok[idx[j]] = fm & ~((a >= 1) & (a <= 4)).any(0)
    return ok


def gedi_points(area):
    seg = area.intersection(box(-180, -90, 180, 52.0))
    if seg.is_empty:
        return np.array([]), np.array([]), np.array([])
    L, H = [], []
    with rasterio.open(GEDI) as g:
        gb = g.bounds
        x0, y0, x1, y1 = seg.bounds
        r_top = int(np.ceil((gb.top - y1) / 0.00025))
        r_bot = int(np.floor((gb.top - y0) / 0.00025))
        for r in range((r_top // STEP + 1) * STEP, r_bot, STEP):
            lat = gb.top - (r + 0.5) * 0.00025
            line = seg.intersection(shapely.LineString([(x0 - 1, lat), (x1 + 1, lat)]))
            if line.is_empty:
                continue
            lx0, _, lx1, _ = line.bounds
            c0 = int(np.floor((lx0 - gb.left) / 0.00025))
            c1 = int(np.ceil((lx1 - gb.left) / 0.00025))
            if c1 <= c0:
                continue
            gv = g.read(1, window=Window(c0, r, c1 - c0, 1))[0][::3]
            lons = gb.left + (np.arange(c0, c1)[::3] + 0.5) * 0.00025
            ins = shapely.contains_xy(seg, lons, np.full(len(lons), lat))
            L.append(np.column_stack([lons[ins], np.full(ins.sum(), lat)]))
            H.append(gv[ins].astype(float))
    if not L:
        return np.array([]), np.array([]), np.array([])
    P = np.concatenate(L)
    h = np.concatenate(H)
    ok = h <= 60
    return P[ok, 0], P[ok, 1], h[ok]


def eth_points(area):
    seg = area.intersection(box(-180, 52.0, 180, 90))
    if seg.is_empty:
        return np.array([]), np.array([]), np.array([])
    x0, y0, x1, y1 = seg.bounds
    cands = []
    for la in range(int(np.floor(y0 / 3) * 3), int(np.floor(y1 / 3) * 3) + 1, 3):
        for lo in range(int(np.floor(x0 / 3) * 3), int(np.floor(x1 / 3) * 3) + 1, 3):
            for br in range(36):
                for bc in range(36):
                    cy = la + 3 - (br + 0.5) * 3 / 36
                    cx = lo + (bc + 0.5) * 3 / 36
                    cands.append((la, lo, br, bc, cx, cy))
    cands = [c for c in cands if seg.contains(shapely.Point(c[4], c[5]))]
    if not cands:
        return np.array([]), np.array([]), np.array([])
    pick = RNG.choice(len(cands), size=min(NBLK, len(cands)), replace=False)
    L1, L2, H = [], [], []
    for i in pick:
        la, lo, br, bc, _, _ = cands[i]
        url = ETH.format(ns="N" if la >= 0 else "S", la=abs(la), ew="E" if lo >= 0 else "W", lo=abs(lo))
        try:
            with rasterio.open(url) as r:
                a = r.read(1, window=Window(bc * 1024, br * 1024, 1024, 1024))
                if POSTHOC:
                    h3, w3 = a.shape[0] // 3, a.shape[1] // 3
                    b = a[:h3 * 3, :w3 * 3].reshape(h3, 3, w3, 3).astype(float)
                    b[b == 255] = np.nan
                    with np.errstate(all="ignore"):
                        mean = np.nanmean(b, axis=(1, 3))
                    a = np.where(np.isfinite(mean), np.round(mean), 255).astype(np.uint8)
                else:
                    a = a[::3, ::3]
                tr = r.transform
        except rasterio.errors.RasterioIOError as e:
            print("  ETH miss", url, e, flush=True)
            continue
        rr, cc = np.mgrid[0:a.shape[0], 0:a.shape[1]]
        lons = tr.c + (bc * 1024 + cc * 3 + (1.5 if POSTHOC else 0.5)) * tr.a
        lats = tr.f + (br * 1024 + rr * 3 + (1.5 if POSTHOC else 0.5)) * tr.e
        m = (a != 255) & shapely.contains_xy(seg, lons, lats)
        L1.append(lons[m])
        L2.append(lats[m])
        H.append(a[m].astype(float))
    if not L1:
        return np.array([]), np.array([]), np.array([])
    return np.concatenate(L1), np.concatenate(L2), np.concatenate(H)


def stats(g, r):
    if len(g) < 1000:
        return dict(n=int(len(g)), validated=False)
    return dict(n=int(len(g)), spearman=float(spearmanr(g, r).statistic), median_abs_diff=float(np.median(np.abs(g - r))),
                median_glclu=float(np.median(g)), median_ref=float(np.median(r)), validated=True)


def k2(s):
    area = kept_area(s)
    gl_files = sorted(glob.glob(str(R4RAW / f"glclu{epoch(s)}_*.tif")))
    tc_files = sorted(glob.glob(str(R4RAW / "tc30_*.tif")))
    out, G, Rf = {}, [], []
    with rasterio.Env(**ENV):
        for name, fn in (("GEDI_below_52N", gedi_points), ("ETH_above_52N", eth_points)):
            lon, lat, ref = fn(area)
            if len(lon) == 0:
                continue
            h = decode_height(sample_ll(gl_files, lon, lat).astype(np.uint8))
            tc = sample_ll(tc_files, lon, lat)
            st = efda_stable(s, lon, lat)
            m = np.isfinite(h) & (tc == 1) & st
            out[name] = stats(h[m], ref[m])
            G.append(h[m])
            Rf.append(ref[m])
            print(f"  {s} {name}: {out[name]}", flush=True)
    if G:
        out.update(stats(np.concatenate(G), np.concatenate(Rf)))
    v = out.get("validated", False)
    out["pass_"] = bool(v and out["spearman"] >= 0.5 and out["median_abs_diff"] <= 5)
    return out


def main(storms):
    path = DER / ("k2_r4_posthoc.json" if POSTHOC else "k2_r4.json")
    res = json.load(open(path)) if path.exists() else {}
    for s in storms:
        res[s] = k2(s)
        print(s, res[s], flush=True)
        json.dump(res, open(path, "w"), indent=1)


if __name__ == "__main__":
    main(sys.argv[1:] or list(R4))
    os._exit(0)
