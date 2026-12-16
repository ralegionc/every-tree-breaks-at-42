"""Round 4 build: at-risk forest pixels and disturbances per 1 km cell x class x year, for the kept 5 km patches.
Height table also carries the exposure covariates (Q3), summed so the analysis can use cell-class means:
  tpi  = elevation minus mean elevation within 500 m (Copernicus DEM GLO-30, m)
  le   = log(1 + distance to nearest non-forest pixel, capped at 300 m); non-forest = Hansen treecover2000 < 30
         or an EFDA disturbance in Y-8 .. Y-4 (before the baseline)
Outputs: data/derived/r4_height_<storm>.parquet  (cx, cy, cls, tb, eb, year, n, e1, e2, stpi, sle)
         data/derived/r4_species_<storm>.parquet (cx, cy, cls, year, n, e1, e2)
Run: python src/r4_build.py <storms>
"""
import os
import sys
import glob
import json
import time
import numpy as np
import pandas as pd
import geopandas as gpd
import rasterio
from rasterio import features
from rasterio.transform import Affine
from rasterio.warp import reproject, Resampling
from rasterio.windows import from_bounds
from scipy.ndimage import distance_transform_edt
from scipy.signal import fftconvolve
from concurrent.futures import ProcessPoolExecutor

sys.path.insert(0, os.path.dirname(__file__))
from config import RAW, DER  # noqa: E402
from cells import decode_height  # noqa: E402
from r4_config import Y, D, epoch, baseline  # noqa: E402

R4RAW = RAW / "r4"
BLK = 50000            # processing block (m), aligned to the 5 km patch grid
RES = 30.0
MG = 20                # margin pixels (600 m): TPI radius 500 m, edge cap 300 m
SPECIES = ["spruce", "pine", "fir", "beech", "oak"]
SP_CLASS = np.array([0, 1, 2, 3, 3])
HBIN_EDGES = np.arange(6, 32, 2)
TPI_EDGES = np.array([-20, -10, -5, -2, 2, 5, 10, 20], float)
EDGE_EDGES = np.array([35, 61, 91, 151, 299], float)      # 30 | 42-60 | 67-90 | 95-150 | 150-299 | 300
DEM = "/vsicurl/https://copernicus-dem-30m.s3.amazonaws.com/Copernicus_DSM_COG_10_{ns}{la:02d}_00_{ew}{lo:03d}_00_DEM/Copernicus_DSM_COG_10_{ns}{la:02d}_00_{ew}{lo:03d}_00_DEM.tif"
ENV = dict(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR", CPL_VSIL_CURL_ALLOWED_EXTENSIONS=".tif",
           GDAL_HTTP_MAX_RETRY="5", GDAL_HTTP_RETRY_DELAY="5", VSI_CACHE="TRUE", GDAL_CACHEMAX=256)

_disk = None


def disk():
    global _disk
    if _disk is None:
        r = 500.0 / RES
        k = int(np.ceil(r))
        yy, xx = np.mgrid[-k:k + 1, -k:k + 1]
        d = ((xx ** 2 + yy ** 2) <= r ** 2).astype(np.float32)
        _disk = d / d.sum()
    return _disk


def warp(paths, shape, T, resampling=Resampling.nearest, dtype="uint8", fill=0, band=1):
    out = np.full(shape, fill, dtype=dtype)
    for p in paths:
        try:
            with rasterio.open(p) as src:
                tmp = np.full(shape, fill, dtype=dtype)
                reproject(rasterio.band(src, band), tmp, dst_transform=T, dst_crs="EPSG:3035", resampling=resampling,
                          src_nodata=src.nodata, dst_nodata=fill)
                m = tmp != fill
                out[m] = tmp[m]
        except rasterio.errors.RasterioIOError:
            continue
    return out


def dem_paths(lonlat_bounds):
    x0, y0, x1, y1 = lonlat_bounds
    out = []
    for la in range(int(np.floor(y0)), int(np.floor(y1)) + 1):
        for lo in range(int(np.floor(x0)), int(np.floor(x1)) + 1):
            out.append(DEM.format(ns="N" if la >= 0 else "S", la=abs(la), ew="E" if lo >= 0 else "W", lo=abs(lo)))
    return out


def block_job(args):
    s, bx, by, kept_cells, dom_wkb, efda_files, tc_files, gl_files, sp_files = args
    from shapely import wkb, contains_xy
    from rasterio.warp import transform_bounds
    y = Y(s)
    years_all = list(range(y - 8, D(s) + 2))
    out_years = baseline(s) + [D(s), D(s) + 1]
    X0, Y1 = bx * BLK, (by + 1) * BLK
    n = int(round(BLK / RES))                     # 1667 px; pixel edges on the 30 m grid
    c0 = int(np.floor(X0 / RES)) - MG
    r0 = int(np.ceil(Y1 / RES)) + MG
    W = H = n + 2 * MG
    T = Affine(RES, 0, c0 * RES, 0, -RES, r0 * RES)
    shape = (H, W)
    with rasterio.Env(**ENV):
        # EFDA agent (years_all) and forest mask
        A = np.full((len(years_all),) + shape, 255, np.uint8)
        FM = np.zeros(shape, bool)
        bnds = (T.c, T.f - H * RES, T.c + W * RES, T.f)
        for c, (ag, mk, y0c) in efda_files.items():
            with rasterio.open(mk) as m:
                b = m.bounds
                if b.left >= bnds[2] or b.right <= bnds[0] or b.bottom >= bnds[3] or b.top <= bnds[1]:
                    continue
                w = from_bounds(*bnds, m.transform).round_offsets().round_lengths()
                fm = m.read(1, window=w, boundless=True, fill_value=0) == 1
            with rasterio.open(ag) as a:
                idx = [yy - y0c + 1 for yy in years_all]
                aa = a.read(idx, window=w, boundless=True, fill_value=255)
            FM |= fm
            A[:, fm] = aa[:, fm]
        if not FM.any():
            return None
        tc = warp(tc_files, shape, T)
        gl = warp(gl_files, shape, T)
        lb = transform_bounds("EPSG:3035", "EPSG:4326", *bnds)
        dem = warp(dem_paths(lb), shape, T, Resampling.bilinear, "float32", fill=-9999)
        probs = np.stack([warp([sp_files[sp]], shape, T) for sp in SPECIES])
    # cells / patches / domain for core pixels
    xs = T.c + (np.arange(W) + 0.5) * RES
    ys = T.f - (np.arange(H) + 0.5) * RES
    core = np.zeros(shape, bool)
    core[MG:MG + n, MG:MG + n] = True
    CX = np.floor(xs / 1000).astype(np.int32)[None, :].repeat(H, 0)
    CY = np.floor(ys / 1000).astype(np.int32)[:, None].repeat(W, 1)
    PXg = np.floor_divide(CX, 5)
    PYg = np.floor_divide(CY, 5)
    keepp = np.isin(PXg.astype(np.int64) * 100000 + PYg, kept_cells)
    dom = wkb.loads(dom_wkb)
    dm = features.rasterize([(dom, 1)], out_shape=shape, transform=T, dtype="uint8").astype(bool)
    base = FM & (tc == 1) & core & keepp & dm
    if not base.any():
        return None
    # exposure covariates
    i_edge = [k for k, yy in enumerate(years_all) if yy <= y - 4]
    dist_old = ((A[i_edge] >= 1) & (A[i_edge] <= 4)).any(0)
    nonforest = (tc == 0) | dist_old
    ed = np.minimum(distance_transform_edt(~nonforest) * RES, 300.0) if nonforest.any() else np.full(shape, 300.0)
    le = np.log1p(ed)
    dv = dem.copy()
    dv[dv == -9999] = np.nan
    dmean = np.nan_to_num(dv, nan=np.nanmean(dv) if np.isfinite(dv).any() else 0.0)
    tpi = dmean - fftconvolve(dmean, disk(), mode="same")
    good_dem = np.isfinite(dv)
    # classes
    hgt = decode_height(gl)
    hb = np.digitize(np.nan_to_num(hgt, nan=-1), HBIN_EDGES) - 1
    top = probs.argmax(0)
    spc = SP_CLASS[top]
    spc[probs.max(0) < 50] = -1
    rr, cc = np.nonzero(base)
    ap = A[:, rr, cc]
    dist = (ap >= 1) & (ap <= 4)
    valid = ap != 255
    cx, cy = CX[rr, cc], CY[rr, cc]
    h_, s_ = hb[rr, cc], spc[rr, cc]
    tp, lg, gd = tpi[rr, cc], le[rr, cc], good_dem[rr, cc]
    tb = np.digitize(tp, TPI_EDGES).astype(np.int8)
    eb = np.digitize(ed[rr, cc], EDGE_EDGES).astype(np.int8)
    Hp, Sp = [], []
    for yr in out_years:
        i = yr - years_all[0]
        prior = dist[i - 5:i].any(0)
        risk = valid[i] & ~prior & (ap[i] != 2)
        e1 = risk & np.isin(ap[i], (1, 3, 4))
        e2 = risk & np.isin(ap[i], (1, 4))
        k = risk & (h_ >= 0) & gd
        if k.any():
            df = pd.DataFrame(dict(cx=cx[k], cy=cy[k], cls=h_[k].astype(np.int8), tb=tb[k], eb=eb[k], e1=e1[k], e2=e2[k],
                                   tpi=tp[k].astype(np.float64), le=lg[k].astype(np.float64)))
            g = df.groupby(["cx", "cy", "cls", "tb", "eb"]).agg(n=("e1", "size"), e1=("e1", "sum"), e2=("e2", "sum"),
                                                                stpi=("tpi", "sum"), sle=("le", "sum")).reset_index()
            g["year"] = yr
            Hp.append(g)
        k = risk & (s_ >= 0)
        if k.any():
            df = pd.DataFrame(dict(cx=cx[k], cy=cy[k], cls=s_[k].astype(np.int8), e1=e1[k], e2=e2[k]))
            g = df.groupby(["cx", "cy", "cls"]).agg(n=("e1", "size"), e1=("e1", "sum"), e2=("e2", "sum")).reset_index()
            g["year"] = yr
            Sp.append(g)
    return (pd.concat(Hp) if Hp else None, pd.concat(Sp) if Sp else None, int(base.sum()))


def jobs(s):
    p = pd.read_parquet(DER / "r4_patches.parquet")
    p = p[p.keep & (p.storm == s)]
    kept = (p.px.astype(np.int64) * 100000 + p.py).values
    dom = gpd.read_file(DER / f"r4_domain_{s}.gpkg", engine="pyogrio").to_crs(3035).geometry.iloc[0]
    plan = json.load(open(DER / "r4_efda_plan.json"))
    efda_files = {c: (str(R4RAW / "efda" / f"{c}_agent.tif"), str(R4RAW / "efda" / f"{c}_mask.tif"), v["y0"])
                  for c, v in plan.items() if s in v["storms"]}
    missing = [c for c, f in efda_files.items() if not os.path.exists(f[0]) or not os.path.exists(f[1])]
    if missing:
        raise SystemExit(f"{s}: EFDA missing for {missing}")
    tc_files = sorted(glob.glob(str(R4RAW / "tc30_*.tif")))
    gl_files = sorted(glob.glob(str(R4RAW / f"glclu{epoch(s)}_*.tif")))
    sp_files = {sp: str(R4RAW / f"sp_{s}_{sp}.tif") for sp in SPECIES}
    blocks = sorted(set(zip(np.floor_divide(p.px, 10), np.floor_divide(p.py, 10))))
    dw = dom.wkb
    return [(s, int(bx), int(by), kept, dw, efda_files, tc_files, gl_files, sp_files) for bx, by in blocks]


def build(s, workers=3):
    J = jobs(s)
    print(f"{s}: {len(J)} blocks", flush=True)
    t0 = time.time()
    H, S, npx = [], [], 0
    with ProcessPoolExecutor(workers) as ex:
        for k, r in enumerate(ex.map(block_job, J, chunksize=1)):
            if r is not None:
                if r[0] is not None:
                    H.append(r[0])
                if r[1] is not None:
                    S.append(r[1])
                npx += r[2]
            if (k + 1) % 10 == 0 or k + 1 == len(J):
                print(f"  {s} {k + 1}/{len(J)} blocks, {npx:,} forest px, {time.time() - t0:.0f}s", flush=True)
    h = pd.concat(H).groupby(["cx", "cy", "cls", "tb", "eb", "year"], as_index=False)[["n", "e1", "e2", "stpi", "sle"]].sum()
    sp = pd.concat(S).groupby(["cx", "cy", "cls", "year"], as_index=False)[["n", "e1", "e2"]].sum()
    h["storm"] = s
    sp["storm"] = s
    h.to_parquet(DER / f"r4_height_{s}.parquet", index=False)
    sp.to_parquet(DER / f"r4_species_{s}.parquet", index=False)
    print(f"{s} done: {npx:,} forest px; at risk in D {int(h[h.year == D(s)].n.sum()):,} (height), "
          f"{int(sp[sp.year == D(s)].n.sum()):,} (species)", flush=True)


if __name__ == "__main__":
    for s in sys.argv[1:]:
        if all((DER / f"r4_{k}_{s}.parquet").exists() for k in ("height", "species")):
            continue
        build(s, int(os.environ.get("NW", 3)))
    os._exit(0)
