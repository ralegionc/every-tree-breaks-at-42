"""Build the per-storm ERA5-cell table: forest area, FORWIND damage, Hansen excess loss, height,
species shares and storm / placebo gusts. Run: python src/cells.py [storm ...]

Output: data/derived/cells_<storm>.parquet, one row per 0.25 deg ERA5 cell touching the storm box.
"""
import os
import sys
import glob
import numpy as np
import pandas as pd
import geopandas as gpd
import rasterio
import xarray as xr
from rasterio import features
from shapely.geometry import box as sbox

sys.path.insert(0, os.path.dirname(__file__))
from config import RAW, DER, STORMS, FORWIND  # noqa: E402

STEP = 0.25
HALF = STEP / 2
EA = 3035  # equal-area CRS for polygon areas


def decode_height(v):
    """GLAD GLCLU2000-2020 v2: terra-firma trees 25..48 and wetland trees 125..148 encode
    height = value - 22 (resp. 122) metres, 3 m to 25+ m. Checked against Hansen and Landes
    stand heights in K5 (src/checks.py)."""
    v = v.astype(np.int16)
    h = np.full(v.shape, np.nan, dtype=np.float32)
    m = (v >= 25) & (v <= 48)
    h[m] = v[m] - 22
    m = (v >= 125) & (v <= 148)
    h[m] = v[m] - 122
    return h


def storm_polys(storm):
    g = gpd.read_file(FORWIND, engine="pyogrio")
    m = np.ones(len(g), bool)
    for c, v in STORMS[storm]["sel"].items():
        m &= g[c].isin(v).values
    p = g[m].copy()
    dd = p["Damage_deg"].where(p["Damage_deg"] >= 0)
    if dd.notna().mean() > 0.5:   # provider reports degree for most polygons: fill with its median
        dd = dd.fillna(dd.median())
    else:                          # patch maps of thrown stands: full damage
        dd = dd.fillna(1.0)
    p["dd"] = dd.values
    return p


def domains(storm, polys):
    """Admin-1 domain (1 % rule) for D_H, and admin-1 x buffered hull for D_F (Addendum 1)."""
    a = gpd.read_file(RAW / "admin" / "ne_10m_admin_1_states_provinces.shp", engine="pyogrio")
    pe = polys.to_crs(EA)
    pts = gpd.GeoDataFrame({"ar": pe.area.values}, geometry=pe.representative_point().values, crs=EA)
    j = gpd.sjoin(pts, a.to_crs(EA)[["adm1_code", "geometry"]], predicate="within")
    share = j.groupby("adm1_code")["ar"].sum()
    share = share / share.sum()
    keep = share[share >= 0.01].index
    dom_h = a[a.adm1_code.isin(keep)].to_crs(EA).union_all()
    hull = pe.geometry.convex_hull.union_all().convex_hull.buffer(5000)
    dom_f = dom_h.intersection(hull)
    to4326 = lambda geom: gpd.GeoSeries([geom], crs=EA).to_crs(4326).iloc[0]
    return to4326(dom_h), to4326(dom_f)


def cell_grid(storm):
    lon0, lat0, lon1, lat1 = STORMS[storm]["box"]
    lons = np.arange(np.floor(lon0 / STEP) * STEP, lon1 + 1e-9, STEP)
    lats = np.arange(np.floor(lat0 / STEP) * STEP, lat1 + 1e-9, STEP)
    LO, LA = np.meshgrid(lons, lats)
    df = pd.DataFrame({"lon": LO.ravel().round(3), "lat": LA.ravel().round(3)})
    return df


def pixel_area_km2(lat, res=0.00025):
    return (res * 111.32) ** 2 * np.cos(np.radians(lat))


def hansen_stats(storm, cells, dom_h, dom_f):
    """Forest, pre-storm-intact forest, storm-window loss and baseline loss per cell (km2)."""
    cfg = STORMS[storm]
    y0, y1 = cfg["loss"]
    ys = y0 - 2000
    cols = ["F_h", "F_f", "loss_h", "base_h", "loss_f", "base_f"]
    acc = {c: np.zeros(len(cells)) for c in cols}
    key = {(r.lon, r.lat): i for i, r in enumerate(cells.itertuples())}
    n_years = y1 - y0 + 1
    for tc_path in sorted(glob.glob(str(RAW / "hansen" / f"{storm}_treecover2000_*.tif"))):
        ly_path = tc_path.replace("treecover2000", "lossyear")
        with rasterio.open(tc_path) as tc, rasterio.open(ly_path) as ly:
            assert tc.transform == ly.transform and tc.shape == ly.shape
            T = tc.transform
            H, W = tc.shape
            top = T.f
            x_left = T.c
            # group pixel rows / columns by the 0.25 deg cell their centre falls in
            rlat = top - (np.arange(H) + 0.5) * abs(T.e)
            rci = np.round(rlat / STEP).astype(int)
            row_edges = list(np.flatnonzero(np.diff(rci)) + 1)
            row_edges = [0] + row_edges + [H]
            clon = x_left + (np.arange(W) + 0.5) * T.a
            cci = np.round(clon / STEP).astype(int)
            cedges = [0] + list(np.flatnonzero(np.diff(cci)) + 1) + [W]
            for r0, r1 in zip(row_edges[:-1], row_edges[1:]):
                if r1 <= r0:
                    continue
                win = rasterio.windows.Window(0, r0, W, r1 - r0)
                tcv = tc.read(1, window=win)
                lyv = ly.read(1, window=win)
                wt = rasterio.windows.transform(win, T)
                mh = features.rasterize([(dom_h, 1)], out_shape=tcv.shape, transform=wt, dtype="uint8")
                mf = features.rasterize([(dom_f, 1)], out_shape=tcv.shape, transform=wt, dtype="uint8") \
                    if not dom_f.is_empty else np.zeros_like(mh)
                forest = (tcv >= 30) & ((lyv == 0) | (lyv >= ys - 3))   # intact before baseline years
                intact = forest & ((lyv == 0) | (lyv >= ys))             # intact at storm start
                lost = intact & (lyv >= ys) & (lyv <= y1 - 2000)
                base = forest & (lyv >= ys - 3) & (lyv <= ys - 1)
                lat_mid = top - (r0 + r1) / 2 * abs(T.e)
                cell_lat = round(rci[r0] * STEP, 3)
                pa = pixel_area_km2(lat_mid, abs(T.e))
                for c0, c1 in zip(cedges[:-1], cedges[1:]):
                    cell_lon = round(cci[c0] * STEP, 3)
                    i = key.get((cell_lon, cell_lat))
                    if i is None:
                        continue
                    sl = (slice(None), slice(c0, c1))
                    h_, f_ = mh[sl].astype(bool), mf[sl].astype(bool)
                    acc["F_h"][i] += (intact[sl] & h_).sum() * pa
                    acc["F_f"][i] += (intact[sl] & f_).sum() * pa
                    acc["loss_h"][i] += (lost[sl] & h_).sum() * pa
                    acc["loss_f"][i] += (lost[sl] & f_).sum() * pa
                    acc["base_h"][i] += (base[sl] & h_).sum() * pa / 3 * n_years
                    acc["base_f"][i] += (base[sl] & f_).sum() * pa / 3 * n_years
    for c in cols:
        cells[c] = acc[c]
    cells["land_h"] = np.nan  # filled by land_area()
    return cells


def land_area(cells, dom):
    """Cell area inside the domain (km2), for the >= 10 % forest rule."""
    out = np.zeros(len(cells))
    de = gpd.GeoSeries([dom], crs=4326).to_crs(EA).iloc[0]
    for i, r in enumerate(cells.itertuples()):
        cb = gpd.GeoSeries([sbox(r.lon - HALF, r.lat - HALF, r.lon + HALF, r.lat + HALF)], crs=4326).to_crs(EA).iloc[0]
        out[i] = cb.intersection(de).area / 1e6
    return out


def forwind_damage(cells, polys, dom_f):
    pe = polys.to_crs(EA)
    de = gpd.GeoSeries([dom_f], crs=4326).to_crs(EA).iloc[0]
    grid = gpd.GeoDataFrame(cells[["lon", "lat"]].copy(),
                            geometry=[sbox(r.lon - HALF, r.lat - HALF, r.lon + HALF, r.lat + HALF)
                                      for r in cells.itertuples()], crs=4326).to_crs(EA)
    grid["cid"] = np.arange(len(grid))
    pe = pe[["dd", "geometry"]].copy()
    pe["geometry"] = pe.geometry.make_valid().intersection(de)
    pe = pe[~pe.geometry.is_empty]
    ov = gpd.overlay(pe, grid[["cid", "geometry"]], how="intersection", keep_geom_type=True)
    ov["dmg"] = ov.area / 1e6 * ov["dd"]
    ov["mapped"] = ov.area / 1e6
    s = ov.groupby("cid")[["dmg", "mapped"]].sum()
    cells["dmg_f"] = s["dmg"].reindex(range(len(cells))).fillna(0).values
    cells["mapped_f"] = s["mapped"].reindex(range(len(cells))).fillna(0).values
    return cells


def heights(storm, cells, dom_h):
    """Median GLCLU tree height (m) and tree share, pre-storm epoch, inside the admin domain."""
    med = np.full(len(cells), np.nan)
    p75 = np.full(len(cells), np.nan)
    key = {(r.lon, r.lat): i for i, r in enumerate(cells.itertuples())}
    hist = {}
    for path in sorted(glob.glob(str(RAW / "glclu" / f"{storm}_*.tif"))):
        with rasterio.open(path) as r:
            # decimate 30 m -> 90 m for speed; medians are stable at that thinning
            a = r.read(1, out_shape=(r.height // 3, r.width // 3), resampling=rasterio.enums.Resampling.nearest)
            T = r.transform * rasterio.Affine.scale(r.width / a.shape[1], r.height / a.shape[0])
        m = features.rasterize([(dom_h, 1)], out_shape=a.shape, transform=T, dtype="uint8").astype(bool)
        h = decode_height(a)
        rows, cols = np.nonzero(m & np.isfinite(h))
        lon = T.c + (cols + 0.5) * T.a
        lat = T.f + (rows + 0.5) * T.e
        cl = np.round(np.round(lon / STEP) * STEP, 3)
        ca = np.round(np.round(lat / STEP) * STEP, 3)
        df = pd.DataFrame({"cl": cl, "ca": ca, "h": h[rows, cols]})
        for (x, y), g in df.groupby(["cl", "ca"]):
            hist.setdefault((x, y), []).append(g["h"].values)
    for k, v in hist.items():
        i = key.get(k)
        if i is None:
            continue
        v = np.concatenate(v)
        med[i] = np.median(v)
        p75[i] = np.percentile(v, 75)
    cells["H_med"] = med
    cells["H_p75"] = p75
    return cells


def species_shares(storm, cells):
    from pyproj import Transformer
    tr = Transformer.from_crs(3035, 4326, always_xy=True)
    sums = {}
    for path in sorted(glob.glob(str(RAW / "species" / f"{storm}_*.tif"))):
        sp = os.path.basename(path).split("_")[-1][:-4]
        with rasterio.open(path) as r:
            a = r.read(1).astype(np.float32)
            T = r.transform
        rows, cols = np.indices(a.shape)
        x = T.c + (cols + 0.5) * T.a
        y = T.f + (rows + 0.5) * T.e
        lon, lat = tr.transform(x.ravel(), y.ravel())
        df = pd.DataFrame({"cl": np.round(np.round(np.asarray(lon) / STEP) * STEP, 3),
                           "ca": np.round(np.round(np.asarray(lat) / STEP) * STEP, 3),
                           "p": a.ravel()})
        sums[sp] = df.groupby(["cl", "ca"])["p"].mean()
    if not sums:
        return cells
    P = pd.DataFrame(sums)
    idx = pd.MultiIndex.from_arrays([cells.lon, cells.lat])
    P = P.reindex(idx)
    for sp in P.columns:
        cells[f"p_{sp}"] = P[sp].values
    tot = P.sum(axis=1).values
    for sp in P.columns:
        cells[f"S_{sp}"] = np.where(tot > 0, P[sp].values / np.where(tot > 0, tot, 1), np.nan)
    return cells


def gusts(storm, cells):
    for tag in ("storm", "placebo"):
        p = RAW / "era5" / f"{storm}_{tag}.nc"
        if not p.exists():
            cells[f"G_{tag}"] = np.nan
            continue
        ds = xr.open_dataset(p)
        mx = ds["gust"].max("time")
        tmax = ds["gust"].idxmax("time")
        vals = mx.sel(longitude=xr.DataArray(cells.lon.values), latitude=xr.DataArray(cells.lat.values),
                      method="nearest").values
        cells[f"G_{tag}"] = vals
        if tag == "storm":
            cells["t_peak"] = tmax.sel(longitude=xr.DataArray(cells.lon.values),
                                       latitude=xr.DataArray(cells.lat.values), method="nearest").values
        ds.close()
    return cells


def build(storm):
    polys = storm_polys(storm)
    dom_h, dom_f = domains(storm, polys)
    cells = cell_grid(storm)
    cells["storm"] = storm
    cells["area_h"] = land_area(cells, dom_h)
    cells["area_f"] = land_area(cells, dom_f)
    cells = cells[cells.area_h > 0].reset_index(drop=True)
    cells = hansen_stats(storm, cells, dom_h, dom_f)
    cells = forwind_damage(cells, polys, dom_f)
    cells = heights(storm, cells, dom_h)
    cells = species_shares(storm, cells)
    cells = gusts(storm, cells)
    cells["D_F"] = np.where(cells.F_f > 0, np.minimum(cells.dmg_f / cells.F_f.where(cells.F_f > 0, 1), 1), np.nan)
    cells["D_H"] = np.where(cells.F_h > 0,
                            np.clip((cells.loss_h - cells.base_h) / cells.F_h.where(cells.F_h > 0, 1), 0, 1), np.nan)
    cells["D_H_raw"] = np.where(cells.F_h > 0, cells.loss_h / cells.F_h.where(cells.F_h > 0, 1), np.nan)
    cells["forest_share_h"] = cells.F_h / cells.area_h
    cells["forest_share_f"] = np.where(cells.area_f > 0, cells.F_f / cells.area_f.where(cells.area_f > 0, 1), 0)
    gpd.GeoSeries([dom_h, dom_f], crs=4326).to_file(DER / f"domain_{storm}.gpkg", engine="pyogrio")
    cells.to_parquet(DER / f"cells_{storm}.parquet")
    print(storm, len(cells), "cells;", int((cells.forest_share_h >= 0.1).sum()), "forested (H);",
          int((cells.forest_share_f >= 0.1).sum()), "forested (F)", flush=True)
    return cells


if __name__ == "__main__":
    which = sys.argv[1:] or list(STORMS)
    for s in which:
        build(s)
