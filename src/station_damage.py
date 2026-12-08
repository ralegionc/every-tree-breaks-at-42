"""Round 2: forest, damage, height and species inside 3, 5 and 10 km circles around each station.
Run: python src/station_damage.py  ->  data/derived/station_damage.csv
"""
import os
import sys
import glob
import numpy as np
import pandas as pd
import geopandas as gpd
import rasterio
from rasterio import features
from rasterio.windows import from_bounds
from shapely.geometry import Point
from pyproj import Transformer

sys.path.insert(0, os.path.dirname(__file__))
from config import RAW, DER, STORMS  # noqa: E402
from cells import storm_polys, decode_height  # noqa: E402

RADII = (3, 5, 10)
EA = 3035
TO_EA = Transformer.from_crs(4326, EA, always_xy=True)


def local_dist_km(lon, lat, lon0, lat0):
    dx = (lon - lon0) * 111.32 * np.cos(np.radians(lat0))
    dy = (lat - lat0) * 110.57
    return np.hypot(dx, dy)


def raster_window(paths, lon0, lat0, rmax_km):
    """Read the crop tile that holds the station, window of +- rmax around it."""
    dlat = rmax_km / 110.57 + 0.01
    dlon = rmax_km / (111.32 * np.cos(np.radians(lat0))) + 0.01
    for p in paths:
        with rasterio.open(p) as r:
            b = r.bounds
            if b.left <= lon0 - dlon and b.right >= lon0 + dlon and b.bottom <= lat0 - dlat and b.top >= lat0 + dlat:
                w = from_bounds(lon0 - dlon, lat0 - dlat, lon0 + dlon, lat0 + dlat, r.transform)
                w = w.round_offsets().round_lengths()
                return r.read(1, window=w), r.window_transform(w)
    return None, None


def main():
    G = pd.read_csv(DER / "station_gusts.csv", dtype={"station": str})
    out = []
    for storm, gs in G.groupby("storm"):
        if not (DER / f"domain_{storm}.gpkg").exists():
            continue
        cfg = STORMS[storm]
        dom = gpd.read_file(DER / f"domain_{storm}.gpkg")
        dom_h, dom_f = dom.geometry.iloc[0], dom.geometry.iloc[1]
        polys = storm_polys(storm).to_crs(EA)
        polys["geometry"] = polys.geometry.make_valid()
        sidx = polys.sindex
        dom_f_ea = gpd.GeoSeries([dom_f], crs=4326).to_crs(EA).iloc[0]
        dom_h_ea = gpd.GeoSeries([dom_h], crs=4326).to_crs(EA).iloc[0]
        tc_paths = sorted(glob.glob(str(RAW / "hansen" / f"{storm}_treecover2000_*.tif")))
        gl_paths = sorted(glob.glob(str(RAW / "glclu" / f"{storm}_*.tif")))
        sp_paths = {os.path.basename(p).split("_")[-1][:-4]: p for p in glob.glob(str(RAW / "species" / f"{storm}_*.tif"))}
        SP = {}
        for sp, p in sp_paths.items():
            with rasterio.open(p) as src:
                a = src.read(1).astype(float)
                St = src.transform
            X = St.c + (np.arange(a.shape[1]) + 0.5) * St.a
            Y = St.f + (np.arange(a.shape[0]) + 0.5) * St.e
            SP[sp] = (a, *np.meshgrid(X, Y))
        y0, y1 = cfg["loss"]
        ys = y0 - 2000
        n_years = y1 - y0 + 1
        for r in gs.itertuples():
            tc, T = raster_window(tc_paths, r.lon, r.lat, max(RADII))
            if tc is None:
                continue
            ly, _ = raster_window([p.replace("treecover2000", "lossyear") for p in tc_paths], r.lon, r.lat, max(RADII))
            H, W = tc.shape
            lons = T.c + (np.arange(W) + 0.5) * T.a
            lats = T.f + (np.arange(H) + 0.5) * T.e
            LO, LA = np.meshgrid(lons, lats)
            dist = local_dist_km(LO, LA, r.lon, r.lat)
            mh = features.rasterize([(dom_h, 1)], out_shape=tc.shape, transform=T, dtype="uint8").astype(bool)
            mf = features.rasterize([(dom_f, 1)], out_shape=tc.shape, transform=T, dtype="uint8").astype(bool) \
                if not dom_f.is_empty else np.zeros_like(mh)
            forest = (tc >= 30) & ((ly == 0) | (ly >= ys - 3))
            intact = forest & ((ly == 0) | (ly >= ys))
            lost = intact & (ly >= ys) & (ly <= y1 - 2000)
            base = forest & (ly >= ys - 3) & (ly <= ys - 1)
            pa = (abs(T.a) * 111.32) * (abs(T.e) * 110.57) * np.cos(np.radians(r.lat))
            gl, GT = raster_window(gl_paths, r.lon, r.lat, max(RADII))
            if gl is not None:
                gh = decode_height(gl)
                glon = GT.c + (np.arange(gl.shape[1]) + 0.5) * GT.a
                glat = GT.f + (np.arange(gl.shape[0]) + 0.5) * GT.e
                gd = local_dist_km(*np.meshgrid(glon, glat), r.lon, r.lat)
            x, y = TO_EA.transform(r.lon, r.lat)
            pt = Point(x, y)
            row = r._asdict()
            row.pop("Index", None)
            for rad in RADII:
                c = dist <= rad
                circ = pt.buffer(rad * 1000)
                row[f"in_h_{rad}"] = circ.intersection(dom_h_ea).area / circ.area
                row[f"in_f_{rad}"] = circ.intersection(dom_f_ea).area / circ.area if not dom_f.is_empty else 0.0
                row[f"land_h_{rad}"] = (c & mh).sum() * pa
                row[f"F_h_{rad}"] = (c & mh & intact).sum() * pa
                row[f"F_f_{rad}"] = (c & mf & intact).sum() * pa
                row[f"loss_h_{rad}"] = (c & mh & lost).sum() * pa
                row[f"base_h_{rad}"] = (c & mh & base).sum() * pa / 3 * n_years
                # FORWIND damaged area inside circle and hull domain
                cf = circ.intersection(dom_f_ea)
                dmg = 0.0
                if not cf.is_empty:
                    cand = polys.iloc[sidx.query(cf, predicate="intersects")]
                    if len(cand):
                        dmg = float((cand.geometry.intersection(cf).area / 1e6 * cand["dd"]).sum())
                row[f"dmg_f_{rad}"] = dmg
                if gl is not None:
                    hv = gh[(gd <= rad) & np.isfinite(gh)]
                    row[f"H_{rad}"] = float(np.median(hv)) if len(hv) else np.nan
                ps = {}
                for sp, (a, XX, YY) in SP.items():
                    m = np.hypot(XX - x, YY - y) <= rad * 1000
                    ps[sp] = a[m].mean() if m.any() else np.nan
                tot = sum(v for v in ps.values() if np.isfinite(v))
                row[f"S_spruce_{rad}"] = ps.get("spruce", np.nan) / tot if tot > 0 else np.nan
            out.append(row)
        print(storm, len(gs), "stations", flush=True)
    df = pd.DataFrame(out)
    for rad in RADII:
        df[f"D_F_{rad}"] = np.where(df[f"F_f_{rad}"] > 0, np.minimum(df[f"dmg_f_{rad}"] / df[f"F_f_{rad}"].where(df[f"F_f_{rad}"] > 0, 1), 1), np.nan)
        df[f"D_H_{rad}"] = np.where(df[f"F_h_{rad}"] > 0, np.clip((df[f"loss_h_{rad}"] - df[f"base_h_{rad}"]) / df[f"F_h_{rad}"].where(df[f"F_h_{rad}"] > 0, 1), 0, 1), np.nan)
    df.to_csv(DER / "station_damage.csv", index=False)
    print(len(df), "rows")


if __name__ == "__main__":
    main()
