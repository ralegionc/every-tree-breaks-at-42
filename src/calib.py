"""Station calibration of ERA5 storm-max gusts (K2) from NOAA GSOD daily peak gusts.
Run: python src/calib.py  ->  data/derived/calib_stations.csv, data/derived/calib.csv
"""
import os
import sys
import glob
import numpy as np
import pandas as pd
import geopandas as gpd
import xarray as xr

sys.path.insert(0, os.path.dirname(__file__))
from config import RAW, DER, STORMS  # noqa: E402

KN = 0.514444


def station_peaks(storm):
    cfg = STORMS[storm]
    d0 = (pd.Timestamp(cfg["start"]) - pd.Timedelta(hours=12)).normalize()
    d1 = (pd.Timestamp(cfg["end"]) + pd.Timedelta(hours=12)).normalize()
    rows = []
    for f in glob.glob(str(RAW / "gsod" / f"{d0.year}_*.csv")):
        try:
            df = pd.read_csv(f, usecols=["STATION", "DATE", "LATITUDE", "LONGITUDE", "NAME", "GUST", "MXSPD"])
        except Exception:
            continue
        df["DATE"] = pd.to_datetime(df["DATE"])
        df = df[(df.DATE >= d0) & (df.DATE <= d1)]
        if df.empty:
            continue
        g = df["GUST"].where(df["GUST"] < 999)
        if g.notna().sum() == 0:
            continue
        rows.append(dict(station=str(df.STATION.iloc[0]), name=df.NAME.iloc[0],
                         lat=df.LATITUDE.iloc[0], lon=df.LONGITUDE.iloc[0],
                         gust_obs=g.max() * KN, n_days=int(g.notna().sum())))
    return pd.DataFrame(rows)


def main():
    allrows, summ = [], []
    for storm in STORMS:
        p = RAW / "era5" / f"{storm}_storm.nc"
        dom = DER / f"domain_{storm}.gpkg"
        if not p.exists() or not dom.exists():
            print("skip", storm)
            continue
        st = station_peaks(storm)
        if st.empty:
            print(storm, "no stations")
            continue
        d = gpd.read_file(dom).to_crs(3035).geometry.iloc[0]
        pts = gpd.GeoSeries(gpd.points_from_xy(st.lon, st.lat), crs=4326).to_crs(3035)
        st["dist_km"] = pts.distance(d).values / 1000
        st = st[st.dist_km <= 150].copy()
        ds = xr.open_dataset(p)
        mx = ds["gust"].max("time")
        st["gust_era5"] = mx.sel(longitude=xr.DataArray(st.lon.values), latitude=xr.DataArray(st.lat.values),
                                 method="nearest").values
        ds.close()
        st = st[np.isfinite(st.gust_era5) & (st.gust_obs > 0)]
        st["storm"] = storm
        allrows.append(st)
        ratio = st.gust_obs / st.gust_era5
        r = np.corrcoef(st.gust_obs, st.gust_era5)[0, 1] if len(st) >= 3 else np.nan
        summ.append(dict(storm=storm, n_stations=len(st), k=float(np.median(ratio)) if len(st) else np.nan,
                         k_iqr_lo=float(ratio.quantile(0.25)) if len(st) else np.nan,
                         k_iqr_hi=float(ratio.quantile(0.75)) if len(st) else np.nan,
                         r=r, K2_pass=bool(r >= 0.5) if np.isfinite(r) else False,
                         obs_max=st.gust_obs.max(), era5_max=st.gust_era5.max()))
        print(summ[-1], flush=True)
    pd.concat(allrows).to_csv(DER / "calib_stations.csv", index=False)
    pd.DataFrame(summ).to_csv(DER / "calib.csv", index=False)


if __name__ == "__main__":
    main()
