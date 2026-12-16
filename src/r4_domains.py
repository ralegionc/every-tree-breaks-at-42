"""Round 4 domains: land in the listed countries where the raw ERA5 instantaneous 10 m gust reached >= 25 m/s
from the day before to the day after the peak, south of 65 N. Uses wind only.
Run: python src/r4_domains.py -> data/raw/r4/era5_<storm>.nc, data/derived/r4_domain_<storm>.gpkg
"""
import os
import sys
import time
import numpy as np
import pandas as pd
import xarray as xr
import geopandas as gpd
from shapely.geometry import box

sys.path.insert(0, os.path.dirname(__file__))
from config import RAW, DER  # noqa: E402
from r4_config import R4, GUST_MIN, LAT_MAX, peak  # noqa: E402

OUT = RAW / "r4"
BOX = (-11.0, 42.0, 32.0, 72.0)


def gust_max(s, v, lons, ilon, ilat):
    out = OUT / f"era5_{s}.nc"
    if out.exists():
        return xr.open_dataarray(out)
    p = peak(s)
    times = pd.date_range(p - pd.Timedelta(days=1), p + pd.Timedelta(days=1, hours=23), freq="1h")
    t0 = time.time()
    m = None
    for t in times:
        a = v.sel(time=t).isel(latitude=ilat, longitude=ilon).values
        m = a if m is None else np.fmax(m, a)
    da = xr.DataArray(m, dims=("latitude", "longitude"),
                      coords=dict(latitude=v.latitude.values[ilat], longitude=lons[ilon]), name="gust").sortby("longitude")
    da.to_netcdf(out)
    print(f"era5 {s} {len(times)} h {time.time() - t0:.0f}s max {np.nanmax(m):.1f}", flush=True)
    return da


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    ds = xr.open_zarr("gs://gcp-public-data-arco-era5/ar/full_37-1h-0p25deg-chunk-1.zarr-v3",
                      chunks=None, storage_options=dict(token="anon"))
    v = ds["instantaneous_10m_wind_gust"]
    lons = ((np.asarray(v.longitude) + 180) % 360) - 180
    ilon = np.where((lons >= BOX[0]) & (lons <= BOX[2]))[0]
    ilat = np.where((v.latitude >= BOX[1]) & (v.latitude <= BOX[3]))[0]
    adm = gpd.read_file(RAW / "admin" / "ne_10m_admin_1_states_provinces.shp", engine="pyogrio")
    rows = []
    for s, (_, cc) in R4.items():
        da = gust_max(s, v, lons, ilon, ilat)
        la, lo = np.meshgrid(da.latitude.values, da.longitude.values, indexing="ij")
        hit = da.values >= GUST_MIN
        cells = [box(x - 0.125, y - 0.125, x + 0.125, y + 0.125) for x, y in zip(lo[hit], la[hit])]
        windy = gpd.GeoSeries(cells, crs=4326).union_all()
        land = adm[adm.iso_a2.isin(cc)].union_all().intersection(box(-180, -90, 180, LAT_MAX))
        dom = land.intersection(windy)
        g = gpd.GeoSeries([dom], crs=4326)
        g.to_file(DER / f"r4_domain_{s}.gpkg", engine="pyogrio")
        a = g.to_crs(3035).area.iloc[0] / 1e6
        rows.append(dict(storm=s, area_km2=round(a), land_km2=round(gpd.GeoSeries([land], crs=4326).to_crs(3035).area.iloc[0] / 1e6),
                         gust_max=float(np.nanmax(np.where(hit, da.values, np.nan))) if hit.any() else np.nan))
        print(rows[-1], flush=True)
    pd.DataFrame(rows).to_csv(DER / "r4_domains.csv", index=False)
    os._exit(0)


if __name__ == "__main__":
    main()
