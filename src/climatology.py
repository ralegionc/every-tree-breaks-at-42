"""Exploratory (not pre-registered): local wind climate per ERA5 cell.
Mean winter-maximum instantaneous gust over winters 2000/01-2009/10 (Oct-Mar), sampled every 6 h,
with the storm windows of this study removed. Run: python src/climatology.py -> data/raw/era5/clim.nc
"""
import os
import sys
import time
import numpy as np
import pandas as pd
import xarray as xr
from concurrent.futures import ThreadPoolExecutor

sys.path.insert(0, os.path.dirname(__file__))
from config import RAW, STORMS  # noqa: E402

BOX = (-12.0, 40.0, 30.0, 62.0)


def main():
    out = RAW / "era5" / "clim.nc"
    if out.exists():
        return
    ds = xr.open_zarr("gs://gcp-public-data-arco-era5/ar/full_37-1h-0p25deg-chunk-1.zarr-v3",
                      chunks=None, storage_options=dict(token="anon"))
    v = ds["instantaneous_10m_wind_gust"]
    lons = ((np.asarray(v.longitude) + 180) % 360) - 180
    ilon = np.where((lons >= BOX[0]) & (lons <= BOX[2]))[0]
    ilat = np.where((v.latitude >= BOX[1]) & (v.latitude <= BOX[3]))[0]
    excl = [(pd.Timestamp(c["start"]) - pd.Timedelta(days=2), pd.Timestamp(c["end"]) + pd.Timedelta(days=2))
            for c in STORMS.values()]
    winters = {}
    for y in range(2000, 2010):
        t = pd.date_range(f"{y}-10-01", f"{y + 1}-03-31 18:00", freq="6h")
        t = [x for x in t if not any(a <= x <= b for a, b in excl)]
        winters[y] = t
    t0 = time.time()

    def one(t):
        for i in range(4):
            try:
                return v.sel(time=t).isel(latitude=ilat, longitude=ilon).values.astype(np.float32)
            except Exception:
                time.sleep(2 * (i + 1))
        return None

    maxes = []
    for y, ts in winters.items():
        with ThreadPoolExecutor(16) as ex:
            arrs = [a for a in ex.map(one, ts) if a is not None]
        m = np.nanmax(np.stack(arrs), axis=0)
        maxes.append(m)
        print(f"winter {y}/{y + 1}: {len(arrs)} of {len(ts)} steps, {time.time() - t0:.0f}s", flush=True)
    M = np.stack(maxes)
    da = xr.Dataset(dict(winter_max_mean=(("latitude", "longitude"), M.mean(0)),
                         winter_max_sd=(("latitude", "longitude"), M.std(0))),
                    coords=dict(latitude=v.latitude.values[ilat], longitude=lons[ilon])).sortby("longitude")
    da.to_netcdf(out)
    print("clim done", flush=True)


if __name__ == "__main__":
    main()
    os._exit(0)
