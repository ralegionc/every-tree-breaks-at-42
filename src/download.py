"""Fetch every input. Run: python src/download.py [hansen|glclu|era5|gsod|admin|species|all]

Rasters are cropped to the storm boxes as soon as they land, so the full 10x10 deg tiles never
stay on disk. ERA5 is read hour by hour from the public ARCO-ERA5 Zarr and only the Europe box is kept.
"""
import os
import sys
import time
import io
import zipfile
import numpy as np
import pandas as pd
import requests
import rasterio
from rasterio.windows import from_bounds

sys.path.insert(0, os.path.dirname(__file__))
from config import RAW, STORMS, HANSEN, GLCLU, SPECIES, tiles_for_box  # noqa: E402

os.environ.setdefault("GDAL_DISABLE_READDIR_ON_OPEN", "EMPTY_DIR")
PAD = 0.3  # degrees around each box


def get(url, dest, tries=5):
    dest = str(dest)
    if os.path.exists(dest) and os.path.getsize(dest) > 0:
        return dest
    tmp = dest + ".part"
    for i in range(tries):
        try:
            done = os.path.getsize(tmp) if os.path.exists(tmp) else 0
            h = {"Range": f"bytes={done}-"} if done else {}
            with requests.get(url, stream=True, timeout=120, headers=h) as r:
                if r.status_code == 416:
                    break
                r.raise_for_status()
                mode = "ab" if done and r.status_code == 206 else "wb"
                with open(tmp, mode) as f:
                    for chunk in r.iter_content(1 << 20):
                        f.write(chunk)
            break
        except Exception as e:  # resume on the next try
            print("  retry", i, url, e, flush=True)
            time.sleep(5 * (i + 1))
    os.replace(tmp, dest)
    return dest


def crop_tile(src_path, storm, out_path):
    lon0, lat0, lon1, lat1 = STORMS[storm]["box"]
    with rasterio.open(src_path) as r:
        b = r.bounds
        w = from_bounds(max(lon0 - PAD, b.left), max(lat0 - PAD, b.bottom),
                        min(lon1 + PAD, b.right), min(lat1 + PAD, b.top), r.transform)
        w = w.round_offsets().round_lengths()
        if w.width <= 0 or w.height <= 0:
            return False
        a = r.read(1, window=w)
        prof = r.profile.copy()
        prof.update(width=a.shape[1], height=a.shape[0], transform=r.window_transform(w),
                    tiled=True, blockxsize=512, blockysize=512, compress="deflate")
    with rasterio.open(out_path, "w", **prof) as o:
        o.write(a, 1)
    return True


def tile_jobs(kind):
    """(url, local_full, storm, crop_out) for each storm x tile."""
    jobs = []
    for s, cfg in STORMS.items():
        for t in tiles_for_box(cfg["box"]):
            if kind == "glclu":
                url = GLCLU.format(epoch=cfg["epoch"], tile=t)
                full = RAW / "tmp" / f"glclu_{cfg['epoch']}_{t}.tif"
                out = RAW / "glclu" / f"{s}_{t}.tif"
                jobs.append((url, full, s, out))
            else:
                for layer in ("treecover2000", "lossyear"):
                    url = HANSEN.format(layer=layer, tile=t)
                    full = RAW / "tmp" / f"hansen_{layer}_{t}.tif"
                    out = RAW / "hansen" / f"{s}_{layer}_{t}.tif"
                    jobs.append((url, full, s, out))
    return jobs


def rasters(kind):
    (RAW / "tmp").mkdir(exist_ok=True)
    (RAW / kind).mkdir(exist_ok=True)
    jobs = tile_jobs(kind)
    by_full = {}
    for url, full, s, out in jobs:
        by_full.setdefault((url, full), []).append((s, out))
    def one(item):
        (url, full), outs = item
        todo = [(s, o) for s, o in outs if not o.exists()]
        if not todo:
            return
        t0 = time.time()
        get(url, full)
        for s, o in todo:
            ok = crop_tile(full, s, o)
            print(f"{kind} {full.name} -> {o.name} {'ok' if ok else 'empty'}", flush=True)
        os.remove(full)
        print(f"  {full.name} {time.time() - t0:.0f}s", flush=True)

    from concurrent.futures import ThreadPoolExecutor
    with ThreadPoolExecutor(int(os.environ.get("NDL", 4))) as ex:
        list(ex.map(one, by_full.items()))


def era5(placebo=False):
    """Storm-max instantaneous 10 m gust over each window (+-12 h), Europe box only.
    placebo=True takes the same calendar window one year earlier (K1)."""
    import xarray as xr
    out_dir = RAW / "era5"
    out_dir.mkdir(exist_ok=True)
    ds = xr.open_zarr("gs://gcp-public-data-arco-era5/ar/full_37-1h-0p25deg-chunk-1.zarr-v3",
                      chunks=None, storage_options=dict(token="anon"))
    v = ds["instantaneous_10m_wind_gust"]
    for s, cfg in STORMS.items():
        tag = "placebo" if placebo else "storm"
        out = out_dir / f"{s}_{tag}.nc"
        if out.exists():
            continue
        t0 = pd.Timestamp(cfg["start"]) - pd.Timedelta(hours=12)
        t1 = pd.Timestamp(cfg["end"]) + pd.Timedelta(hours=12)
        if placebo:
            t0 -= pd.DateOffset(years=1)
            t1 -= pd.DateOffset(years=1)
        lon0, lat0, lon1, lat1 = cfg["box"]
        lon0, lat0, lon1, lat1 = lon0 - 2, lat0 - 2, lon1 + 2, lat1 + 2
        lons = ((np.asarray(v.longitude) + 180) % 360) - 180
        ilon = np.where((lons >= lon0) & (lons <= lon1))[0]
        ilat = np.where((v.latitude >= lat0) & (v.latitude <= lat1))[0]
        times = pd.date_range(t0, t1, freq="1h")
        stack = []
        tt = time.time()
        for t in times:
            a = v.sel(time=t).isel(latitude=ilat, longitude=ilon).values
            stack.append(a)
        stack = np.stack(stack)
        da = xr.DataArray(stack, dims=("time", "latitude", "longitude"),
                          coords=dict(time=times, latitude=v.latitude.values[ilat], longitude=lons[ilon]),
                          name="gust")
        da = da.sortby("longitude")
        da.to_dataset().to_netcdf(out)
        print(f"era5 {s} {tag} {len(times)} h {time.time() - tt:.0f}s max {np.nanmax(stack):.1f}", flush=True)


def gsod():
    """Daily GSOD for stations inside each box +2 deg, for the storm days and the placebo year."""
    out_dir = RAW / "gsod"
    out_dir.mkdir(exist_ok=True)
    hist = get("https://www.ncei.noaa.gov/pub/data/noaa/isd-history.csv", out_dir / "isd-history.csv")
    h = pd.read_csv(hist, dtype=str)
    h["LAT"] = pd.to_numeric(h["LAT"], errors="coerce")
    h["LON"] = pd.to_numeric(h["LON"], errors="coerce")
    h["id"] = h["USAF"] + h["WBAN"]
    h["BEGIN"] = pd.to_datetime(h["BEGIN"], format="%Y%m%d", errors="coerce")
    h["END"] = pd.to_datetime(h["END"], format="%Y%m%d", errors="coerce")
    for s, cfg in STORMS.items():
        lon0, lat0, lon1, lat1 = cfg["box"]
        t0 = pd.Timestamp(cfg["start"])
        m = h.LON.between(lon0 - 2, lon1 + 2) & h.LAT.between(lat0 - 2, lat1 + 2) & \
            (h.BEGIN <= t0) & (h.END >= t0)
        ids = h.loc[m, "id"].tolist()

        def fetch(sid, year=t0.year):
            dest = out_dir / f"{year}_{sid}.csv"
            if dest.exists():
                return 1
            url = f"https://www.ncei.noaa.gov/data/global-summary-of-the-day/access/{year}/{sid}.csv"
            for i in range(3):
                try:
                    r = requests.get(url, timeout=60)
                    if r.status_code == 200:
                        dest.write_bytes(r.content)
                        return 1
                    return 0
                except Exception:
                    time.sleep(3)
            return 0

        from concurrent.futures import ThreadPoolExecutor
        with ThreadPoolExecutor(12) as ex:
            n = sum(ex.map(fetch, ids))
        print(f"gsod {s}: {n}/{len(ids)} station files", flush=True)


def admin():
    out = RAW / "admin"
    out.mkdir(exist_ok=True)
    z = get("https://naciscdn.org/naturalearth/10m/cultural/ne_10m_admin_1_states_provinces.zip",
            out / "ne_10m_admin_1.zip")
    with zipfile.ZipFile(z) as f:
        f.extractall(out)
    print("admin ok", flush=True)


def species():
    """Cell-scale species probabilities: read the 960 m overview of each COG for each storm box."""
    from rasterio.warp import transform_bounds
    out_dir = RAW / "species"
    out_dir.mkdir(exist_ok=True)
    for s, cfg in STORMS.items():
        for sp, (rec, stem) in SPECIES.items():
            out = out_dir / f"{s}_{sp}.tif"
            if out.exists():
                continue
            fn = f"veg_{stem}_anv.eml_p_30m_0..0cm_{cfg['period']}_eumap_epsg3035_v0.3.tif"
            url = f"/vsicurl/https://zenodo.org/records/{rec}/files/{fn}"
            lon0, lat0, lon1, lat1 = cfg["box"]
            time.sleep(15)  # Zenodo answers 429 to fast range-request bursts
            try:
                with rasterio.open(url, OVERVIEW_LEVEL=4) as r:  # level 4 -> 32x -> 960 m
                    bb = transform_bounds("EPSG:4326", r.crs, lon0 - PAD, lat0 - PAD, lon1 + PAD, lat1 + PAD)
                    w = from_bounds(*bb, r.transform).round_offsets().round_lengths()
                    a = r.read(1, window=w, boundless=True, fill_value=0)
                    prof = r.profile.copy()
                    prof.update(width=a.shape[1], height=a.shape[0], transform=r.window_transform(w),
                                tiled=False, compress="deflate")
                    for k in ("blockxsize", "blockysize"):
                        prof.pop(k, None)
                with rasterio.open(out, "w", **prof) as o:
                    o.write(a, 1)
                print(f"species {s} {sp} {a.shape} res {prof['transform'].a:.0f} m", flush=True)
            except Exception as e:
                print(f"species {s} {sp} FAILED {e}", flush=True)


if __name__ == "__main__":
    what = sys.argv[1] if len(sys.argv) > 1 else "all"
    if what in ("admin", "all"):
        admin()
    if what in ("gsod", "all"):
        gsod()
    if what in ("species", "all"):
        species()
    if what in ("hansen", "all"):
        rasters("hansen")
    if what in ("glclu", "all"):
        rasters("glclu")
    if what in ("era5", "all"):
        era5(False)
        era5(True)
    print("DONE", what, flush=True)
    os._exit(0)  # gcsfs threads keep the interpreter alive otherwise
