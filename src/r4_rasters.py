"""Round 4 rasters, cropped to the kept patches.
  python src/r4_rasters.py hansen          -> data/raw/r4/tc30_<tile>.tif   (Hansen treecover2000 >= 30, 0/1)
  python src/r4_rasters.py glclu EPOCH     -> data/raw/r4/glclu<epoch>_<tile>.tif (deleted after the epoch's storms are built)
  python src/r4_rasters.py species [storms]-> data/raw/r4/sp_<storm>_<sp>.tif (Bonannella period from r4_config)
"""
import os
import sys
import time
import numpy as np
import pandas as pd
import geopandas as gpd
import rasterio
from rasterio.windows import from_bounds, Window
from shapely.geometry import box
from concurrent.futures import ThreadPoolExecutor

sys.path.insert(0, os.path.dirname(__file__))
from config import RAW, DER, HANSEN, GLCLU, SPECIES, tile_name  # noqa: E402
from download import get  # noqa: E402
from species30 import ENV  # noqa: E402
from r4_config import R4, epoch, period  # noqa: E402

OUT = RAW / "r4"
TMP = RAW / "tmp"
PAD = 0.05


def kept_bounds(storms):
    """lon/lat bounds of the kept patches of these storms, per 10 deg tile."""
    p = pd.read_parquet(DER / "r4_patches.parquet")
    p = p[p.keep & p.storm.isin(storms)]
    geo = gpd.GeoSeries([box(x * 5000, y * 5000, x * 5000 + 5000, y * 5000 + 5000) for x, y in zip(p.px, p.py)],
                        crs=3035).to_crs(4326)
    b = geo.bounds
    out = {}
    for (x0, y0, x1, y1) in b.itertuples(index=False):
        for lo in (x0, x1):
            for la in (y0, y1):
                t = tile_name(lo, la)
                o = out.get(t)
                out[t] = (x0, y0, x1, y1) if o is None else (min(o[0], x0), min(o[1], y0), max(o[2], x1), max(o[3], y1))
    return out


def crop_to(full, bounds, out, fn=None):
    with rasterio.open(full) as r:
        b = r.bounds
        x0, y0, x1, y1 = bounds
        w = from_bounds(max(x0 - PAD, b.left), max(y0 - PAD, b.bottom), min(x1 + PAD, b.right), min(y1 + PAD, b.top),
                        r.transform).round_offsets().round_lengths()
        prof = r.profile.copy()
        prof.update(width=w.width, height=w.height, transform=r.window_transform(w), tiled=True, blockxsize=512,
                    blockysize=512, compress="deflate", predictor=1)
        with rasterio.open(str(out) + ".part", "w", **prof) as o:
            for r0 in range(0, w.height, 4096):
                ww = Window(w.col_off, w.row_off + r0, w.width, min(4096, w.height - r0))
                a = r.read(1, window=ww)
                if fn is not None:
                    a = fn(a)
                o.write(a, 1, window=Window(0, r0, w.width, ww.height))
    os.replace(str(out) + ".part", out)


def hansen():
    tb = kept_bounds(list(R4))
    def one(t):
        out = OUT / f"tc30_{t}.tif"
        if out.exists():
            return
        full = TMP / f"hansen_tc_{t}.tif"
        t0 = time.time()
        get(HANSEN.format(layer="treecover2000", tile=t), full)
        crop_to(full, tb[t], out, fn=lambda a: (a >= 30).astype(np.uint8))
        os.remove(full)
        print(f"hansen {t} {time.time() - t0:.0f}s {out.stat().st_size / 1e6:.0f} MB", flush=True)
    with ThreadPoolExecutor(3) as ex:
        list(ex.map(one, sorted(tb)))


def glclu(ep):
    storms = [s for s in R4 if epoch(s) == ep]
    tb = kept_bounds(storms)
    def one(t):
        out = OUT / f"glclu{ep}_{t}.tif"
        if out.exists():
            return
        full = TMP / f"glclu_{ep}_{t}.tif"
        t0 = time.time()
        get(GLCLU.format(epoch=ep, tile=t), full)
        crop_to(full, tb[t], out)
        os.remove(full)
        print(f"glclu {ep} {t} {time.time() - t0:.0f}s {out.stat().st_size / 1e6:.0f} MB", flush=True)
    with ThreadPoolExecutor(3) as ex:
        list(ex.map(one, sorted(tb)))


def species(storms):
    p = pd.read_parquet(DER / "r4_patches.parquet")
    with rasterio.Env(**ENV):
        for s in storms:
            g = p[p.keep & (p.storm == s)]
            x0, y0 = g.px.min() * 5000 - 2000, g.py.min() * 5000 - 2000
            x1, y1 = g.px.max() * 5000 + 7000, g.py.max() * 5000 + 7000
            for sp, (rec, stem) in SPECIES.items():
                out = OUT / f"sp_{s}_{sp}.tif"
                if out.exists():
                    continue
                fn = f"veg_{stem}_anv.eml_p_30m_0..0cm_{period(s)}_eumap_epsg3035_v0.3.tif"
                t = time.time()
                for k in range(6):
                    try:
                        with rasterio.open(f"/vsicurl/https://zenodo.org/records/{rec}/files/{fn}") as r:
                            w = from_bounds(x0, y0, x1, y1, r.transform).round_offsets().round_lengths()
                            a = r.read(1, window=w, boundless=True, fill_value=0)
                            prof = r.profile.copy()
                            prof.update(width=a.shape[1], height=a.shape[0], transform=r.window_transform(w),
                                        compress="deflate", tiled=True, blockxsize=512, blockysize=512, BIGTIFF="IF_SAFER")
                        break
                    except Exception as e:  # noqa: BLE001
                        print("  retry", s, sp, e, flush=True)
                        time.sleep(60 * (k + 1))
                else:
                    raise RuntimeError(f"{s} {sp} failed")
                with rasterio.open(str(out) + ".part", "w", **prof) as o:
                    o.write(a, 1)
                os.replace(str(out) + ".part", out)
                print(f"species {s} {sp} {period(s)} {a.shape} {time.time() - t:.0f}s", flush=True)
                time.sleep(15)


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    TMP.mkdir(parents=True, exist_ok=True)
    k = sys.argv[1]
    if k == "hansen":
        hansen()
    elif k == "glclu":
        glclu(int(sys.argv[2]))
    elif k == "species":
        species(sys.argv[2:] or list(R4))
    os._exit(0)
