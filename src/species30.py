"""Round 3: Bonannella et al. 2022 species probabilities at full 30 m, for the period that ends before each storm,
cropped to each round 1 domain (EPSG 3035). Run: python src/species30.py -> data/raw/species30/<storm>_<sp>.tif
"""
import os
import sys
import time
import geopandas as gpd
import rasterio
from rasterio.windows import from_bounds

sys.path.insert(0, os.path.dirname(__file__))
from config import RAW, DER, SPECIES, MAIN  # noqa: E402

OUT = RAW / "species30"
# period that ends before the storm (pre-registration round 3); round 1 used some storm-year periods
PERIOD_BEFORE = {"Gudrun": "2000..2002", "Tatra": "2000..2002", "Kyrill": "2002..2006", "Klaus": "2002..2006",
                 "Xynthia": "2002..2006", "Darwin": "2006..2010", "Xavier": "2010..2014",
                 "Friederike": "2010..2014", "Vaia": "2010..2014"}
ENV = dict(GDAL_HTTP_MAX_RETRY="10", GDAL_HTTP_RETRY_DELAY="30", GDAL_HTTP_MERGE_CONSECUTIVE_RANGES="YES",
           GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR", CPL_VSIL_CURL_ALLOWED_EXTENSIONS=".tif",
           GDAL_HTTP_MULTIRANGE="YES", VSI_CACHE="FALSE")


def main(storms=None):
    OUT.mkdir(parents=True, exist_ok=True)
    with rasterio.Env(**ENV):
        for s in storms or MAIN:
            dom = gpd.read_file(DER / f"domain_{s}.gpkg").geometry.iloc[0]
            x0, y0, x1, y1 = gpd.GeoSeries([dom], crs=4326).to_crs(3035).total_bounds
            for sp, (rec, stem) in SPECIES.items():
                out = OUT / f"{s}_{sp}.tif"
                if out.exists():
                    continue
                fn = f"veg_{stem}_anv.eml_p_30m_0..0cm_{PERIOD_BEFORE[s]}_eumap_epsg3035_v0.3.tif"
                t = time.time()
                for k in range(5):
                    try:
                        with rasterio.open(f"/vsicurl/https://zenodo.org/records/{rec}/files/{fn}") as r:
                            w = from_bounds(x0 - 1000, y0 - 1000, x1 + 1000, y1 + 1000, r.transform)
                            w = w.round_offsets().round_lengths()
                            a = r.read(1, window=w)
                            prof = r.profile.copy()
                            prof.update(width=a.shape[1], height=a.shape[0], transform=r.window_transform(w),
                                        compress="deflate", tiled=True, blockxsize=512, blockysize=512)
                        break
                    except Exception as e:  # noqa: BLE001
                        print("  retry", s, sp, e, flush=True)
                        time.sleep(60 * (k + 1))
                else:
                    raise RuntimeError(f"{s} {sp} failed")
                with rasterio.open(str(out) + ".part", "w", **prof) as o:
                    o.write(a, 1)
                os.replace(str(out) + ".part", out)
                print(f"{s} {sp} {a.shape} {time.time() - t:.0f}s", flush=True)
                time.sleep(15)
    os._exit(0)


if __name__ == "__main__":
    main(sys.argv[1:] or None)
