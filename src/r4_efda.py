"""Round 4 EFDA: agent stack + forest mask per country, cropped to the kept round 4 patches of the storms that
touch the country, bands from min(Y-8) to max(D+1) over those storms.
Run: python src/r4_efda.py [countries] -> data/raw/r4/efda/<country>_{agent,mask}.tif
"""
import os
import sys
import json
import numpy as np
import pandas as pd
import geopandas as gpd
import rasterio
from rasterio.windows import from_bounds
from shapely import contains_xy

sys.path.insert(0, os.path.dirname(__file__))
from config import RAW, DER  # noqa: E402
from efda import fetch_member, MEMBERS  # noqa: E402
import efda  # noqa: E402
from r4_config import Y, D  # noqa: E402

OUT = RAW / "r4" / "efda"
ISO = {"SE": "sweden", "AT": "austria", "SI": "slovenia", "DE": "germany", "CZ": "czechia", "PL": "poland",
       "NO": "norway", "FI": "finland", "FR": "france", "CH": "switzerland", "GB": "unitedkingdom",
       "NL": "netherlands", "BE": "belgium", "LU": "luxembourg"}
M = 2000  # margin (m) around kept patches


def plan():
    p = pd.read_parquet(DER / "r4_patches.parquet")
    p = p[p.keep].copy()
    adm = gpd.read_file(RAW / "admin" / "ne_10m_admin_1_states_provinces.shp", engine="pyogrio")
    adm = adm[adm.iso_a2.isin(ISO)].dissolve("iso_a2").to_crs(3035)
    cx, cy = (p.px.values + 0.5) * 5000, (p.py.values + 0.5) * 5000
    p["iso"] = ""
    for iso, g in adm.geometry.items():
        p.loc[contains_xy(g.buffer(5000), cx, cy) & (p.iso == ""), "iso"] = iso
    out = {}
    for iso, g in p[p.iso != ""].groupby("iso"):
        st = sorted(g.storm.unique())
        out[ISO[iso]] = dict(storms=st, y0=min(Y(s) - 8 for s in st), y1=max(D(s) + 1 for s in st),
                             bounds=[float(g.px.min() * 5000 - M), float(g.py.min() * 5000 - M),
                                     float(g.px.max() * 5000 + 5000 + M), float(g.py.max() * 5000 + 5000 + M)])
    json.dump(out, open(DER / "r4_efda_plan.json", "w"), indent=1)
    return out


def crop(src, c, kind, cfg):
    out = OUT / f"{c}_{kind}.tif"
    with rasterio.open(src) as r:
        b = r.bounds
        x0, y0, x1, y1 = cfg["bounds"]
        x0, y0, x1, y1 = max(x0, b.left), max(y0, b.bottom), min(x1, b.right), min(y1, b.top)
        w = from_bounds(x0, y0, x1, y1, r.transform).round_offsets().round_lengths()
        bands = list(range(cfg["y0"] - 1985 + 1, cfg["y1"] - 1985 + 2)) if kind == "agent" else [1]
        prof = r.profile.copy()
        prof.update(width=w.width, height=w.height, count=len(bands), transform=r.window_transform(w),
                    compress="deflate", tiled=True, blockxsize=512, blockysize=512, interleave="band", BIGTIFF="IF_SAFER")
        with rasterio.open(str(out) + ".part", "w", **prof) as o:
            for k, bnd in enumerate(bands, 1):
                o.write(r.read(bnd, window=w), k)
            if kind == "agent":
                o.descriptions = tuple(str(y) for y in range(cfg["y0"], cfg["y1"] + 1))
    os.replace(str(out) + ".part", out)
    print(f"  {out.name}: {len(bands)} x {w.height} x {w.width}", flush=True)


def main(countries=None):
    OUT.mkdir(parents=True, exist_ok=True)
    efda.TMP.mkdir(parents=True, exist_ok=True)
    pl = plan()
    for c, cfg in pl.items():
        if countries and c not in countries:
            continue
        print(c, cfg["storms"], cfg["y0"], cfg["y1"], flush=True)
        for kind, m in MEMBERS.items():
            if (OUT / f"{c}_{kind}.tif").exists():
                continue
            dest = efda.TMP / m.format(c=c)
            fetch_member(c, m.format(c=c), dest)
            crop(dest, c, kind, cfg)
            dest.unlink()
    os._exit(0)


if __name__ == "__main__":
    main(sys.argv[1:] or None)
