"""Round 4 overlap rules (PREREGISTRATION_ROUND4.md, 'Exclusions' and 'Storms that overlap each other').
Unit: 5 km EPSG 3035 patch, taken as inside a domain when its centre is.
Damage year of every storm, old or new, follows the round 4 date rule (Jan-Jun -> Y, Jul-Dec -> Y+1).
Output: data/derived/r4_patches.parquet  (storm, px, py, keep, reason, dropped_years)
"""
import os
import sys
import numpy as np
import pandas as pd
import geopandas as gpd
from shapely import contains_xy

sys.path.insert(0, os.path.dirname(__file__))
from config import DER, STORMS  # noqa: E402
from r4_config import R4, D, baseline, placebo  # noqa: E402

P = 5000


def date_rule(ts):
    ts = pd.Timestamp(ts)
    return ts.year if ts.month <= 6 else ts.year + 1


OLD_D = {s: date_rule(c["start"]) for s, c in STORMS.items()}


def dom(path):
    return gpd.read_file(path, engine="pyogrio").to_crs(3035).geometry.iloc[0]


def main():
    old = {s: dom(DER / f"domain_{s}.gpkg") for s in STORMS}
    new = {s: dom(DER / f"r4_domain_{s}.gpkg") for s in R4}
    rows = []
    for s, g in new.items():
        x0, y0, x1, y1 = g.bounds
        px, py = np.meshgrid(np.arange(np.floor(x0 / P), np.ceil(x1 / P)), np.arange(np.floor(y0 / P), np.ceil(y1 / P)))
        px, py = px.ravel(), py.ravel()
        cx, cy = (px + 0.5) * P, (py + 0.5) * P
        inside = contains_xy(g, cx, cy)
        px, py, cx, cy = px[inside], py[inside], cx[inside], cy[inside]
        reason = np.array([""] * len(px), dtype=object)
        calm = set(baseline(s)) | {placebo(s)[0]} | set(placebo(s)[1])
        drop_years = [set() for _ in px]
        others = [(o, og, OLD_D[o]) for o, og in old.items()] + [(o, og, D(o)) for o, og in new.items() if o != s]
        for o, og, do in others:
            m = contains_xy(og, cx, cy)
            if not m.any():
                continue
            if abs(do - D(s)) <= 2:
                reason[m & (reason == "")] = f"overlap {o}"
            if do in calm:
                for i in np.nonzero(m)[0]:
                    drop_years[i].add(do)
        for i in range(len(px)):
            if reason[i] == "" and not (set(baseline(s)) - drop_years[i]):
                reason[i] = "no calm year"
        rows.append(pd.DataFrame(dict(storm=s, px=px.astype(np.int32), py=py.astype(np.int32), keep=reason == "",
                                      reason=reason, dropped_years=[",".join(map(str, sorted(d))) for d in drop_years])))
        r = rows[-1]
        print(f"{s:9s} patches {len(r):6d} kept {r.keep.sum():6d}  " +
              ", ".join(f"{k} {v}" for k, v in r[~r.keep].reason.value_counts().head(4).items()), flush=True)
    pd.concat(rows).to_parquet(DER / "r4_patches.parquet", index=False)


if __name__ == "__main__":
    main()
