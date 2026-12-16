"""Round 4 Part B: Klaus (2009) in Gironde, Landes and Lot-et-Garonne with BD Foret v1 stand classes.
Q4  pure maritime pine vs pure broadleaf, within 5 km patch, damage year 2009 against 2006-2008.
Q5  height (GLCLU 2005) per doubling within pure maritime pine only (diagnostic, two-sided).
K1  placebo 2008 against 2006-2007. K5 pure pine share of Landes forest. K6 patch size.
Run: python src/r4_partb.py build | analyse  ->  data/derived/r4b_*.parquet, results_r4b.json
"""
import os
import sys
import glob
import json
import unicodedata
import numpy as np
import pandas as pd
import geopandas as gpd
import rasterio
from rasterio import features
from rasterio.windows import Window

sys.path.insert(0, os.path.dirname(__file__))
from config import RAW, DER  # noqa: E402
from cells import decode_height  # noqa: E402
from patches import warp_into, HBIN_EDGES  # noqa: E402
from analysis_r3 import fe_logit, verdict, LN2, HMID  # noqa: E402

NBOOT = int(os.environ.get("NBOOT", 1000))
RNG = np.random.default_rng(5)
BDF = RAW / "bdforet"
YEARS = list(range(2006, 2011))   # baseline 2006-2008, D 2009, D+1 2010
D, BASE, PLAC = 2009, [2006, 2007, 2008], (2008, [2006, 2007])
YA = 1999                          # first band of the round 3 Klaus crop


def norm(s):
    return unicodedata.normalize("NFKD", s).encode("ascii", "ignore").decode().lower()


def bd_class(lab):
    l = norm(lab)
    if "pin maritime" in l and not any(k in l for k in ("melange", "mixte", "ouverte")):
        return 1
    if any(k in l for k in ("feuillus", "chene", "taillis", "peupleraie")) and \
            not any(k in l for k in ("pin", "conifer", "mixte", "ouverte")):
        return 3
    return -1


def stands():
    parts = []
    for f in sorted(glob.glob(str(BDF / "BDFORET_1-0*" / "**" / "*.shp"), recursive=True)):
        a = gpd.read_file(f, engine="pyogrio", encoding="latin1")
        a["cls"] = a.LIBELLE.map(bd_class)
        a["dep"] = a.DEP.astype(str)
        parts.append(a[["dep", "ANREF", "LIBELLE", "cls", "geometry"]])
    return pd.concat(parts, ignore_index=True)


def k5_landes(st):
    l = st[st.dep.str.endswith("40")].copy()
    l["km2"] = l.area / 1e6
    lab = l.LIBELLE.map(norm)
    forest = ~lab.str.contains("lande") & ~lab.str.contains("inculte")
    share = l.km2[(l.cls == 1) & forest].sum() / l.km2[forest].sum()
    return dict(pure_pine_share=float(share), pass_=bool(share >= 0.6),
                anref=sorted(st.ANREF.astype(str).unique().tolist()))


def build():
    st = stands()
    json.dump(k5_landes(st), open(DER / "k5_r4b.json", "w"), indent=1)
    st = st[st.cls > 0].to_crs(3035)
    dom = gpd.read_file(DER / "domain_Klaus.gpkg").geometry.iloc[0]
    dom = gpd.GeoSeries([dom], crs=4326).to_crs(3035).iloc[0]
    tc_paths = sorted(glob.glob(str(RAW / "hansen" / "Klaus_treecover2000_*.tif")))
    gl_paths = sorted(glob.glob(str(RAW / "glclu" / "Klaus_*.tif")))
    S, H = [], []
    ag_path = RAW / "efda" / "Klaus_france_agent.tif"
    with rasterio.open(ag_path) as ag, rasterio.open(RAW / "efda" / "Klaus_france_mask.tif") as mk:
        assert ag.descriptions[0] == str(YA), ag.descriptions[:2]
        x0, y0, x1, y1 = st.total_bounds
        w0 = rasterio.windows.from_bounds(x0, y0, x1, y1, ag.transform).round_offsets().round_lengths()
        for r0 in range(int(w0.row_off), int(w0.row_off + w0.height), 1000):
            win = Window(w0.col_off, r0, w0.width, min(1000, w0.row_off + w0.height - r0))
            T = ag.window_transform(win)
            fm = mk.read(1, window=win) == 1
            shape = fm.shape
            cls = features.rasterize(((g, c) for g, c in zip(st.geometry, st.cls)), out_shape=shape, transform=T,
                                     fill=0, dtype="int16")
            dm = features.rasterize([(dom, 1)], out_shape=shape, transform=T, dtype="uint8").astype(bool)
            base = fm & dm & (cls > 0)
            if not base.any():
                continue
            base &= warp_into(tc_paths, shape, T) >= 30
            if not base.any():
                continue
            A = ag.read(window=win)
            hb = np.digitize(np.nan_to_num(decode_height(warp_into(gl_paths, shape, T)), nan=-1), HBIN_EDGES) - 1
            rr, cc = np.nonzero(base)
            ap = A[:, rr, cc]
            dist = (ap >= 1) & (ap <= 4)
            valid = ap != 255
            cx = np.floor((T.c + (cc + 0.5) * T.a) / 1000).astype(np.int32)
            cy = np.floor((T.f + (rr + 0.5) * T.e) / 1000).astype(np.int32)
            c_, h_ = cls[rr, cc], hb[rr, cc]
            for yr in YEARS:
                i = yr - YA
                prior = dist[i - 5:i].any(0)
                risk = valid[i] & ~prior & (ap[i] != 2)
                e1 = risk & np.isin(ap[i], (1, 3, 4))
                e2 = risk & np.isin(ap[i], (1, 4))
                for key, k, out in (("cls", risk, S), ("hb", risk & (c_ == 1) & (h_ >= 0), H)):
                    if not k.any():
                        continue
                    v = c_ if key == "cls" else h_
                    df = pd.DataFrame(dict(cx=cx[k], cy=cy[k], cls=v[k].astype(np.int8), e1=e1[k], e2=e2[k]))
                    g = df.groupby(["cx", "cy", "cls"]).agg(n=("e1", "size"), e1=("e1", "sum"), e2=("e2", "sum")).reset_index()
                    g["year"] = yr
                    out.append(g)
            print(f"  rows {r0}: {base.sum():,} px", flush=True)
    for name, parts in (("stand", S), ("pineheight", H)):
        d = pd.concat(parts).groupby(["cx", "cy", "cls", "year"], as_index=False)[["n", "e1", "e2"]].sum()
        d.to_parquet(DER / f"r4b_{name}_Klaus.parquet", index=False)
        print(name, len(d), "rows; at risk in 2009:", int(d[d.year == D].n.sum()), flush=True)


# ---------------------------------------------------------------- analysis
def table(name, P=5, outcome="e1", mode="real"):
    d = pd.read_parquet(DER / f"r4b_{name}_Klaus.parquet")
    Dy, base = (D, BASE) if mode == "real" else PLAC
    d = d[d.year.isin(base + [Dy])].copy()
    cs = d[d.year == Dy].groupby("cls").n.sum()
    d = d[d.cls.isin(cs[cs >= 2000].index)]
    d["post"] = (d.year == Dy).astype(np.int8)
    d["px"], d["py"] = np.floor_divide(d.cx, P), np.floor_divide(d.cy, P)
    t = d.groupby(["px", "py", "post", "cls"], as_index=False)[["n", outcome]].sum().rename(columns={outcome: "e"})
    t["patch"] = pd.factorize(t.px.astype(np.int64) * 100000 + t.py.astype(np.int64))[0]
    return t


def est(t, name, w=None):
    post = t.post.values.astype(float)
    if name == "stand":
        ind = (t.cls.values == 1).astype(float)
        X = np.column_stack([ind, ind * post])
        k = 1.0
    else:
        lnh = np.log(HMID[t.cls.values])
        lnh = lnh - lnh.mean()
        X = np.column_stack([lnh, lnh * post])
        k = LN2
    g = (t.patch.values * 2 + t.post.values).astype(np.int64)
    wt = None if w is None else w[t.patch.values]
    th = fe_logit(X, t.n.values.astype(float), t.e.values.astype(float), g, wt)
    return th[1] * k


def eligible(t, name):
    d = t[t.post == 1]
    if name == "stand":
        a, b = d[d.cls == 1].groupby("patch").n.sum(), d[d.cls == 3].groupby("patch").n.sum()
    else:
        cs = d.groupby("cls").n.sum().sort_index()
        cut = cs.index[np.searchsorted(cs.cumsum().values, cs.sum() / 2)]
        a, b = d[d.cls < cut].groupby("patch").n.sum(), d[d.cls >= cut].groupby("patch").n.sum()
    both = pd.concat([a, b], axis=1).fillna(0)
    return int(((both.iloc[:, 0] >= 200) & (both.iloc[:, 1] >= 200)).sum())


def full(name, outcome="e1", nboot=NBOOT):
    t = table(name, outcome=outcome)
    e = est(t, name)
    P = t.patch.max() + 1
    bs = np.full(nboot, np.nan)
    for b in range(nboot):
        try:
            bs[b] = est(t, name, RNG.multinomial(P, np.ones(P) / P).astype(float))
        except Exception:  # noqa: BLE001
            pass
    lo, hi = np.nanpercentile(bs, [2.5, 97.5])
    return dict(OR=float(np.exp(e)), ci=[float(np.exp(lo)), float(np.exp(hi))], eligible_patches=eligible(t, name),
                n_patches=int(P), px_D=int(t[t.post == 1].n.sum()), verdict=verdict(np.exp(lo), np.exp(hi)))


def analyse():
    R = {"K5": json.load(open(DER / "k5_r4b.json"))}
    d = pd.read_parquet(DER / "r4b_stand_Klaus.parquet")
    g = d.groupby(["year", "cls"])[["n", "e1"]].sum()
    R["rates"] = {f"{y}_{'pine' if c == 1 else 'broadleaf'}": float(r.e1 / r.n) for (y, c), r in g.iterrows()}
    q4 = full("stand")
    q4["eligible"] = q4["eligible_patches"] >= 30
    pl = est(table("stand", mode="placebo"), "stand")
    q4["K1_placebo_OR"] = float(np.exp(pl))
    q4["K1_void"] = bool(np.sign(pl) == np.sign(np.log(q4["OR"])) and abs(pl) >= 0.5 * abs(np.log(q4["OR"])))
    q4["K6_OR_by_patch_km"] = {P: float(np.exp(est(table("stand", P=P), "stand"))) for P in (2, 5, 10)}
    v = list(q4["K6_OR_by_patch_km"].values())
    q4["K6_pass"] = bool(max(v) / min(v) <= 1.15)
    q4["secondary"] = full("stand", outcome="e2", nboot=min(NBOOT, 200))
    if not R["K5"]["pass_"]:
        q4["final"] = "void (K5)"
    elif not q4["eligible"]:
        q4["final"] = "not testable (eligibility)"
    elif q4["K1_void"]:
        q4["final"] = "void (K1)"
    else:
        q4["final"] = q4["verdict"]
    R["Q4"] = q4
    q5 = full("pineheight")
    lo, hi = q5["ci"]
    q5["reading"] = ("taller pine lost more: round 3's fall came from mixing stand types" if lo > 1 else
                     "taller pine lost less in Klaus" if hi < 1 else "unresolved")
    pl5 = est(table("pineheight", mode="placebo"), "pineheight")
    q5["placebo_OR"] = float(np.exp(pl5))
    # bin profile within pine, for the figure
    t = table("pineheight")
    prof = {}
    ref = 4                                   # 14-16 m
    post = t.post.values.astype(float)
    bins = sorted(t.cls.unique())
    if ref in bins:
        cols = [(t.cls.values == b).astype(float) for b in bins if b != ref]
        X = np.column_stack(cols + [c * post for c in cols])
        g = (t.patch.values * 2 + t.post.values).astype(np.int64)
        th = fe_logit(X, t.n.values.astype(float), t.e.values.astype(float), g)
        k = len(cols)
        prof = {int(HMID[b]): float(np.exp(th[k + i])) for i, b in enumerate([b for b in bins if b != ref])}
        prof[int(HMID[ref])] = 1.0
    q5["OR_by_height_vs_15m"] = dict(sorted(prof.items()))
    R["Q5"] = q5
    json.dump(R, open(DER / "results_r4b.json", "w"), indent=1, default=float)
    print(json.dumps(R, indent=1, default=float))


if __name__ == "__main__":
    {"build": build, "analyse": analyse}[sys.argv[1]]()
