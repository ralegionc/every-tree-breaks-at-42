"""Fragility fits and the pre-registered tests H1-H4, K1, K4.
Run: python src/analysis.py  ->  data/derived/results.json, data/derived/u50.csv
"""
import os
import sys
import json
import warnings
import numpy as np
import pandas as pd
import statsmodels.api as sm

sys.path.insert(0, os.path.dirname(__file__))
from config import DER, STORMS, MAIN, SYSTEMATIC  # noqa: E402

warnings.filterwarnings("ignore")
NBOOT = int(os.environ.get("NBOOT", 1000))
RNG = np.random.default_rng(42)


def load(storm, outcome="D_F", calibrated=True, gust="G_storm"):
    df = pd.read_parquet(DER / f"cells_{storm}.parquet")
    share = "forest_share_f" if outcome == "D_F" else "forest_share_h"
    F = "F_f" if outcome == "D_F" else "F_h"
    df = df[(df[share] >= 0.10) & df[outcome].notna() & np.isfinite(df[gust])].copy()
    k = 1.0
    if calibrated:
        cal = pd.read_csv(DER / "calib.csv").set_index("storm")
        if storm in cal.index and np.isfinite(cal.loc[storm, "k"]):
            k = float(cal.loc[storm, "k"])
    df["G"] = df[gust] * k
    df["y"] = df[outcome].clip(0, 1)
    df["w"] = df[F]
    df["block"] = (np.floor(df.lon).astype(int).astype(str) + "_" + np.floor(df.lat).astype(int).astype(str))
    df.attrs["k"] = k
    return df


def glm(y, X, w):
    m = sm.GLM(y, X, family=sm.families.Binomial(), var_weights=w)
    return m.fit(scale="X2")


def fit_u50(df):
    X = sm.add_constant(df[["G"]].values)
    r = glm(df.y.values, X, df.w.values)
    a, b = r.params
    dev_expl = 1 - r.deviance / r.null_deviance
    return dict(a=a, b=b, U50=-a / b if b > 0 else np.nan, dev_expl=dev_expl)


def boot(df, fn, n=NBOOT):
    blocks = df.block.unique()
    groups = {b: df[df.block == b] for b in blocks}
    out = []
    for _ in range(n):
        pick = RNG.choice(blocks, size=len(blocks), replace=True)
        d = pd.concat([groups[b] for b in pick], ignore_index=True)
        try:
            out.append(fn(d))
        except Exception:
            out.append(np.nan)
    return np.array(out, dtype=float)


def ci(a):
    a = a[np.isfinite(a)]
    if len(a) < 20:
        return [np.nan, np.nan]
    return [float(np.percentile(a, 2.5)), float(np.percentile(a, 97.5))]


def storm_summary(storm, outcome, calibrated=True, gust="G_storm"):
    df = load(storm, outcome, calibrated, gust)
    if len(df) < 5 or df.y.max() <= 0:
        return dict(storm=storm, outcome=outcome, n=len(df), eligible=False)
    f = fit_u50(df)
    gmax, gmin = df.G.max(), df.G.min()
    eligible = (len(df) >= 40) and (gmax - gmin >= 10) and (df.y.max() >= 0.10)
    bs = boot(df, lambda d: fit_u50(d)["U50"]) if NBOOT else np.array([])
    u = f["U50"]
    return dict(storm=storm, outcome=outcome, calibrated=calibrated, gust=gust, k=df.attrs["k"],
                n=len(df), forest_km2=float(df.w.sum()), G_min=float(gmin), G_max=float(gmax),
                y_max=float(df.y.max()), y_mean=float(np.average(df.y, weights=df.w)),
                U50=float(u), U50_ci=ci(bs), extrapolated=bool(np.isfinite(u) and u > gmax + 10),
                slope=float(f["b"]), dev_expl=float(f["dev_expl"]), eligible=bool(eligible))


def pooled(storms, outcome, term):
    """storm intercepts + storm gust slopes + common coefficient on `term` (S_spruce or lnH)."""
    frames = []
    for s in storms:
        d = load(s, outcome)
        if term == "lnH":
            d = d[d.H_med > 0]
            d["lnH"] = np.log(d.H_med)
        d = d[d[term].notna()] if term in d else d.iloc[0:0]
        if len(d) >= 10 and d.y.max() > 0:
            frames.append(d)
    if not frames:
        return None
    D = pd.concat(frames, ignore_index=True)
    used = sorted(D.storm.unique())

    def fn(d, return_all=False):
        cols = {}
        for s in used:
            m = (d.storm == s).astype(float)
            cols[f"c_{s}"] = m
            cols[f"g_{s}"] = m * d.G
        X = pd.DataFrame(cols)
        X[term] = d[term].values - D[term].mean()
        r = glm(d.y.values, X.values, d.w.values)
        p = pd.Series(r.params, index=X.columns)
        c = p[term]
        bs_ = np.array([p[f"g_{s}"] for s in used])
        a_ = np.array([p[f"c_{s}"] for s in used])
        if term == "lnH":
            u50 = -a_ / bs_
            e = np.mean((-c / bs_) / u50)
            return (e, u50, c) if return_all else e
        du = np.mean(-c / bs_)
        return (du, bs_, c) if return_all else du

    est = fn(D, return_all=True)

    def strat_boot():
        out = []
        groups = {(s, b): g for (s, b), g in D.groupby(["storm", "block"])}
        keys_by_storm = {s: [k for k in groups if k[0] == s] for s in used}
        for _ in range(NBOOT):
            parts = []
            for s in used:
                ks = keys_by_storm[s]
                pick = RNG.choice(len(ks), size=len(ks), replace=True)
                parts += [groups[ks[i]] for i in pick]
            try:
                out.append(fn(pd.concat(parts, ignore_index=True)))
            except Exception:
                out.append(np.nan)
        return np.array(out, dtype=float)

    bs = strat_boot() if NBOOT else np.array([])
    return dict(term=term, storms=used, n=len(D), estimate=float(est[0]), ci=ci(bs), coef=float(est[2]))


def placebo_ratio(storm, outcome):
    real = load(storm, outcome, gust="G_storm")
    plac = load(storm, outcome, gust="G_placebo")
    if len(real) < 5 or real.y.max() <= 0:
        return np.nan
    fr = fit_u50(real)["dev_expl"]
    fp = sm.GLM(plac.y.values, sm.add_constant(plac[["G"]].values), family=sm.families.Binomial(),
                var_weights=plac.w.values).fit(scale="X2")
    dp = 1 - fp.deviance / fp.null_deviance
    return float(dp / fr) if fr > 0 else np.nan


def main():
    res = {"nboot": NBOOT}
    rows = []
    for s in STORMS:
        if not (DER / f"cells_{s}.parquet").exists():
            continue
        for oc in ("D_F", "D_H"):
            for cal in (True, False):
                rows.append(storm_summary(s, oc, cal))
                print(rows[-1], flush=True)
    U = pd.DataFrame(rows)
    U.to_csv(DER / "u50.csv", index=False)

    # H1
    k = U[(U.storm == "Klaus") & (U.outcome == "D_F") & (U.calibrated == True)]
    if len(k):
        u = float(k.U50.iloc[0])
        res["H1"] = dict(U50=u, ci=k.U50_ci.iloc[0], pass_=bool(37 <= u <= 47))

    # H2 for each outcome
    for oc, pool in (("D_F", SYSTEMATIC), ("D_H", MAIN)):
        e = U[(U.outcome == oc) & (U.calibrated == True) & (U.storm.isin(pool)) & (U.eligible == True)
              & (~U.extrapolated.fillna(False).astype(bool))]
        if len(e) >= 2:
            sd = float(e.U50.std(ddof=1))
            inrange = bool(e.U50.between(36, 48).all())
            res[f"H2_{oc}"] = dict(storms=e.storm.tolist(), U50=e.U50.round(2).tolist(), sd=sd,
                                   all_in_36_48=inrange, pass_=bool(inrange and sd <= 4))
        else:
            res[f"H2_{oc}"] = dict(storms=e.storm.tolist(), note="fewer than 2 eligible storms")
    h2 = [res.get(f"H2_{o}", {}).get("pass_") for o in ("D_F", "D_H")]
    res["H2_supported"] = bool(all(x is True for x in h2))

    # H3, H4 on D_F (systematic, mixed storms) and D_H (all main)
    mixed = ["Kyrill", "Xavier", "Friederike", "Vaia", "Tatra", "Gudrun"]
    for oc, pool in (("D_F", [s for s in mixed if s in SYSTEMATIC]), ("D_H", mixed)):
        h3 = pooled([s for s in pool if (DER / f"cells_{s}.parquet").exists()], oc, "S_spruce")
        if h3:
            lo, hi = h3["ci"]
            h3["verdict"] = ("Virot" if (lo > -4 and hi < 4) else "forestry" if hi < -4 else "inconclusive")
            res[f"H3_{oc}"] = h3
        allp = [s for s in (SYSTEMATIC if oc == "D_F" else MAIN) if (DER / f"cells_{s}.parquet").exists()]
        h4 = pooled(allp, oc, "lnH")
        if h4:
            lo, hi = h4["ci"]
            h4["verdict"] = ("Virot" if lo > -0.05 else "forestry" if hi < 0 else "inconclusive")
            res[f"H4_{oc}"] = h4
        print(oc, res.get(f"H3_{oc}"), res.get(f"H4_{oc}"), flush=True)

    # K1 placebo
    k1 = {}
    for s in MAIN:
        if (DER / f"cells_{s}.parquet").exists():
            for oc in ("D_F", "D_H"):
                try:
                    k1[f"{s}_{oc}"] = placebo_ratio(s, oc)
                except Exception as ex:
                    k1[f"{s}_{oc}"] = None
    res["K1_placebo_dev_ratio"] = k1
    elig = U[(U.eligible == True) & (U.calibrated == True)]
    ratios = [k1.get(f"{r.storm}_{r.outcome}") for r in elig.itertuples()]
    ratios = [x for x in ratios if x is not None and np.isfinite(x)]
    res["K1_fail"] = bool(len(ratios) > 0 and np.mean(np.array(ratios) >= 0.5) >= 0.5)

    # K4 D_F vs D_H agreement
    k4 = {}
    for s in SYSTEMATIC:
        p = DER / f"cells_{s}.parquet"
        if p.exists():
            d = pd.read_parquet(p)
            d = d[(d.forest_share_f >= 0.1) & d.D_F.notna() & d.D_H.notna()]
            k4[s] = float(np.corrcoef(d.D_F, d.D_H)[0, 1]) if len(d) > 5 else None
    res["K4_r"] = k4

    with open(DER / "results.json", "w") as f:
        json.dump(res, f, indent=2, default=lambda o: o if not isinstance(o, np.generic) else o.item())
    print(json.dumps(res, indent=2, default=str))


if __name__ == "__main__":
    main()
