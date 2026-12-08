"""Round 2 tests R1-R5 and K1-K5 (PREREGISTRATION_ROUND2.md).
Run: NBOOT=1000 python src/analysis_r2.py  ->  data/derived/results_r2.json
"""
import os
import sys
import json
import warnings
import numpy as np
import pandas as pd
import statsmodels.api as sm

sys.path.insert(0, os.path.dirname(__file__))
from config import DER, MAIN, SYSTEMATIC  # noqa: E402

warnings.filterwarnings("ignore")
NBOOT = int(os.environ.get("NBOOT", 1000))
RNG = np.random.default_rng(2)


def load(outcome="D_H", rad=5, gust="gust"):
    d = pd.read_csv(DER / "station_damage.csv", dtype={"station": str})
    dom = "h" if outcome == "D_H" else "f"
    F = f"F_{dom}_{rad}"
    land = f"land_h_{rad}"
    d = d[(d[f"in_{dom}_{rad}"] >= 0.5) & (d[F] >= 2) & (d[F] >= 0.10 * d[land].clip(lower=1e-9))
          & d[f"{outcome}_{rad}"].notna() & d[gust].notna()].copy()
    d["G"] = d[gust]
    d["y"] = d[f"{outcome}_{rad}"].clip(0, 1)
    d["w"] = d[F]
    d["S"] = d.get(f"S_spruce_{rad}")
    d["lnH"] = np.log(d[f"H_{rad}"].clip(lower=3)) if f"H_{rad}" in d else np.nan
    return d


def glm(y, X, w):
    return sm.GLM(y, X, family=sm.families.Binomial(), var_weights=w).fit(scale="X2")


def model_a(d):
    r = glm(d.y.values, sm.add_constant(d[["G"]].values), d.w.values)
    a, b = r.params
    return dict(a=a, b=b, U50=-a / b if b > 0 else np.nan, dev_expl=1 - r.deviance / r.null_deviance, res=r)


def model_b(d, extra=None):
    storms = sorted(d.storm.unique())
    X = pd.DataFrame({f"c_{s}": (d.storm == s).astype(float).values for s in storms})
    X["G"] = d.G.values
    if extra:
        X[extra] = (d[extra] - d[extra].mean()).values
    r = glm(d.y.values, X.values, d.w.values)
    p = pd.Series(r.params, index=X.columns)
    b = p["G"]
    u = {s: float(-p[f"c_{s}"] / b) if b > 0 else np.nan for s in storms}
    out = dict(b=float(b), scale=float(1 / b) if b > 0 else np.nan, U50=u, res=r, params=p)
    if extra:
        out["extra_coef"] = float(p[extra])
        out["extra_effect"] = float(-p[extra] / b) if b > 0 else np.nan
    return out


def strat_boot(d, fn, n=NBOOT):
    groups = {s: g for s, g in d.groupby("storm")}
    vals = []
    for _ in range(n):
        parts = [g.iloc[RNG.integers(0, len(g), len(g))] for g in groups.values()]
        try:
            vals.append(fn(pd.concat(parts, ignore_index=True)))
        except Exception:
            vals.append(np.nan)
    return np.array(vals, dtype=float)


def strat_boot2(d, fn, n=NBOOT):
    groups = {s: g for s, g in d.groupby("storm")}
    vals = []
    for _ in range(n):
        parts = [g.iloc[RNG.integers(0, len(g), len(g))] for g in groups.values()]
        try:
            vals.append(fn(pd.concat(parts, ignore_index=True)))
        except Exception:
            vals.append([np.nan, np.nan])
    return np.array(vals, dtype=float).reshape(-1, 2)


def ci(a):
    a = a[np.isfinite(a)]
    return [float(np.percentile(a, 2.5)), float(np.percentile(a, 97.5))] if len(a) >= 20 else [np.nan, np.nan]


def eligible(d):
    c = d.groupby("storm").agg(n=("y", "size"), ymax=("y", "max"))
    return c[(c.n >= 8) & (c.ymax >= 0.10)].index.tolist()


def main():
    R = {"nboot": NBOOT}
    # counts
    for oc in ("D_H", "D_F"):
        d = load(oc)
        R[f"counts_{oc}"] = d.groupby("storm").agg(n=("y", "size"), ymax=("y", "max"), gmax=("G", "max"),
                                                   gmin=("G", "min")).round(3).reset_index().to_dict("records")

    # R1 Klaus
    k = load("D_F")
    k = k[k.storm == "Klaus"]
    if len(k) >= 4 and k.y.max() > 0:
        f = model_a(k)
        bs = strat_boot(k, lambda d: model_a(d)["U50"])
        R["R1"] = dict(n=len(k), U50=f["U50"], ci=ci(bs), scale=1 / f["b"] if f["b"] > 0 else None,
                       pass_=bool(37 <= f["U50"] <= 47))

    # R2, R5
    for oc, pool in (("D_H", MAIN), ("D_F", SYSTEMATIC)):
        d = load(oc)
        d = d[d.storm.isin(pool)]
        el = eligible(d)
        d = d[d.storm.isin(el)]
        if len(el) < 2:
            R[f"R2_{oc}"] = dict(storms=el, note="fewer than 2 eligible storms")
            continue
        fb = model_b(d)
        u = fb["U50"]
        sd = float(np.std(list(u.values()), ddof=1))
        bs_sd = strat_boot(d, lambda x: np.std(list(model_b(x)["U50"].values()), ddof=1))
        bs_u = {s: [] for s in el}
        # per-storm U50 CIs
        boots = []
        groups = {s: g for s, g in d.groupby("storm")}
        for _ in range(NBOOT):
            parts = [g.iloc[RNG.integers(0, len(g), len(g))] for g in groups.values()]
            try:
                m = model_b(pd.concat(parts, ignore_index=True))
                boots.append([m["U50"][s] for s in el] + [m["scale"]])
            except Exception:
                pass
        boots = np.array(boots)
        u_ci = {s: ci(boots[:, i]) for i, s in enumerate(el)}
        fa = model_a(d)
        # quasi-F test of storm shifts
        dfn = len(el) - 1
        F = ((fa["res"].deviance - fb["res"].deviance) / dfn) / fb["res"].scale
        from scipy.stats import f as fdist
        p = float(1 - fdist.cdf(F, dfn, fb["res"].df_resid))
        R[f"R2_{oc}"] = dict(storms=el, n=len(d), U50=u, U50_ci=u_ci, sd=sd, sd_ci=ci(bs_sd),
                             all_in_36_48=bool(all(36 <= v <= 48 for v in u.values())),
                             shift_F=float(F), shift_p=p,
                             pass_=bool(all(36 <= v <= 48 for v in u.values()) and sd <= 4))
        R[f"R5_{oc}"] = dict(scale=fb["scale"], ci=ci(boots[:, -1]), pass_=bool(fb["scale"] <= 5))
        print(oc, R[f"R2_{oc}"]["U50"], sd, fb["scale"], flush=True)
    R["R2_supported"] = bool(all(R.get(f"R2_{o}", {}).get("pass_") is True for o in ("D_H", "D_F")))

    # R3 species, R4 height (exploratory)
    for oc, pool in (("D_H", MAIN), ("D_F", SYSTEMATIC)):
        d = load(oc)
        d = d[d.storm.isin(pool)]
        d = d[d.storm.isin(eligible(d))]
        for term, key in (("S", "R3"), ("lnH", "R4")):
            x = d[d[term].notna()]
            if x.storm.nunique() < 1 or len(x) < 15:
                continue
            est = model_b(x, extra=term)
            pairs_ = strat_boot2(x, lambda z: (lambda m: [m["extra_effect"], m["extra_coef"]])(model_b(z, extra=term)))
            lo, hi = ci(pairs_[:, 0])
            c_ci = ci(pairs_[:, 1])
            if key == "R3":
                verdict = "Virot" if (lo > -4 and hi < 4) else "forestry" if hi < -4 else "inconclusive"
                R[f"R3_{oc}"] = dict(dU50=est["extra_effect"], ci=[lo, hi], n=len(x), storms=sorted(x.storm.unique()),
                                     verdict=verdict, logit_coef=est["extra_coef"], logit_coef_ci=c_ci)
            else:
                # elasticity: dU50/dlnH divided by mean U50
                ubar = np.mean(list(est["U50"].values()))
                R[f"R4_{oc}"] = dict(elasticity=est["extra_effect"] / ubar, ci=[lo / ubar, hi / ubar], n=len(x),
                                     note="exploratory, K5 failed in round 1")
        print(oc, R.get(f"R3_{oc}"), R.get(f"R4_{oc}"), flush=True)

    # exploratory: within-storm rank correlation of station gust and damage
    from scipy.stats import spearmanr
    sp = []
    for oc in ("D_H", "D_F"):
        for st, x in load(oc).groupby("storm"):
            if len(x) >= 8:
                rho, pv = spearmanr(x.G, x.y)
                sp.append(dict(outcome=oc, storm=st, n=len(x), rho=round(float(rho), 3), p=round(float(pv), 4)))
    R["spearman_within_storm"] = sp

    # K1 placebo
    k1 = {}
    for oc, pool in (("D_H", MAIN), ("D_F", SYSTEMATIC)):
        d = load(oc)
        d = d[d.storm.isin(pool) & d.gust_placebo.notna()]
        d = d[d.storm.isin(eligible(d))]
        if len(d) < 10:
            continue
        real = model_a(d)["dev_expl"]
        p = d.copy()
        p["G"] = p.gust_placebo
        plac = model_a(p)["dev_expl"]
        k1[oc] = dict(real=real, placebo=plac, ratio=plac / real if real > 0 else np.nan, n=len(d))
    R["K1"] = k1
    R["K1_fail"] = bool(any(v["ratio"] >= 0.5 for v in k1.values()))

    # K2 neighbour coherence
    from sklearn.neighbors import BallTree
    g = pd.read_csv(DER / "station_gusts.csv", dtype={"station": str})
    pairs = []
    for s, x in g.groupby("storm"):
        if len(x) < 2:
            continue
        t = BallTree(np.radians(x[["lat", "lon"]].values), metric="haversine")
        ind, dist = t.query_radius(np.radians(x[["lat", "lon"]].values), r=25 / 6371, return_distance=True)
        for i, (js, ds) in enumerate(zip(ind, dist)):
            for j, dd in zip(js, ds):
                if j > i:
                    pairs.append((x.gust.iloc[i], x.gust.iloc[j], dd * 6371, s))
    P = pd.DataFrame(pairs, columns=["g1", "g2", "km", "storm"])
    r2 = float(np.corrcoef(P.g1, P.g2)[0, 1]) if len(P) > 5 else np.nan
    R["K2"] = dict(n_pairs=len(P), r=r2, median_abs_diff=float((P.g1 - P.g2).abs().median()), pass_=bool(r2 >= 0.5))

    # K4 radius
    k4 = {}
    for rad in (3, 5, 10):
        d = load("D_H", rad)
        d = d[d.storm.isin(eligible(d))]
        k4[rad] = model_a(d)["U50"]
    R["K4"] = dict(U50_by_radius=k4, spread=float(max(k4.values()) - min(k4.values())),
                   pass_=bool(max(k4.values()) - min(k4.values()) <= 3))

    # K5 networks agree
    a = pd.read_csv(DER / "station_gusts_all.csv", dtype={"station": str})
    diffs = []
    for s, x in a.groupby("storm"):
        gs, nat = x[x.network == "gsod"], x[x.network != "gsod"]
        if len(gs) == 0 or len(nat) == 0:
            continue
        t = BallTree(np.radians(nat[["lat", "lon"]].values), metric="haversine")
        dist, idx = t.query(np.radians(gs[["lat", "lon"]].values), k=1)
        for i, (dd, j) in enumerate(zip(dist[:, 0], idx[:, 0])):
            if dd * 6371 <= 2:
                n_ = nat.iloc[j]
                diffs.append(dict(storm=s, network=n_.network, gsod=gs.gust.iloc[i], national=n_.gust,
                                  rel=(gs.gust.iloc[i] - n_.gust) / n_.gust))
    D5 = pd.DataFrame(diffs)
    R["K5"] = dict(n=len(D5), median_abs_rel=float(D5.rel.abs().median()) if len(D5) else None,
                   median_rel_by_network=D5.groupby("network").rel.median().round(3).to_dict() if len(D5) else {},
                   pass_=bool(len(D5) and D5.rel.abs().median() <= 0.10))
    D5.to_csv(DER / "k5_pairs.csv", index=False)

    for k_ in list(R):
        if isinstance(R[k_], dict):
            R[k_].pop("res", None)
    json.dump(R, open(DER / "results_r2.json", "w"), indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o))
    print(json.dumps({k_: v for k_, v in R.items() if not k_.startswith("counts")}, indent=1, default=str))


if __name__ == "__main__":
    main()
