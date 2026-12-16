"""Round 3: within-patch height and species contrasts (PREREGISTRATION_ROUND3.md).
Fixed-effects logit (patch x period effects absorbed) on aggregated counts, difference-in-differences of the
storm year against the calm years before. CIs from a cluster bootstrap over patches (multinomial weights).
Run: NBOOT=1000 python src/analysis_r3.py  ->  data/derived/results_r3.json
"""
import os
import sys
import json
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(__file__))
from config import DER, MAIN  # noqa: E402
from efda import storm_year  # noqa: E402

NBOOT = int(os.environ.get("NBOOT", 1000))
# R3_MODE=posthoc: Addendum R3-1. Only years strictly after the year the stand-class map describes are used
# (GLCLU epoch for height, last year of the Bonannella period for species); the placebo becomes the last calm year
# (Y-1) against the clean calm years before it.
MODE = os.environ.get("R3_MODE", "registered")
RNG = np.random.default_rng(3)
LN2 = np.log(2)
HMID = 7.0 + 2.0 * np.arange(13)        # height bin midpoints (m)


# ---------------------------------------------------------------- data
def load(kind, storm):
    p = DER / f"r3_{kind}_{storm}.parquet"
    return pd.read_parquet(p) if p.exists() else None


def damage_year(storm):
    """Y or Y+1, whichever has the higher domain-wide primary disturbance rate (decided on totals only)."""
    d = load("height", storm)
    y = storm_year(storm)
    r = d[d.year.isin([y, y + 1])].groupby("year")[["n", "e1"]].sum()
    r = r.e1 / r.n
    return int(r.idxmax()), {int(k): float(v) for k, v in r.items()}


def map_year(kind, storm):
    from config import STORMS
    from species30 import PERIOD_BEFORE
    return STORMS[storm]["epoch"] if kind == "height" else int(PERIOD_BEFORE[storm][-4:])


def periods(storm, placebo=False, kind="height"):
    y = storm_year(storm)
    if MODE == "posthoc":
        m = map_year(kind, storm)
        if placebo:
            D, base = y - 1, list(range(y - 3, y - 1))
        else:
            D, base = damage_year(storm)[0], list(range(y - 3, y))
        base = [b for b in base if b > m]
        if D <= m or not base:
            raise ValueError("no clean years after the map year")
        return D, base
    if placebo:
        return y - 2, list(range(y - 5, y - 2))
    D, _ = damage_year(storm)
    return D, list(range(y - 3, y))


def table(kind, storm, P=5, outcome="e1", placebo=False):
    d = load(kind, storm)
    D, base = periods(storm, placebo, kind)
    d = d[d.year.isin(base + [D])].copy()
    d["post"] = (d.year == D).astype(np.int8)
    d["px"] = np.floor_divide(d.cx, P)
    d["py"] = np.floor_divide(d.cy, P)
    t = d.groupby(["px", "py", "post", "cls"], as_index=False)[["n", outcome]].sum().rename(columns={outcome: "e"})
    t["patch"] = pd.factorize(t.px.astype(np.int64) * 100000 + t.py.astype(np.int64))[0]
    return t


def design(t, kind):
    post = t.post.values.astype(float)
    if kind == "height":
        lnh = np.log(HMID[t.cls.values])
        lnh = lnh - lnh.mean()
        X = np.column_stack([lnh, lnh * post])
        names = ["lnH", "lnH_post"]
    else:
        cols, names = [], []
        for c, nm in ((0, "spruce"), (1, "pine"), (2, "fir")):
            if (t.cls == c).any():
                ind = (t.cls.values == c).astype(float)
                cols += [ind, ind * post]
                names += [nm, f"{nm}_post"]
        X = np.column_stack(cols)
    return X, names


# ---------------------------------------------------------------- fixed-effects logit
def fe_logit(X, n, e, g, w=None, iters=50, tol=1e-9, cl=None, init=None):
    """Binomial logit with one intercept per group g, absorbed. Returns theta, or (theta, cov) when cluster ids
    cl are given (cluster-robust sandwich on the profiled score)."""
    w = np.ones(len(n)) if w is None else w
    cl = np.zeros(len(n), dtype=np.int64) if cl is None else cl
    want_cov = cl.any()
    keep = w > 0
    X, n, e, g, w, cl = X[keep], n[keep], e[keep], g[keep], w[keep], cl[keep]
    G = g.max() + 1
    # drop groups without variation in outcome (no information on theta)
    se_ = np.bincount(g, w * e, G)
    sn_ = np.bincount(g, w * n, G)
    ok = (se_ > 0) & (se_ < sn_)
    k = ok[g]
    X, n, e, g, w, cl = X[k], n[k], e[k], g[k], w[k], cl[k]
    gg, g = np.unique(g, return_inverse=True)
    G = len(gg)
    se_ = np.bincount(g, w * e, G)
    sn_ = np.bincount(g, w * n, G)
    alpha = np.log(se_ / (sn_ - se_))
    theta = np.zeros(X.shape[1]) if init is None else np.array(init, float)
    for _ in range(iters):
        xb = X @ theta
        for _ in range(8):     # inner Newton on alpha given theta
            p = 1 / (1 + np.exp(-(alpha[g] + xb)))
            f = np.bincount(g, w * (n * p - e), G)
            fp = np.bincount(g, w * n * p * (1 - p), G)
            alpha -= f / np.maximum(fp, 1e-12)
        p = 1 / (1 + np.exp(-(alpha[g] + xb)))
        v = w * n * p * (1 - p)
        sv = np.bincount(g, v, G)
        Xm = np.column_stack([np.bincount(g, v * X[:, j], G) / np.maximum(sv, 1e-12) for j in range(X.shape[1])])
        Xt = X - Xm[g]
        grad = Xt.T @ (w * (e - n * p))
        Hs = (Xt * v[:, None]).T @ Xt
        step = np.linalg.solve(Hs + 1e-10 * np.eye(len(theta)), grad)
        step = step * min(1.0, 2.0 / max(np.max(np.abs(step)), 1e-12))     # cap the Newton step
        theta += step
        if np.max(np.abs(theta)) > 20:          # quasi-separation: no finite estimate
            theta = np.full_like(theta, np.nan)
            break
        if np.max(np.abs(step)) < tol:
            break
    if not want_cov:
        return theta
    u = Xt * (w * (e - n * p))[:, None]
    _, ci_ = np.unique(cl, return_inverse=True)
    Sc = np.column_stack([np.bincount(ci_, u[:, j]) for j in range(u.shape[1])])
    Hi = np.linalg.inv(Hs)
    return theta, Hi @ (Sc.T @ Sc) @ Hi


def fit(t, kind, w_patch=None):
    X, names = design(t, kind)
    g = (t.patch.values * 2 + t.post.values).astype(np.int64)
    w = None if w_patch is None else w_patch[t.patch.values]
    th = fe_logit(X, t.n.values.astype(float), t.e.values.astype(float), g, w)
    return dict(zip(names, th))


def fit_cov(t, kind):
    """Point estimates and cluster-robust (patch) covariance of the contrasts, for K3."""
    X, names = design(t, kind)
    g = (t.patch.values * 2 + t.post.values).astype(np.int64)
    th, V = fe_logit(X, t.n.values.astype(float), t.e.values.astype(float), g, cl=t.patch.values.astype(np.int64) + 1)
    ix = {nm: i for i, nm in enumerate(names)}
    out = {}
    if kind == "height":
        i = ix["lnH_post"]
        out["H"] = (th[i] * LN2, V[i, i] * LN2 ** 2)
    else:
        if "spruce_post" in ix:
            i = ix["spruce_post"]
            out["SB"] = (th[i], V[i, i])
            if "pine_post" in ix:
                j = ix["pine_post"]
                out["SP"] = (th[i] - th[j], V[i, i] + V[j, j] - 2 * V[i, j])
    return out


def contrasts(par, kind):
    """log ORs: height per doubling; spruce vs broadleaf; spruce vs pine."""
    if kind == "height":
        return {"H": par["lnH_post"] * LN2}
    out = {}
    if "spruce_post" in par:
        out["SB"] = par["spruce_post"]
        if "pine_post" in par:
            out["SP"] = par["spruce_post"] - par["pine_post"]
    return out


def eligible(t, kind, contrast):
    """>= 30 patches with >= 200 at-risk px (damage year) in each of the two classes compared."""
    d = t[t.post == 1]
    if kind == "height":
        cs = d.groupby("cls").n.sum().sort_index()
        cut = cs.index[np.searchsorted(cs.cumsum().values, cs.sum() / 2)]     # n-weighted median bin
        a = d[d.cls < cut].groupby("patch").n.sum()
        b = d[d.cls >= cut].groupby("patch").n.sum()
    else:
        ca, cb = (0, 3) if contrast == "SB" else (0, 1)
        a = d[d.cls == ca].groupby("patch").n.sum()
        b = d[d.cls == cb].groupby("patch").n.sum()
    both = pd.concat([a, b], axis=1).fillna(0)
    return int(((both.iloc[:, 0] >= 200) & (both.iloc[:, 1] >= 200)).sum())


def boot(t, kind, n=NBOOT):
    P = t.patch.max() + 1
    out = []
    for _ in range(n):
        wp = RNG.multinomial(P, np.ones(P) / P).astype(float)
        try:
            out.append(contrasts(fit(t, kind, wp), kind))
        except Exception:  # noqa: BLE001
            out.append({})
    return pd.DataFrame(out)


def verdict(lo, hi):
    if lo > 0.8 and hi < 1.25:
        return "Virot"
    if lo > 1.5:
        return "forestry"
    if hi < 0.8:
        return "reversed"
    return "inconclusive"


def pool(est, bs, storms):
    """Inverse-variance pooling on the log scale; CI from pooled bootstrap draws."""
    var = {s: np.nanvar(bs[s]) for s in storms}
    w = {s: 1 / var[s] for s in storms if var[s] > 0}
    W = sum(w.values())
    pt = sum(w[s] * est[s] for s in w) / W
    draws = sum(w[s] * np.asarray(bs[s])[:NBOOT_EFF(bs, w)] for s in w) / W
    lo, hi = np.nanpercentile(draws, [2.5, 97.5])
    return pt, lo, hi, {s: w[s] / W for s in w}


def NBOOT_EFF(bs, w):
    return min(len(bs[s]) for s in w)


# ---------------------------------------------------------------- main
def run_contrast(kind, contrast, storms, P=5, outcome="e1", placebo=False, nboot=NBOOT):
    est, bs, per = {}, {}, {}
    for s in storms:
        if load(kind, s) is None:
            continue
        try:
            t = table(kind, s, P, outcome, placebo)
        except ValueError as ex:
            per[s] = dict(entered=False, note=str(ex))
            continue
        ne = eligible(t, kind, contrast)
        if ne < 30:
            per[s] = dict(eligible_patches=ne, entered=False)
            continue
        c = contrasts(fit(t, kind), kind)
        if contrast not in c or not np.isfinite(c[contrast]):
            per[s] = dict(eligible_patches=ne, entered=False, note="no finite estimate (separation)")
            continue
        est[s] = c[contrast]
        if nboot:
            b = boot(t, kind, nboot)
            bs[s] = b[contrast].values if contrast in b else np.full(nboot, np.nan)
            lo, hi = np.nanpercentile(bs[s], [2.5, 97.5])
        else:
            lo = hi = np.nan
        per[s] = dict(eligible_patches=ne, entered=True, OR=float(np.exp(est[s])),
                      ci=[float(np.exp(lo)), float(np.exp(hi))], n_patches=int(t.patch.max() + 1))
        print(f"  {kind} {contrast} P={P} {outcome} {'placebo ' if placebo else ''}{s}: OR {np.exp(est[s]):.3f} "
              f"({np.exp(lo):.3f}-{np.exp(hi):.3f}) patches {ne}", flush=True)
    res = dict(per_storm=per, storms=sorted(est))
    if est and nboot:
        pt, lo, hi, wts = pool(est, bs, sorted(est))
        signs = [np.sign(v) == np.sign(pt) for v in est.values()]
        v = verdict(np.exp(lo), np.exp(hi))
        consistent = np.mean(signs) >= 0.75
        res.update(OR=float(np.exp(pt)), ci=[float(np.exp(lo)), float(np.exp(hi))], weights=wts,
                   verdict=v, sign_share=float(np.mean(signs)), P3_consistent=bool(consistent),
                   final=v if consistent else "mixed")
    elif est:
        # point-only pooling with equal weights for checks without bootstrap
        res.update(logOR_by_storm={s: float(v) for s, v in est.items()})
    res["_est"] = {s: float(v) for s, v in est.items()}
    return res


def main():
    R = {"nboot": NBOOT}
    storms = [s for s in MAIN if load("height", s) is not None]
    R["damage_year"] = {s: damage_year(s) for s in storms}
    # K4 storm visible
    k4 = {}
    for s in storms:
        d = load("height", s)
        y = storm_year(s)
        D, rates = damage_year(s)
        g = d.groupby("year")[["n", "e1"]].sum()
        r = g.e1 / g.n
        base = r.loc[[y - 3, y - 2, y - 1]].mean()
        k4[s] = dict(D=D, rate_D=float(r.loc[D]), base=float(base), ratio=float(r.loc[D] / base),
                     visible=bool(r.loc[D] >= 2 * base))
    R["K4_spike"] = k4
    vis = [s for s in storms if k4[s]["visible"]]
    print("visible storms:", vis, flush=True)

    k2 = json.load(open(DER / "k2_r3.json")) if (DER / "k2_r3.json").exists() else {}
    h_storms = [s for s in vis if s != "Gudrun" and k2.get(s, {}).get("pass_", True)]
    R["height_storms"] = h_storms

    # P1, P2 primary
    R["P1"] = run_contrast("height", "H", h_storms)
    R["P2_SB"] = run_contrast("species", "SB", vis)
    R["P2_SP"] = run_contrast("species", "SP", vis)
    # Gudrun height, exploratory (unvalidated)
    if "Gudrun" in vis:
        R["P1_Gudrun_exploratory"] = run_contrast("height", "H", ["Gudrun"])

    # K1 placebo: same storms, fake damage year, point estimates pooled with the real weights
    k1 = {}
    for key, kind, c, st in (("P1", "height", "H", h_storms), ("P2_SB", "species", "SB", vis),
                             ("P2_SP", "species", "SP", vis)):
        real = R[key]
        if "weights" not in real:
            continue
        pl = run_contrast(kind, c, real["storms"], placebo=True, nboot=0)["_est"]
        w = {s: real["weights"][s] for s in pl if s in real["weights"]}
        if not w:
            continue
        lp = sum(w[s] * pl[s] for s in w) / sum(w.values())
        lr = np.log(real["OR"])
        void = bool(np.sign(lp) == np.sign(lr) and abs(lp) >= 0.5 * abs(lr))
        k1[key] = dict(placebo_OR=float(np.exp(lp)), real_OR=real["OR"], placebo_by_storm={s: float(np.exp(v)) for s, v in pl.items()},
                       void=void)
    R["K1"] = k1

    # K6 patch size (point estimates, real weights)
    k6 = {}
    for key, kind, c in (("P1", "height", "H"), ("P2_SB", "species", "SB")):
        real = R[key]
        if "weights" not in real:
            continue
        ors = {}
        for P in (2, 5, 10):
            e = run_contrast(kind, c, real["storms"], P=P, nboot=0)["_est"]
            w = {s: real["weights"][s] for s in e if s in real["weights"]}
            ors[P] = float(np.exp(sum(w[s] * e[s] for s in w) / sum(w.values())))
        k6[key] = dict(OR_by_patch_km=ors, ratio=max(ors.values()) / min(ors.values()),
                       pass_=bool(max(ors.values()) / min(ors.values()) <= 1.15))
    R["K6"] = k6

    # exploratory: secondary outcome (agents 1, 4)
    R["secondary"] = {}
    for key, kind, c, st in (("P1", "height", "H", h_storms), ("P2_SB", "species", "SB", vis),
                             ("P2_SP", "species", "SP", vis)):
        R["secondary"][key] = run_contrast(kind, c, st, outcome="e2", nboot=min(NBOOT, 200))

    for k in list(R):
        if isinstance(R[k], dict):
            R[k].pop("_est", None)
    for k in R.get("secondary", {}):
        R["secondary"][k].pop("_est", None)
    R["mode"] = MODE
    out = "results_r3.json" if MODE == "registered" else "results_r3_posthoc.json"
    json.dump(R, open(DER / out, "w"), indent=1, default=float)
    print(json.dumps({k: R[k] for k in ("P1", "P2_SB", "P2_SP", "K1", "K6") if k in R}, indent=1, default=float))


if __name__ == "__main__":
    main()
