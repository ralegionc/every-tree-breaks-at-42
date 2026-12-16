"""Round 4 analysis (PREREGISTRATION_ROUND4.md): Q1 height, Q2 spruce vs broadleaf, Q3 exposure, K1, K4-K7.
Same fixed-effects logit as round 3 (patch x period effects absorbed), damage year D against baseline Y-3..Y-1.
Run: NBOOT=1000 python src/r4_analysis.py  ->  data/derived/results_r4.json
"""
import os
import sys
import json
import pickle
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(__file__))
from config import DER  # noqa: E402
from analysis_r3 import fe_logit, verdict, LN2, HMID  # noqa: E402
from r4_config import R4, Y, D, baseline, placebo  # noqa: E402

NBOOT = int(os.environ.get("NBOOT", 1000))
RNG = np.random.default_rng(4)
MIN_CLASS = 2000
FILTER = {}          # storm -> array of 5 km patch keys (px * 100000 + py); post-hoc analyses only
_cache = {}


def _reduce(src, dst, keys, vals, fn=None):
    """Aggregate a large parquet in batches: sum vals over keys (keys may be derived by fn)."""
    import pyarrow.parquet as pq
    parts = []
    f = pq.ParquetFile(src)
    for b in f.iter_batches(batch_size=5_000_000):
        d = b.to_pandas()
        if fn is not None:
            d = fn(d)
        parts.append(d.groupby(keys, as_index=False)[vals].sum())
        if len(parts) >= 8:
            parts = [pd.concat(parts).groupby(keys, as_index=False)[vals].sum()]
    out = pd.concat(parts).groupby(keys, as_index=False)[vals].sum()
    out.to_parquet(dst, index=False)
    return out


def load(kind, s, cov=False):
    """species: as built. height: 1 km cells summed over the covariate bins; height + cov: 5 km patches (cx, cy hold
    the patch index x 5 so that floor(c / 5) recovers it) with the covariate bins kept."""
    k = (kind, s, cov)
    if k not in _cache:
        p = DER / f"r4_{kind}_{s}.parquet"
        if not p.exists():
            _cache[k] = None
        elif kind == "species":
            _cache[k] = pd.read_parquet(p)
        elif not cov:
            q = DER / f"r4_h1k_{s}.parquet"
            _cache[k] = pd.read_parquet(q) if q.exists() else _reduce(p, q, ["cx", "cy", "cls", "year"], ["n", "e1", "e2"])
        else:
            q = DER / f"r4_h5kcov_{s}.parquet"

            def to5(d):
                d["cx"] = np.floor_divide(d.cx, 5) * 5
                d["cy"] = np.floor_divide(d.cy, 5) * 5
                return d
            _cache[k] = pd.read_parquet(q) if q.exists() else _reduce(
                p, q, ["cx", "cy", "cls", "tb", "eb", "year"], ["n", "e1", "e2", "stpi", "sle"], to5)
    return _cache[k]


_drop = None


def dropped():
    """(storm, px, py) -> set of calm years removed at that patch."""
    global _drop
    if _drop is None:
        p = pd.read_parquet(DER / "r4_patches.parquet")
        p = p[p.keep & (p.dropped_years != "")]
        _drop = {}
        for r in p.itertuples():
            _drop[(r.storm, r.px, r.py)] = {int(v) for v in r.dropped_years.split(",")}
    return _drop


def years(s, mode):
    if mode == "real":
        return D(s), baseline(s)
    if mode == "placebo":
        return placebo(s)
    if mode == "next":                   # K7: D+1 against the same baseline
        return D(s) + 1, baseline(s)
    raise ValueError(mode)


def table(kind, s, P=5, outcome="e1", mode="real", cov=False):
    d = load(kind, s, cov)
    Dy, base = years(s, mode)
    d = d[d.year.isin(base + [Dy])].copy()
    # calm years that are another storm's damage year at that 5 km patch
    k5 = np.floor_divide(d.cx.values, 5).astype(np.int64) * 100000 + np.floor_divide(d.cy.values, 5)
    bad = np.zeros(len(d), bool)
    by_year = {}
    for (st, x, y), yrs in dropped().items():
        if st == s:
            for yy in yrs:
                by_year.setdefault(yy, []).append(x * 100000 + y)
    for yy, ks in by_year.items():
        if yy != Dy:
            bad |= (d.year.values == yy) & np.isin(k5, ks)
    if s in FILTER:                       # post-hoc: keep only these 5 km patches
        bad |= ~np.isin(k5, FILTER[s])
    d = d[~bad]
    # tiny classes: < 2,000 at-risk px in D within the storm
    cs = d[d.year == Dy].groupby("cls").n.sum()
    d = d[d.cls.isin(cs[cs >= MIN_CLASS].index)]
    d["post"] = (d.year == Dy).astype(np.int8)
    d["px"] = np.floor_divide(d.cx, P)
    d["py"] = np.floor_divide(d.cy, P)
    keys = ["px", "py", "post", "cls"] + (["tb", "eb"] if cov else [])
    vals = ["n", outcome] + (["stpi", "sle"] if cov else [])
    t = d.groupby(keys, as_index=False)[vals].sum().rename(columns={outcome: "e"})
    t["patch"] = pd.factorize(t.px.astype(np.int64) * 100000 + t.py.astype(np.int64))[0]
    if cov:
        for c, sc in (("tpi", "stpi"), ("le", "sle")):
            m = t[sc] / t.n
            mu = (t[sc]).sum() / t.n.sum()
            sd = np.sqrt(((m - mu) ** 2 * t.n).sum() / t.n.sum())
            t[c] = (m - mu) / sd
    return t


def design(t, kind, cov=False):
    post = t.post.values.astype(float)
    if kind == "height":
        lnh = np.log(HMID[t.cls.values])
        lnh = lnh - lnh.mean()
        cols, names = [lnh, lnh * post], ["lnH", "lnH_post"]
        if cov:
            for c in ("tpi", "le"):
                cols += [t[c].values, t[c].values * post]
                names += [c, f"{c}_post"]
        return np.column_stack(cols), names
    cols, names = [], []
    for c, nm in ((0, "spruce"), (1, "pine"), (2, "fir")):
        if (t.cls == c).any():
            ind = (t.cls.values == c).astype(float)
            cols += [ind, ind * post]
            names += [nm, f"{nm}_post"]
    return np.column_stack(cols), names


def fit(t, kind, cov=False, w_patch=None, init=None):
    X, names = design(t, kind, cov)
    g = (t.patch.values * 2 + t.post.values).astype(np.int64)
    w = None if w_patch is None else w_patch[t.patch.values]
    th = fe_logit(X, t.n.values.astype(float), t.e.values.astype(float), g, w, init=init)
    return dict(zip(names, th))


def contrast(par, c):
    if c == "H":
        return par.get("lnH_post", np.nan) * LN2
    if c == "SB":
        return par.get("spruce_post", np.nan)
    raise ValueError(c)


def has_broadleaf(t):
    return bool((t.cls == 3).any())


def eligible(t, kind):
    d = t[t.post == 1]
    if kind == "height":
        cs = d.groupby("cls").n.sum().sort_index()
        cut = cs.index[np.searchsorted(cs.cumsum().values, cs.sum() / 2)]
        a = d[d.cls < cut].groupby("patch").n.sum()
        b = d[d.cls >= cut].groupby("patch").n.sum()
    else:
        a = d[d.cls == 0].groupby("patch").n.sum()
        b = d[d.cls == 3].groupby("patch").n.sum()
    both = pd.concat([a, b], axis=1).fillna(0)
    return int(((both.iloc[:, 0] >= 200) & (both.iloc[:, 1] >= 200)).sum())


def one(t, kind, c, cov, w=None, init=None, full=False):
    par = fit(t, kind, cov, w, init)
    if full:
        return par
    if c == "SB" and not has_broadleaf(t):
        return np.nan
    return contrast(par, c)


def _boot_chunk(args):
    t, kind, c, cov, n, seed, init = args
    rng = np.random.default_rng(seed)
    P = t.patch.max() + 1
    out = np.full(n, np.nan)
    for b in range(n):
        wp = rng.multinomial(P, np.ones(P) / P).astype(float)
        try:
            out[b] = one(t, kind, c, cov, wp, init)
        except Exception:  # noqa: BLE001
            pass
    return out


def boot(t, kind, c, cov, n):
    par = one(t, kind, c, cov, full=True)
    init = None if not np.all(np.isfinite(list(par.values()))) else list(par.values())   # warm start
    nw = int(os.environ.get("NBW", 3)) if cov else 1
    seeds = RNG.integers(0, 2 ** 31, nw)
    sizes = [n // nw + (i < n % nw) for i in range(nw)]
    jobs = [(t, kind, c, cov, k, sd, init) for k, sd in zip(sizes, seeds)]
    if nw == 1:
        return _boot_chunk(jobs[0])
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(nw) as ex:
        return np.concatenate(list(ex.map(_boot_chunk, jobs)))


def pool(est, bs):
    var = {s: np.nanvar(bs[s]) for s in est}
    w = {s: 1 / var[s] for s in est if var[s] > 0 and np.isfinite(var[s])}
    W = sum(w.values())
    pt = sum(w[s] * est[s] for s in w) / W
    nb = min(len(bs[s]) for s in w)
    draws = sum(w[s] * np.asarray(bs[s])[:nb] for s in w) / W
    lo, hi = np.nanpercentile(draws, [2.5, 97.5])
    return pt, lo, hi, {s: w[s] / W for s in w}


def run(kind, c, storms, P=5, outcome="e1", mode="real", cov=False, nboot=NBOOT, check_elig=True, log=""):
    est, bs, per = {}, {}, {}
    for s in storms:
        if load(kind, s) is None:
            per[s] = dict(entered=False, note="no table")
            continue
        t = table(kind, s, P, outcome, mode, cov)
        if check_elig:
            ne = eligible(t, kind)
            if ne < 30:
                per[s] = dict(eligible_patches=ne, entered=False)
                continue
        else:
            ne = None
        e = one(t, kind, c, cov)
        if not np.isfinite(e):
            per[s] = dict(eligible_patches=ne, entered=False, note="no finite estimate")
            continue
        est[s] = e
        if nboot:
            bs[s] = boot(t, kind, c, cov, nboot)
            lo, hi = np.nanpercentile(bs[s], [2.5, 97.5])
        else:
            lo = hi = np.nan
        per[s] = dict(eligible_patches=ne, entered=True, OR=float(np.exp(e)), ci=[float(np.exp(lo)), float(np.exp(hi))],
                      n_patches=int(t.patch.max() + 1), px_D=int(t[t.post == 1].n.sum()))
        print(f"  {log}{kind} {c} {mode} P={P} {outcome}{' cov' if cov else ''} {s}: OR {np.exp(e):.3f} "
              f"({np.exp(lo):.3f}-{np.exp(hi):.3f}) eligible {ne}", flush=True)
    res = dict(per_storm=per, storms=sorted(est), _est=est, _bs=bs)
    if est and nboot:
        pt, lo, hi, wts = pool(est, bs)
        signs = [np.sign(v) == np.sign(pt) for v in est.values()]
        v = verdict(np.exp(lo), np.exp(hi))
        share = float(np.mean(signs))
        res.update(OR=float(np.exp(pt)), ci=[float(np.exp(lo)), float(np.exp(hi))], weights=wts, verdict=v,
                   sign_share=share, final=v if share >= 0.75 else "mixed")
    return res


def pooled_point(est, weights):
    w = {s: weights[s] for s in est if s in weights}
    return sum(w[s] * est[s] for s in w) / sum(w.values()) if w else np.nan


def clean(r):
    return {k: v for k, v in r.items() if not k.startswith("_")}


def main():
    R = {"nboot": NBOOT}
    storms = [s for s in R4 if load("height", s) is not None]
    # K4 storm visible (kept patches, all classes)
    k4 = {}
    for s in storms:
        d = load("height", s)
        g = d.groupby("year")[["n", "e1"]].sum()
        r = g.e1 / g.n
        base = r.loc[baseline(s)].mean()
        k4[s] = dict(D=D(s), rate_D=float(r.loc[D(s)]), base=float(base), ratio=float(r.loc[D(s)] / base),
                     visible=bool(r.loc[D(s)] >= 2 * base))
    R["K4"] = k4
    vis = [s for s in storms if k4[s]["visible"]]
    print("K4 visible:", vis, {s: round(k4[s]["ratio"], 2) for s in storms}, flush=True)

    # K5 Bonannella: spruce and broadleaf each >= 5 % of species-classified forest (at risk in D)
    k5 = {}
    for s in vis:
        d = load("species", s)
        c = d[d.year == D(s)].groupby("cls").n.sum()
        sh = c / c.sum()
        k5[s] = dict(spruce=float(sh.get(0, 0)), pine=float(sh.get(1, 0)), fir=float(sh.get(2, 0)),
                     broadleaf=float(sh.get(3, 0)), pass_=bool(sh.get(0, 0) >= 0.05 and sh.get(3, 0) >= 0.05))
    R["K5"] = k5
    # K2 height legend
    k2 = json.load(open(DER / "k2_r4.json")) if (DER / "k2_r4.json").exists() else {}
    R["K2"] = k2
    h_storms = [s for s in vis if k2.get(s, {}).get("pass_", False)]
    sp_storms = [s for s in vis if k5[s]["pass_"]]
    R["Q1_storms_candidates"], R["Q2_storms_candidates"] = h_storms, sp_storms

    # Q1, Q2, Q3
    q1 = run("height", "H", h_storms, log="Q1 ")
    q2 = run("species", "SB", sp_storms, log="Q2 ")
    q3 = run("height", "H", q1["storms"], cov=True, check_elig=False, log="Q3 ")
    # K1 placebo, pooled with real weights
    k1 = {}
    for key, kind, c, real in (("Q1", "height", "H", q1), ("Q2", "species", "SB", q2)):
        if "weights" not in real:
            continue
        pl = run(kind, c, real["storms"], mode="placebo", nboot=0, check_elig=False, log="K1 ")["_est"]
        lp = pooled_point(pl, real["weights"])
        lr = np.log(real["OR"])
        k1[key] = dict(placebo_OR=float(np.exp(lp)), real_OR=real["OR"],
                       by_storm={s: float(np.exp(v)) for s, v in pl.items()},
                       void=bool(np.sign(lp) == np.sign(lr) and abs(lp) >= 0.5 * abs(lr)))
    R["K1"] = k1
    # K7 pulse vs wave (species)
    k7 = {}
    if "weights" in q2:
        nx = run("species", "SB", q2["storms"], mode="next", nboot=0, check_elig=False, log="K7 ")["_est"]
        for s in q2["storms"]:
            k7[s] = dict(OR_D=float(np.exp(q2["_est"][s])), OR_D1=float(np.exp(nx.get(s, np.nan))),
                         flagged=bool(nx.get(s, -np.inf) > q2["_est"][s]))
    R["K7"] = k7
    # K6 patch size
    k6 = {}
    for key, kind, c, real in (("Q1", "height", "H", q1), ("Q2", "species", "SB", q2)):
        if "weights" not in real:
            continue
        ors = {}
        for P in (2, 5, 10):
            e = run(kind, c, real["storms"], P=P, nboot=0, check_elig=False, log="K6 ")["_est"]
            ors[P] = float(np.exp(pooled_point(e, real["weights"])))
        k6[key] = dict(OR_by_patch_km=ors, ratio=max(ors.values()) / min(ors.values()),
                       pass_=bool(max(ors.values()) / min(ors.values()) <= 1.15))
    R["K6"] = k6

    R["Q1"], R["Q2"], R["Q3"] = q1, q2, q3
    R["secondary"] = {"Q1": clean(run("height", "H", q1["storms"], outcome="e2", nboot=min(NBOOT, 200), check_elig=False)),
                      "Q2": clean(run("species", "SB", q2["storms"], outcome="e2", nboot=min(NBOOT, 200), check_elig=False))}
    pickle.dump(R, open(DER / "r4_state.pkl", "wb"))
    verdicts()


def verdicts():
    R = pickle.load(open(DER / "r4_state.pkl", "rb"))
    q1, q2, q3, k1, k7 = R["Q1"], R["Q2"], R["Q3"], R["K1"], R["K7"]
    k3 = json.load(open(DER / "k3_r4.json")) if (DER / "k3_r4.json").exists() else {}
    R["K3"] = k3
    out = {}
    # Q1
    if "verdict" in q1:
        void = k1.get("Q1", {}).get("void", False) or k3.get("H2", {}).get("pass_") is False or k3.get("H1", {}).get("pass_") is False
        ok = q1["final"] == "forestry" and len(q1["storms"]) >= 3 and not void
        out["Q1"] = "void" if void else ("not testable" if len(q1["storms"]) < 3 else ("replicated" if ok else "not replicated"))
    else:
        out["Q1"] = "not testable"
    # Q2 with leave-heaviest-out and K7
    if "verdict" in q2:
        top = max(q2["weights"], key=q2["weights"].get)
        rest = [s for s in q2["storms"] if s != top]
        if rest:
            pt, lo, hi, _ = pool({s: q2["_est"][s] for s in rest}, {s: q2["_bs"][s] for s in rest})
            q2["leave_out"] = dict(storm=top, weight=q2["weights"][top], OR=float(np.exp(pt)),
                                   ci=[float(np.exp(lo)), float(np.exp(hi))], lo_above_1=bool(np.exp(lo) > 1.0))
        else:
            q2["leave_out"] = dict(storm=top, note="only one storm", lo_above_1=False)
        flagged = [s for s in q2["storms"] if k7.get(s, {}).get("flagged")]
        unf = [s for s in q2["storms"] if s not in flagged]
        q2["K7_flagged"] = flagged
        if flagged and unf:
            pt, lo, hi, w = pool({s: q2["_est"][s] for s in unf}, {s: q2["_bs"][s] for s in unf})
            signs = [np.sign(q2["_est"][s]) == np.sign(pt) for s in unf]
            v = verdict(np.exp(lo), np.exp(hi))
            q2["without_flagged"] = dict(storms=unf, OR=float(np.exp(pt)), ci=[float(np.exp(lo)), float(np.exp(hi))],
                                         verdict=v, final=v if np.mean(signs) >= 0.75 else "mixed")
        void = k1.get("Q2", {}).get("void", False) or k3.get("SB1", {}).get("pass_") is False
        if void:
            out["Q2"] = "void"
        elif len(q2["storms"]) < 3:
            out["Q2"] = "not testable"
        elif flagged and not unf:
            out["Q2"] = "not testable (all storms flagged by K7)"
        else:
            ok = q2["final"] == "forestry" and q2["leave_out"]["lo_above_1"]
            if flagged:
                ok = ok and q2["without_flagged"]["final"] == "forestry"
            out["Q2"] = "replicated" if ok else "not replicated"
    else:
        out["Q2"] = "not testable"
    # Q3
    if "verdict" in q3 and "OR" in q1:
        ratio = np.log(q3["OR"]) / np.log(q1["OR"])
        q3["kept_share"] = float(ratio)
        if k3.get("HX", {}).get("pass_") is False:
            out["Q3"] = "void"
        elif q3["final"] == "forestry" and ratio >= 0.7:
            out["Q3"] = "size, not exposure"
        elif ratio < 0.5:
            out["Q3"] = "exposure explains much of it"
        else:
            out["Q3"] = "partly"
    else:
        out["Q3"] = "not testable"
    out["overall"] = "confirmed" if out["Q1"] == "replicated" and out["Q2"] == "replicated" else "not confirmed"
    R["verdicts"] = out
    R["Q1"], R["Q2"], R["Q3"] = clean(q1), clean(q2), clean(q3)
    R["verdicts"] = out
    json.dump(R, open(DER / "results_r4.json", "w"), indent=1, default=float)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    if sys.argv[1:] == ["verdicts"]:
        verdicts()
    else:
        main()
