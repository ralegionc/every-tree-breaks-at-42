"""Round 4 K3: plant known laws on the real structure of the Q1 and Q2 storms and refit (100 runs each).
  H2  planted OR_H = 2 per doubling           -> recovered within +-20 % in >= 90 %
  H1  planted OR_H = 1                        -> cluster-robust CI covers 1 in >= 90 %
  SB1 planted OR_SB = 1                       -> CI covers 1 in >= 90 %
  HX  planted OR_H = 2 plus exposure effects (the observed Q3 TPI and edge coefficients, on the real covariates,
      which carry their real correlation with height) -> adjusted OR_H within +-20 % in >= 90 %
Group (patch x period) rates come from the observed totals; damage falls in 3 x 3 pixel blocks, as in round 3.
Pooling uses inverse sandwich variances. Run after r4_analysis.py: python src/r4_recovery.py -> data/derived/k3_r4.json
"""
import os
import sys
import json
import pickle
import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
os.environ["NBOOT"] = "0"
from config import DER  # noqa: E402
import r4_analysis as A  # noqa: E402
from analysis_r3 import fe_logit, HMID, LN2  # noqa: E402

RNG = np.random.default_rng(14)
RUNS = int(os.environ.get("RUNS", 100))


def simulate(t, kind, gamma, beta=None):
    t = t.copy()
    grp = t.patch.values * 2 + t.post.values
    sn = np.bincount(grp, t.n.values.astype(float))
    se = np.bincount(grp, t.e.values.astype(float))
    r = np.clip(se / np.maximum(sn, 1), 1e-4, 0.95)
    a = np.log(r / (1 - r))[grp]
    post = t.post.values
    if kind == "height":
        terms = []
        if gamma:
            terms.append((gamma, np.log(HMID[t.cls.values])))
        if beta:
            terms += [(beta["tpi"], t.tpi.values), (beta["le"], t.le.values)]
        for coef, x in terms:
            m = np.bincount(grp, t.n.values * x) / np.maximum(sn, 1)
            a = a + coef * post * (x - m[grp])
    p = 1 / (1 + np.exp(-a))
    n = t.n.values.astype(np.int64)
    nb, rem = n // 9, n % 9
    t["e"] = 9 * RNG.binomial(nb, p) + RNG.binomial(rem, p)
    return t


def est_var(t, kind, cov):
    X, names = A.design(t, kind, cov)
    g = (t.patch.values * 2 + t.post.values).astype(np.int64)
    th, V = fe_logit(X, t.n.values.astype(float), t.e.values.astype(float), g, cl=t.patch.values.astype(np.int64) + 1)
    i = names.index("lnH_post" if kind == "height" else "spruce_post")
    k = LN2 if kind == "height" else 1.0
    return th[i] * k, V[i, i] * k * k


def pooled(tables, kind, gamma, cov=False, beta=None):
    est, var = {}, {}
    for s, t in tables.items():
        try:
            e, v = est_var(simulate(t, kind, gamma, beta), kind, cov)
        except Exception:  # noqa: BLE001
            continue
        if np.isfinite(e) and v > 0:
            est[s], var[s] = e, v
    w = {s: 1 / var[s] for s in est}
    W = sum(w.values())
    pt = sum(w[s] * est[s] for s in w) / W
    sd = np.sqrt(1 / W)
    return np.exp(pt), np.exp(pt - 1.96 * sd), np.exp(pt + 1.96 * sd), len(est)


def main():
    R = pickle.load(open(DER / "r4_state.pkl", "rb"))
    out = {}
    q3 = R["Q3"]
    beta = None
    if q3.get("storms"):
        # observed exposure x post coefficients, averaged over the Q3 storms (per SD of each covariate)
        bt, be = [], []
        for s in q3["storms"]:
            par = A.fit(A.table("height", s, cov=True), "height", cov=True)
            bt.append(par["tpi_post"])
            be.append(par["le_post"])
        beta = dict(tpi=float(np.mean(bt)), le=float(np.mean(be)))
        out["HX_beta"] = beta
    plans = (("H2", "height", R["Q1"].get("storms", []), 1.0, False, None),
             ("H1", "height", R["Q1"].get("storms", []), 0.0, False, None),
             ("SB1", "species", R["Q2"].get("storms", []), 0.0, False, None),
             ("HX", "height", q3.get("storms", []), 1.0, True, beta))
    for label, kind, storms, gamma, cov, b in plans:
        if not storms or (label == "HX" and b is None):
            out[label] = dict(note="no storms entered")
            continue
        tables = {s: A.table(kind, s, cov=cov) for s in storms}
        vals = [pooled(tables, kind, gamma, cov, b) for _ in range(RUNS)]
        pts = np.array([v[0] for v in vals])
        if gamma:
            hit = float(np.mean(np.abs(pts / 2 - 1) <= 0.2))
            out[label] = dict(median_OR=float(np.median(pts)), within_20pct=hit, pass_=bool(hit >= 0.9))
        else:
            cover = float(np.mean([v[1] <= 1 <= v[2] for v in vals]))
            out[label] = dict(median_OR=float(np.median(pts)), ci_covers_1=cover, pass_=bool(cover >= 0.9))
        print(label, out[label], flush=True)
        json.dump(out, open(DER / "k3_r4.json", "w"), indent=1)
    json.dump(out, open(DER / "k3_r4.json", "w"), indent=1)


if __name__ == "__main__":
    main()
