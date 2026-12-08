"""K3: plant a known fragility law on the real gust, forest and height fields and check that the
pipeline gets it back. U50 = 42 m/s, logistic scale 3 m/s, height elasticity -0.2.
Run: python src/recovery.py  ->  data/derived/k3.json
"""
import os
import sys
import json
import numpy as np
import pandas as pd
import statsmodels.api as sm

sys.path.insert(0, os.path.dirname(__file__))
os.environ["NBOOT"] = "0"
from config import DER, SYSTEMATIC  # noqa: E402
import analysis as A  # noqa: E402

RNG = np.random.default_rng(7)
U0, SCALE, ELAST = 42.0, 3.0, -0.2


def beta_precision(df):
    """Match the observed scatter of D around its fitted fragility curve."""
    f = A.fit_u50(df)
    mu = 1 / (1 + np.exp(-(f["a"] + f["b"] * df.G)))
    resid2 = (df.y - mu) ** 2
    k = np.median(mu * (1 - mu) / np.maximum(resid2, 1e-6)) - 1
    return float(np.clip(k, 2, 500))


def plant(df, kappa, elast=ELAST):
    H = df.H_med.clip(lower=3)
    href = np.exp(np.log(H).mean())
    u50 = U0 * (H / href) ** elast
    mu = 1 / (1 + np.exp(-(df.G - u50) / SCALE))
    mu = mu.clip(1e-4, 1 - 1e-4)
    y = RNG.beta(mu * kappa, (1 - mu) * kappa)
    out = df.copy()
    out["y"] = y
    return out


def main(n=200):
    storms = [s for s in SYSTEMATIC if (DER / f"cells_{s}.parquet").exists()]
    frames = {s: A.load(s, "D_F") for s in storms}
    frames = {s: d[d.H_med > 0] for s, d in frames.items() if len(d) >= 10 and d.y.max() > 0}
    kappas = {s: beta_precision(d) for s, d in frames.items()}
    klaus = frames["Klaus"]
    u_hits, e_signs, u_est = 0, 0, []
    for i in range(n):
        d = plant(klaus, kappas["Klaus"], elast=0.0)
        u = A.fit_u50(d)["U50"]
        u_est.append(u)
        u_hits += abs(u - U0) <= 2
        # elasticity: pooled over all systematic storms, storm intercepts and slopes + lnH
        parts = []
        for s, ds in frames.items():
            p = plant(ds, kappas[s])
            p["lnH"] = np.log(p.H_med)
            parts.append(p)
        D = pd.concat(parts, ignore_index=True)
        used = sorted(D.storm.unique())
        X = pd.DataFrame({**{f"c_{s}": (D.storm == s).astype(float) for s in used},
                          **{f"g_{s}": (D.storm == s).astype(float) * D.G for s in used}})
        X["lnH"] = D.lnH - D.lnH.mean()
        r = A.glm(D.y.values, X.values, D.w.values)
        p_ = pd.Series(r.params, index=X.columns)
        e = np.mean([(-p_["lnH"] / p_[f"g_{s}"]) / (-p_[f"c_{s}"] / p_[f"g_{s}"]) for s in used])
        e_signs += e < 0
    out = dict(n=n, kappa=kappas, U50_median=float(np.median(u_est)),
               U50_within_2=u_hits / n, elasticity_sign_correct=e_signs / n,
               K3_pass=bool(u_hits / n >= 0.9 and e_signs / n >= 0.9), storms=list(frames))
    print(json.dumps(out, indent=1))
    json.dump(out, open(DER / "k3.json", "w"), indent=1)


if __name__ == "__main__":
    main()
