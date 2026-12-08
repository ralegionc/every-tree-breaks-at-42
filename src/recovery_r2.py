"""Round 2 K3: plant U50 = 42 m/s (scale 3 m/s, same for every storm) and a spruce effect of -6 m/s on
the real station gusts, forest weights and spruce shares, then refit model B + S.
Run: python src/recovery_r2.py  ->  data/derived/k3_r2.json
"""
import os
import sys
import json
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(__file__))
os.environ["NBOOT"] = "0"
from config import DER, MAIN  # noqa: E402
import analysis_r2 as A  # noqa: E402

RNG = np.random.default_rng(11)
U0, SCALE, SPRUCE = 42.0, 3.0, -6.0


def kappa(d):
    f = A.model_a(d)
    mu = 1 / (1 + np.exp(-(f["a"] + f["b"] * d.G)))
    k = np.median(mu * (1 - mu) / np.maximum((d.y - mu) ** 2, 1e-6)) - 1
    return float(np.clip(k, 2, 500))


def main(n=200):
    d = A.load("D_H")
    d = d[d.storm.isin(MAIN)]
    d = d[d.storm.isin(A.eligible(d)) & d.S.notna()].reset_index(drop=True)
    ks = {s: kappa(g) for s, g in d.groupby("storm")}
    kap = d.storm.map(ks).values
    u_i = U0 + SPRUCE * (d.S - d.S.mean())
    mu = (1 / (1 + np.exp(-(d.G - u_i) / SCALE))).clip(1e-4, 1 - 1e-4)
    common, signs, effects, fails = [], 0, [], 0
    for _ in range(n):
        p = d.copy()
        p["y"] = RNG.beta(mu * kap, (1 - mu) * kap)
        try:
            m = A.model_b(p, extra="S")
            common.append(np.mean(list(m["U50"].values())))
            effects.append(m["extra_effect"])
            signs += m["extra_effect"] < 0
        except Exception:
            fails += 1
            common.append(np.nan)
    c = np.array(common)
    hit = np.isfinite(c) & (np.abs(c - U0) <= 2)
    out = dict(n=n, storms=sorted(d.storm.unique()), rows=len(d), kappa=ks, fit_failures=fails,
               U50_median=float(np.nanmedian(c)), U50_within_2=float(hit.mean()),
               spruce_effect_median=float(np.nanmedian(effects)), spruce_sign_correct=signs / n,
               share_rows_above_36=float((d.G >= 36).mean()),
               K3_pass=bool(hit.mean() >= 0.9 and signs / n >= 0.9))
    print(json.dumps(out, indent=1))
    json.dump(out, open(DER / "k3_r2.json", "w"), indent=1)


if __name__ == "__main__":
    main()
