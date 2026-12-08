"""Round 3 K3: plant known laws on the real patch x class x period structure and refit.
Group (patch x period) rates come from the observed totals; damage falls in 3 x 3 pixel blocks.
Plants: OR_H = 2 per doubling (recover within +-20 % in >= 90 %), OR_H = 1 (CI covers 1 in >= 90 %),
OR_SB = 1 (CI covers 1 in >= 90 %). 100 runs each.
CIs here are cluster-robust (patch) sandwich CIs, pooled with the real inverse-variance weights; a bootstrap inside
each of 100 runs would take about a day. The sandwich SE matches the bootstrap SD on real data (checked).
Run: python src/recovery_r3.py  ->  data/derived/k3_r3.json
"""
import os
import sys
import json
import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
os.environ["NBOOT"] = "0"
from config import DER  # noqa: E402
import analysis_r3 as A  # noqa: E402

RNG = np.random.default_rng(13)
RUNS = 100


def simulate(t, kind, gamma):
    t = t.copy()
    grp = t.patch.values * 2 + t.post.values
    sn = np.bincount(grp, t.n.values.astype(float))
    se = np.bincount(grp, t.e.values.astype(float))
    r = np.clip(se / np.maximum(sn, 1), 1e-4, 0.95)
    a = np.log(r / (1 - r))[grp]
    if kind == "height" and gamma:
        lnh = np.log(A.HMID[t.cls.values])
        m = np.bincount(grp, t.n.values * lnh) / np.maximum(sn, 1)
        a = a + gamma * t.post.values * (lnh - m[grp])
    p = 1 / (1 + np.exp(-a))
    n = t.n.values.astype(np.int64)
    nb, rem = n // 9, n % 9
    t["e"] = 9 * RNG.binomial(nb, p) + RNG.binomial(rem, p)
    return t


def pooled(tables, kind, key, gamma, weights):
    est, var = {}, {}
    for s, t in tables.items():
        c = A.fit_cov(simulate(t, kind, gamma), kind)
        if key in c:
            est[s], var[s] = c[key]
    w = {s: weights[s] for s in est}
    W = sum(w.values())
    pt = sum(w[s] * est[s] for s in w) / W
    sd = np.sqrt(sum((w[s] / W) ** 2 * var[s] for s in w))
    return np.exp(pt), np.exp(pt - 1.96 * sd), np.exp(pt + 1.96 * sd)


def main():
    sfx = "" if A.MODE == "registered" else "_posthoc"
    R = json.load(open(DER / f"results_r3{sfx}.json"))
    out = {}
    for label, kind, key, res_key, gamma in (("H_planted_2", "height", "H", "P1", 1.0),
                                             ("H_planted_1", "height", "H", "P1", 0.0),
                                             ("SB_planted_1", "species", "SB", "P2_SB", 0.0)):
        res = R[res_key]
        if "weights" not in res:
            out[label] = dict(note="contrast had no eligible storms")
            continue
        tables = {s: A.table(kind, s) for s in res["storms"]}
        vals = [pooled(tables, kind, key, gamma, res["weights"]) for _ in range(RUNS)]
        pts = np.array([v[0] for v in vals])
        cover1 = np.mean([v[1] <= 1 <= v[2] for v in vals])
        if label == "H_planted_2":
            hit = float(np.mean(np.abs(pts / 2 - 1) <= 0.2))
            out[label] = dict(median_OR=float(np.median(pts)), within_20pct=hit, pass_=bool(hit >= 0.9))
        else:
            out[label] = dict(median_OR=float(np.median(pts)), ci_covers_1=float(cover1), pass_=bool(cover1 >= 0.9))
        print(label, out[label], flush=True)
    out["K3_pass"] = bool(all(v.get("pass_", False) for v in out.values() if isinstance(v, dict) and "pass_" in v))
    json.dump(out, open(DER / f"k3_r3{sfx}.json", "w"), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
