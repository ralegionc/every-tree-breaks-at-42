"""Round 4 post-hoc (NOT pre-registered): the registered gust-line domains are mostly forest the storm did not damage,
so K4 removes almost every storm. Here each storm is cut to the 5 km patches it visibly hit:
  patch loss rate in D >= 2 x its own baseline rate, and >= 2 %, with >= 200 at-risk pixels in D (all classes)
The patch rule uses all height-classified pixels together, so it does not favour one class when there is no class
difference. The same contrasts, placebo (K1), pulse check (K7) and exposure model (Q3) are then run on those patches.
Sensitivity: the 2 % floor raised to 5 %.
Run: NBOOT=1000 python src/r4_posthoc.py -> data/derived/results_r4_posthoc.json
"""
import os
import sys
import json
import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
from config import DER  # noqa: E402
import r4_analysis as A  # noqa: E402
from r4_config import R4  # noqa: E402

NBOOT = A.NBOOT


def hit_patches(s, floor):
    A.FILTER.pop(s, None)
    t = A.table("height", s)
    g = t.groupby(["px", "py", "post"])[["n", "e"]].sum().unstack("post")
    g = g.dropna()
    rD = g[("e", 1)] / g[("n", 1)]
    rB = g[("e", 0)] / g[("n", 0)]
    ok = (rD >= 2 * rB) & (rD >= floor) & (g[("n", 1)] >= 200)
    idx = g.index[ok]
    keys = np.array([x * 100000 + y for x, y in idx], dtype=np.int64)
    return keys, dict(patches_all=int(len(g)), patches_hit=int(ok.sum()),
                      px_D_hit=int(g[("n", 1)][ok].sum()), rate_D_hit=float(g[("e", 1)][ok].sum() / g[("n", 1)][ok].sum()),
                      rate_base_hit=float(g[("e", 0)][ok].sum() / g[("n", 0)][ok].sum()) if ok.any() else None)


def contrast_set(storms, tag):
    out = {}
    q1 = A.run("height", "H", storms, log=f"{tag} Q1 ")
    q2 = A.run("species", "SB", storms, log=f"{tag} Q2 ")
    for key, kind, c, real in (("Q1", "height", "H", q1), ("Q2", "species", "SB", q2)):
        if "weights" in real:
            pl = A.run(kind, c, real["storms"], mode="placebo", nboot=0, check_elig=False, log=f"{tag} K1 ")["_est"]
            lp = A.pooled_point(pl, real["weights"])
            real["K1"] = dict(placebo_OR=float(np.exp(lp)), by_storm={s: float(np.exp(v)) for s, v in pl.items()},
                              void=bool(np.sign(lp) == np.sign(np.log(real["OR"])) and abs(lp) >= 0.5 * abs(np.log(real["OR"]))))
    if "weights" in q2:
        nx = A.run("species", "SB", q2["storms"], mode="next", nboot=0, check_elig=False, log=f"{tag} K7 ")["_est"]
        q2["K7"] = {s: dict(OR_D=float(np.exp(q2["_est"][s])), OR_D1=float(np.exp(nx.get(s, np.nan))),
                            flagged=bool(nx.get(s, -np.inf) > q2["_est"][s])) for s in q2["storms"]}
        top = max(q2["weights"], key=q2["weights"].get)
        rest = [s for s in q2["storms"] if s != top]
        if rest:
            pt, lo, hi, _ = A.pool({s: q2["_est"][s] for s in rest}, {s: q2["_bs"][s] for s in rest})
            q2["leave_out"] = dict(storm=top, weight=q2["weights"][top], OR=float(np.exp(pt)),
                                   ci=[float(np.exp(lo)), float(np.exp(hi))])
    out["Q1"], out["Q2"] = q1, q2
    if q1.get("storms"):
        q3 = A.run("height", "H", q1["storms"], cov=True, check_elig=False, log=f"{tag} Q3 ")
        if "OR" in q3 and "OR" in q1:
            q3["kept_share"] = float(np.log(q3["OR"]) / np.log(q1["OR"]))
        out["Q3"] = q3
    return {k: A.clean(v) for k, v in out.items()}


def main():
    storms = [s for s in R4 if A.load("height", s) is not None]
    k2 = json.load(open(DER / "k2_r4.json"))
    R = {"note": "post hoc, not pre-registered", "nboot": NBOOT}
    for floor in (0.02, 0.05):
        tag = f"floor{int(floor * 100)}"
        sel = {}
        for s in storms:
            keys, info = hit_patches(s, floor)
            sel[s] = info
            if len(keys):
                A.FILTER[s] = keys
            print(tag, s, info, flush=True)
        use = [s for s in storms if sel[s]["patches_hit"] >= 30]
        res = dict(selection=sel, storms=use)
        res["all"] = contrast_set(use, tag)
        k2p = [s for s in use if k2.get(s, {}).get("pass_")]
        res["height_K2_pass_only"] = A.clean(A.run("height", "H", k2p, log=f"{tag} K2pass ")) if k2p else {}
        R[tag] = res
        json.dump(R, open(DER / "results_r4_posthoc.json", "w"), indent=1, default=float)
        A.FILTER.clear()
        if os.environ.get("ONLY_FLOOR2"):
            break
    print(json.dumps({k: {kk: (vv.get("OR"), vv.get("ci"), vv.get("final")) for kk, vv in v["all"].items()}
                      for k, v in R.items() if k.startswith("floor")}, indent=1, default=float))


if __name__ == "__main__":
    main()
