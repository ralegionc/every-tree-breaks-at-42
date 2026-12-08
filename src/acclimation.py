"""Exploratory (not pre-registered): do forests break at a gust relative to their own wind climate?
Compares one common fragility curve across storms on absolute gust vs on gust / local mean winter
maximum. Both use raw ERA5 for the ratio so the station calibration cancels.
Run: python src/acclimation.py -> data/derived/acclimation.json, figures/acclimation.png
"""
import os
import sys
import json
import numpy as np
import pandas as pd
import xarray as xr
import statsmodels.api as sm
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(__file__))
os.environ.setdefault("NBOOT", "0")
from config import RAW, DER, FIG, MAIN, SYSTEMATIC  # noqa: E402
import analysis as A  # noqa: E402
import figures as F  # noqa: E402

RNG = np.random.default_rng(11)


def with_clim(storm, outcome):
    d = A.load(storm, outcome, calibrated=True)
    clim = xr.open_dataset(RAW / "era5" / "clim.nc")["winter_max_mean"]
    d["G_clim"] = clim.sel(longitude=xr.DataArray(d.lon.values), latitude=xr.DataArray(d.lat.values),
                           method="nearest").values
    d["R"] = d.G_storm / d.G_clim     # raw / raw
    return d


def common_fit(D, x):
    X = sm.add_constant(D[[x]].values)
    r = A.glm(D.y.values, X, D.w.values)
    return 1 - r.deviance / r.null_deviance, r.params


def per_storm_u50(D, x):
    out = {}
    for s, d in D.groupby("storm"):
        X = sm.add_constant(d[[x]].values)
        r = A.glm(d.y.values, X, d.w.values)
        a, b = r.params
        out[s] = float(-a / b) if b > 0 else np.nan
    return out


def run(outcome, storms):
    D = pd.concat([with_clim(s, outcome) for s in storms if (DER / f"cells_{s}.parquet").exists()],
                  ignore_index=True)
    D = D[np.isfinite(D.R)]
    # storms that lost >= 10 % of forest somewhere and whose own curve rises with gust
    ok = []
    for st, d in D.groupby("storm"):
        if d.y.max() >= 0.10 and len(d) >= 10 and A.fit_u50(d)["b"] > 0:
            ok.append(st)
    D = D[D.storm.isin(ok)]
    de_abs, p_abs = common_fit(D, "G")
    de_rel, p_rel = common_fit(D, "R")
    # block bootstrap of the difference, blocks within storm
    groups = [g for _, g in D.groupby(["storm", "block"])]
    diffs = []
    for _ in range(500):
        pick = RNG.integers(0, len(groups), len(groups))
        d = pd.concat([groups[i] for i in pick], ignore_index=True)
        try:
            diffs.append(common_fit(d, "R")[0] - common_fit(d, "G")[0])
        except Exception:
            pass
    diffs = np.array(diffs)
    u_abs = per_storm_u50(D, "G")
    u_rel = per_storm_u50(D, "R")
    cv = lambda v: float(np.nanstd(list(v.values())) / np.nanmean(list(v.values())))
    return D, dict(outcome=outcome, storms=sorted(D.storm.unique()), n=len(D),
                   dev_expl_absolute=de_abs, dev_expl_relative=de_rel,
                   diff_ci=[float(np.percentile(diffs, 2.5)), float(np.percentile(diffs, 97.5))],
                   U50_abs=u_abs, U50_rel=u_rel, cv_abs=cv(u_abs), cv_rel=cv(u_rel),
                   relative_U50_common=float(-p_rel[0] / p_rel[1]),
                   corr_damage_clim=float(np.corrcoef(D.y, D.G_clim)[0, 1]))


def figure(D, res):
    fig, axes = plt.subplots(1, 2, figsize=(13, 5.6), sharey=True)
    for ax, x, lab in ((axes[0], "G", "storm peak gust (m/s)"),
                       (axes[1], "R", "storm peak gust / local mean winter maximum")):
        for s, d in D.groupby("storm"):
            c = F.STORM_COL.get(s, F.FG)
            ax.scatter(d[x], d.y, s=np.sqrt(d.w) * 2, color=c, alpha=0.35, lw=0, label=s)
        X = sm.add_constant(D[[x]].values)
        r = A.glm(D.y.values, X, D.w.values)
        g = np.linspace(D[x].min(), D[x].max(), 100)
        F.glow(ax, g, F.logistic(g, *r.params), F.FG, lw=1.6)
        de = res["dev_expl_absolute" if x == "G" else "dev_expl_relative"]
        ax.text(0.03, 0.95, f"one curve for all storms\nexplains {100 * de:.0f}% of deviance",
                transform=ax.transAxes, color=F.FG, va="top", fontsize=10)
        ax.set_xlabel(lab)
        ax.grid(color=F.GRID, lw=0.6)
        for sp in ax.spines.values():
            sp.set_visible(False)
    axes[0].set_ylabel("share of forest lost (Hansen)" if res["outcome"] == "D_H" else "share damaged (FORWIND)")
    axes[1].legend(frameon=False, fontsize=8.5, loc="upper left", bbox_to_anchor=(0.02, 0.82), labelcolor=F.FG)
    fig.suptitle("Exploratory: is the breaking gust absolute, or relative to the local wind climate?",
                 x=0.01, ha="left", fontsize=14, color=F.FG)
    fig.tight_layout()
    fig.savefig(FIG / f"acclimation_{res['outcome']}.png", dpi=200)
    plt.close(fig)


def main():
    out = {}
    for oc, storms in (("D_H", MAIN), ("D_F", SYSTEMATIC)):
        D, r = run(oc, storms)
        out[oc] = r
        figure(D, r)
        print(json.dumps(r, indent=1, default=float))
    json.dump(out, open(DER / "acclimation.json", "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
