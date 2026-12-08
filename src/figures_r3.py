"""Round 3 figures. Run: R3_MODE=posthoc python src/figures_r3.py
"""
import os
import sys
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(__file__))
os.environ.setdefault("NBOOT", "0")
os.environ["R3_MODE"] = "posthoc"
from config import DER, FIG  # noqa: E402
import analysis_r3 as A  # noqa: E402
from figures import BG, FG, MUTED, GRID, STORM_COL, glow  # noqa: E402

TITLE = ("Same patch, same storm: stands under 15 m were spared in four of five storms.\n"
         "Above 19 m the odds of loss kept climbing in four storms, but fell in Klaus")
LABEL_DY = {"Tatra": 0.85}


def fig_forest():
    reg = json.load(open(DER / "results_r3.json"))
    ph = json.load(open(DER / "results_r3_posthoc.json"))
    fig, axes = plt.subplots(1, 2, figsize=(14, 6.6), sharey=False)
    panels = (("P1", "Taller stands: odds of loss per doubling of height"),
              ("P2_SB", "Spruce vs broadleaf: odds of loss"))
    for ax, (key, title) in zip(axes, panels):
        ax.axvspan(0.8, 1.25, color="#ffffff", alpha=0.06, lw=0)
        ax.axvline(1, color=MUTED, lw=0.8)
        ax.axvline(1.5, color=FG, lw=0.9, ls=(0, (4, 4)), alpha=0.6)
        storms = [s for s in ph[key]["storms"]]
        rows = storms + ["pooled"]
        for i, s in enumerate(rows):
            y = len(rows) - 1 - i
            if s == "pooled":
                lo, hi = ph[key]["ci"]
                pt = ph[key]["OR"]
                ax.fill([lo, pt, hi, pt], [y, y + 0.22, y, y - 0.22], color=FG, zorder=4)
                rpt = reg[key]["OR"]
                ax.plot(rpt, y + 0.32, marker="v", ms=7, color=MUTED, mfc="none", zorder=4)
                continue
            c = STORM_COL[s]
            r = ph[key]["per_storm"][s]
            ax.plot(r["ci"], [y, y], color=c, lw=2.2, solid_capstyle="round")
            ax.plot(r["OR"], y, "o", color=c, ms=8, zorder=5)
            pl = ph["K1"][key]["placebo_by_storm"].get(s)
            if pl is not None:
                ax.plot(pl, y - 0.25, "x", color=MUTED, ms=7, mew=1.6)
            rr = reg[key]["per_storm"].get(s, {})
            if rr.get("entered"):
                ax.plot(rr["OR"], y + 0.25, marker="v", ms=6, color=c, mfc="none", alpha=0.7)
        ax.set_yticks(range(len(rows)))
        ax.set_yticklabels(list(reversed(rows)), color=FG)
        ax.set_xscale("log")
        ax.set_xticks([0.5, 0.8, 1, 1.25, 1.5, 2, 3, 5, 8, 12])
        ax.set_xticklabels(["0.5", "0.8", "1", "1.25", "1.5", "2", "3", "5", "8", "12"])
        ax.set_xlim(0.45, 13)
        ax.grid(axis="x", color=GRID, lw=0.6)
        ax.set_title(title, color=FG, fontsize=12, loc="left")
        ax.text(0.81, len(rows) - 0.45, "Virot:\nno difference", color=FG, fontsize=8.5, va="top")
        ax.text(1.53, len(rows) - 0.45, "forestry", color=FG, fontsize=8.5, va="top")
    axes[0].set_xlabel("odds ratio, storm year vs calm years, same 5 km patch")
    axes[1].set_xlabel("odds ratio, storm year vs calm years, same 5 km patch")
    fig.suptitle("Same storm, same place, different trees: tall stands and spruce lost more, in every storm",
                 color=FG, fontsize=14, x=0.01, ha="left")
    fig.text(0.01, 0.005, "Dots and bars: post-hoc estimates with 95 % CI (years after the stand map only). "
             "x: calm-year placebo. Hollow triangles: registered estimates, inflated by the map-year artefact.",
             color=MUTED, fontsize=8.5)
    fig.tight_layout(rect=(0, 0.03, 1, 0.95))
    fig.savefig(FIG / "r3_within_patch.png", dpi=200)
    plt.close(fig)


def or_by_height(storm, ref=4):
    """Within-patch DiD odds ratio of each height bin against the 14-16 m bin (fixed-effects logit, bin dummies)."""
    t = A.table("height", storm)
    nD = t[t.post == 1].groupby("cls").n.sum()
    bins = [c for c in sorted(t.cls.unique()) if c != ref and nD.get(c, 0) >= 2000]
    t = t[t.cls.isin(bins + [ref])]
    post = t.post.values.astype(float)
    cols = []
    for c in bins:
        ind = (t.cls.values == c).astype(float)
        cols += [ind, ind * post]
    X = np.column_stack(cols)
    g = (t.patch.values * 2 + t.post.values).astype(np.int64)
    th = A.fe_logit(X, t.n.values.astype(float), t.e.values.astype(float), g)
    gam = dict(zip(bins, th[1::2]))
    gam[ref] = 0.0
    ks = sorted(gam)
    return A.HMID[ks], np.exp([gam[k] for k in ks])


def fig_height_profile():
    ph = json.load(open(DER / "results_r3_posthoc.json"))
    fig, ax = plt.subplots(figsize=(10.5, 6.6))
    ax.axhline(1, color=FG, lw=1, ls=(0, (4, 4)), alpha=0.7)
    ax.text(6.2, 1.06, "Virot: every height loses alike", color=FG, fontsize=9.5)
    for s in ph["P1"]["storms"]:
        h, v = or_by_height(s)
        glow(ax, h, v, STORM_COL[s], lw=2)
        ax.text(h[-1] + 0.3, v[-1] * LABEL_DY.get(s, 1.0), s, color=STORM_COL[s], fontsize=10, va="center")
    ax.set_yscale("log")
    ax.set_yticks([0.25, 0.5, 1, 2, 4, 8])
    ax.set_yticklabels(["0.25", "0.5", "1", "2", "4", "8"])
    ax.set_xlabel("pre-storm canopy height (m, GLCLU, 2 m bins)")
    ax.set_ylabel("odds of storm-year loss vs 14-16 m stands, same patch")
    ax.set_xlim(5.5, 30.5)
    ax.grid(color=GRID, lw=0.6)
    ax.set_title(TITLE,
                 color=FG, fontsize=12.5, loc="left")
    fig.tight_layout()
    fig.savefig(FIG / "r3_height_profile.png", dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    fig_forest()
    fig_height_profile()
