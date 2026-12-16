"""Round 4 figures. Run: python src/figures_r4.py
  r4_why_untestable.png  registered K4 (storm visible in its gust domain) and K2 (height legend) by storm
  r4_hit_patches.png     post-hoc contrasts on the patches each storm visibly hit, with placebos
  r4_klaus_pine.png      Part B: Klaus height profile inside pure maritime pine vs all stands (round 3)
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
from config import DER, FIG  # noqa: E402
from figures import FG, MUTED, GRID, glow  # noqa: E402
from r4_config import R4  # noqa: E402

COL = {"Per": "#60a5fa", "Paula": "#22d3ee", "Emma": "#a78bfa", "Dagmar": "#94a3b8", "Ivar": "#cbd5e1",
       "Herwart": "#f472b6", "Burglind": "#fb7185", "Alfrida": "#34d399", "Sabine": "#facc15", "Eunice": "#f59e0b"}
ORDER = list(R4)


def fig_untestable():
    R = json.load(open(DER / "results_r4.json"))
    k2 = R["K2"]
    fig, axes = plt.subplots(1, 2, figsize=(14, 6.2))
    ax = axes[0]
    y = np.arange(len(ORDER))[::-1]
    ratios = [R["K4"][s]["ratio"] for s in ORDER]
    ax.barh(y, ratios, color=[COL[s] if r >= 2 else "#3a414c" for s, r in zip(ORDER, ratios)], height=0.62)
    ax.axvline(2, color=FG, ls=(0, (4, 4)), lw=1)
    ax.axvline(1, color=MUTED, lw=0.8)
    ax.text(2.04, len(ORDER) - 0.6, "needed: 2x", color=FG, fontsize=9)
    for yy, r in zip(y, ratios):
        ax.text(r + 0.04, yy, f"{r:.2f}", va="center", color=FG, fontsize=9)
    ax.set_yticks(y)
    ax.set_yticklabels(ORDER, color=FG)
    ax.set_xlim(0, 2.6)
    ax.set_xlabel("loss rate in the damage year / calm-year rate, whole gust domain")
    ax.set_title("K4: one storm in ten stands out of its own domain", color=FG, fontsize=12, loc="left")
    ax.grid(axis="x", color=GRID, lw=0.6)
    ax = axes[1]
    for i, s in enumerate(ORDER):
        yy = y[i]
        for key, mk, lab in (("GEDI_below_52N", "o", "GEDI, south of 52 N"), ("ETH_above_52N", "s", "ETH, north of 52 N")):
            v = k2.get(s, {}).get(key)
            if v and v.get("validated"):
                ax.plot(v["spearman"], yy, mk, color=COL[s], ms=9, mfc=COL[s] if mk == "o" else "none", mew=2)
        if "spearman" in k2.get(s, {}):
            ok = k2[s]["pass_"]
            ax.text(0.98, yy, "pass" if ok else "fail", color=FG if ok else MUTED, va="center", ha="right", fontsize=9,
                    transform=ax.get_yaxis_transform())
    ax.axvline(0.5, color=FG, ls=(0, (4, 4)), lw=1)
    ax.plot([], [], "o", color=FG, label="GEDI-Landsat 2019, south of 52 N")
    ax.plot([], [], "s", color=FG, mfc="none", mew=2, label="ETH 2020, north of 52 N")
    ax.legend(loc="lower left", frameon=False, fontsize=9, labelcolor=FG)
    ax.set_yticks(y)
    ax.set_yticklabels(ORDER, color=FG)
    ax.set_xlim(0, 1)
    ax.set_xlabel("Spearman correlation, GLCLU pre-storm height vs reference, stable forest")
    ax.set_title("K2: the height map checks out against GEDI, not against ETH", color=FG, fontsize=12, loc="left")
    ax.grid(axis="x", color=GRID, lw=0.6)
    fig.suptitle("Round 4's registered test could not run: the storms vanished in their own gust domains",
                 color=FG, fontsize=14, x=0.01, ha="left")
    fig.text(0.01, 0.005, "Domains: land where ERA5 gusts reached 25 m/s. Most of that forest was not damaged, so "
             "the storm year barely differs from calm years. Herwart then fails K2, so no storm is left for the "
             "height test.", color=MUTED, fontsize=8.5)
    fig.tight_layout(rect=(0, 0.03, 1, 0.95))
    fig.savefig(FIG / "r4_why_untestable.png", dpi=200)
    plt.close(fig)


def fig_hit():
    P = json.load(open(DER / "results_r4_posthoc.json"))["floor2"]["all"]
    fig, axes = plt.subplots(1, 2, figsize=(14, 6.4))
    for ax, key, title, r3 in ((axes[0], "Q1", "Taller stands: odds of loss per doubling of height", 2.05),
                               (axes[1], "Q2", "Spruce vs broadleaf: odds of loss", 1.72)):
        res = P[key]
        storms = res["storms"]
        rows = storms + (["pooled"] if "OR" in res else [])
        ax.axvspan(0.8, 1.25, color="#ffffff", alpha=0.06, lw=0)
        ax.axvline(1, color=MUTED, lw=0.8)
        ax.axvline(r3, color=FG, lw=1, ls=(0, (2, 3)), alpha=0.7)
        ax.text(r3 * 1.03, len(rows) - 0.45, "round 3\n(post hoc)", color=FG, fontsize=8.5, va="top")
        for i, s in enumerate(rows):
            yy = len(rows) - 1 - i
            if s == "pooled":
                lo, hi = res["ci"]
                pt = res["OR"]
                ax.fill([lo, pt, hi, pt], [yy, yy + 0.22, yy, yy - 0.22], color=FG, zorder=4)
                if "K1" in res:
                    ax.plot(res["K1"]["placebo_OR"], yy - 0.3, "x", color=MUTED, ms=8, mew=1.8)
                continue
            r = res["per_storm"][s]
            c = COL[s]
            lo, hi = r["ci"]
            ax.plot([max(lo, 0.2), min(hi, 30)], [yy, yy], color=c, lw=2.2, solid_capstyle="round")
            ax.plot(min(r["OR"], 30), yy, "o", color=c, ms=8, zorder=5)
            pl = res.get("K1", {}).get("by_storm", {}).get(s)
            if pl is not None:
                ax.plot(pl, yy - 0.25, "x", color=MUTED, ms=7, mew=1.6)
        ax.set_yticks(range(len(rows)))
        ax.set_yticklabels(list(reversed(rows)), color=FG)
        ax.set_xscale("log")
        ticks = [0.25, 0.5, 0.8, 1, 1.25, 2, 4, 8, 16, 30]
        ax.set_xticks(ticks)
        ax.set_xticklabels([f"{t:g}" for t in ticks])
        ax.set_xlim(0.2, 32)
        ax.grid(axis="x", color=GRID, lw=0.6)
        ax.set_title(title, color=FG, fontsize=12, loc="left")
        ax.set_xlabel("odds ratio, storm year vs calm years, same 5 km patch")
    fig.suptitle("Post hoc, on the patches each storm visibly hit: no consistent height or spruce effect",
                 color=FG, fontsize=14, x=0.01, ha="left")
    fig.text(0.01, 0.005, "Not pre-registered. Patches kept where the storm-year loss was at least twice the calm-year "
             "rate and at least 2 %. Dots and bars: estimate and 95 % CI. x: placebo year (no storm).",
             color=MUTED, fontsize=8.5)
    fig.tight_layout(rect=(0, 0.03, 1, 0.95))
    fig.savefig(FIG / "r4_hit_patches.png", dpi=200)
    plt.close(fig)


def fig_klaus():
    B = json.load(open(DER / "results_r4b.json"))
    os.environ["R3_MODE"] = "posthoc"
    import importlib
    import analysis_r3
    importlib.reload(analysis_r3)
    import figures_r3
    importlib.reload(figures_r3)
    h3, v3 = figures_r3.or_by_height("Klaus")
    prof = B["Q5"]["OR_by_height_vs_15m"]
    h5 = np.array([float(k) for k in prof])
    v5 = np.array(list(prof.values()))
    o = np.argsort(h5)
    fig, ax = plt.subplots(figsize=(10.5, 6.6))
    ax.axhline(1, color=FG, lw=1, ls=(0, (4, 4)), alpha=0.7)
    glow(ax, h3, v3, MUTED, lw=1.8)
    ax.text(h3[-1] + 0.3, v3[-1], "all stands\n(round 3)", color=MUTED, fontsize=9.5, va="center")
    glow(ax, h5[o], v5[o], "#f59e0b", lw=2.4)
    ax.text(h5[o][-1] + 0.3, v5[o][-1], "pure maritime\npine only", color="#f59e0b", fontsize=10, va="center")
    q4 = B["Q4"]
    ax.text(6.2, 3.2, f"Pine vs broadleaf, same patch (Q4): odds ratio {q4['OR']:.2f} "
            f"({q4['ci'][0]:.2f}-{q4['ci'][1]:.2f})", color=FG, fontsize=10)
    ax.set_yscale("log")
    ax.set_yticks([0.25, 0.5, 1, 2, 4])
    ax.set_yticklabels(["0.25", "0.5", "1", "2", "4"])
    ax.set_ylim(0.2, 4.5)
    ax.set_xlim(5.5, 31)
    ax.set_xlabel("pre-storm canopy height (m, GLCLU 2005, 2 m bins)")
    ax.set_ylabel("odds of 2009 loss vs 14-16 m stands, same patch")
    ax.grid(color=GRID, lw=0.6)
    ax.set_title("Klaus, Landes: the drop in loss above 17 m is there inside pure pine too,\n"
                 "so it is not an artefact of mixing pine with broadleaf", color=FG, fontsize=12.5, loc="left")
    fig.tight_layout()
    fig.savefig(FIG / "r4_klaus_pine.png", dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    fig_untestable()
    fig_klaus()
    if (DER / "results_r4_posthoc.json").exists():
        fig_hit()
