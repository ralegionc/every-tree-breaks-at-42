"""Round 2 figures. Run: python src/figures_r2.py
"""
import os
import sys
import json
import numpy as np
import pandas as pd
import geopandas as gpd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.colors import Normalize
from shapely.geometry import Point

sys.path.insert(0, os.path.dirname(__file__))
os.environ.setdefault("NBOOT", "0")
from config import DER, FIG, MAIN  # noqa: E402
from cells import storm_polys  # noqa: E402
import analysis_r2 as A  # noqa: E402
from figures import BG, FG, MUTED, GRID, EMBER, STORM_COL, glow  # noqa: E402

HALO = [pe.withStroke(linewidth=3, foreground=BG)]


def fig_klaus_stations():
    d = A.load("D_F")
    k = d[d.storm == "Klaus"].copy()
    allk = pd.read_csv(DER / "station_damage.csv", dtype={"station": str})
    allk = allk[(allk.storm == "Klaus")]
    polys = storm_polys("Klaus").to_crs(4326)
    box = (-1.75, 43.55, 0.75, 45.2)
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(15, 7.6), gridspec_kw=dict(width_ratios=[1.05, 1]))
    # map
    p = polys.cx[box[0]:box[2], box[1]:box[3]]
    p.plot(ax=ax, column="dd", cmap=EMBER, vmin=0, vmax=1, lw=0)
    gn = Normalize(26, 44)
    cm = plt.get_cmap("cool")
    for r in allk.itertuples():
        if not (box[0] <= r.lon <= box[2] and box[1] <= r.lat <= box[3]):
            continue
        used = r.station in set(k.station)
        circ = gpd.GeoSeries([Point(r.lon, r.lat)], crs=4326).to_crs(3035).buffer(5000).to_crs(4326)
        circ.boundary.plot(ax=ax, color=cm(gn(r.gust)), lw=1.6 if used else 0.8, alpha=1 if used else 0.5,
                           ls="-" if used else ":")
        ax.scatter(r.lon, r.lat, s=14, color=cm(gn(r.gust)), zorder=5)
        if r.network == "gsod" and str(r.name).startswith("MERIGNAC"):
            continue   # same airport as Bordeaux-Merignac, 2 km apart: one label
        lab = f"{r.gust:.0f} m/s" + (f"\n{100 * r.D_F_5:.0f}% down" if used and np.isfinite(r.D_F_5) else "")
        ax.text(r.lon + 0.07, r.lat + 0.02, lab, fontsize=8.5, color=FG, path_effects=HALO, zorder=6)
    ax.set_xlim(box[0], box[2]); ax.set_ylim(box[1], box[3])
    ax.set_aspect(1 / np.cos(np.radians(44.4)))
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values():
        s.set_color(GRID)
    ax.set_title("Klaus, 24 Jan 2009: the anemometers that logged the most wind\nsat beside the forest that lost the least",
                 color=FG, fontsize=12.5, loc="left")
    ax.text(0.0, -0.015, "FORWIND damaged share (glow), 5 km circles coloured by the station's peak gust.\n"
            "Dotted: less than half the circle inside the FORWIND domain. Bordeaux-Merignac has two\n"
            "anemometers 2 km apart (both kept). Sabres, mid-Landes, has no value for 24 Jan 2009.",
            transform=ax.transAxes, fontsize=8.5, color=MUTED, va="top")
    # scatter
    bx.axvline(42, color=FG, lw=1, ls=(0, (4, 4)), alpha=0.7)
    g = np.linspace(20, 55, 300)
    bx.plot(g, 1 / (1 + np.exp(-(g - 42) / 3)), color=MUTED, lw=1.2, ls="--")
    bx.text(46.2, 0.83, "if trees broke\nat 42 m/s", color=MUTED, fontsize=9.5)
    bx.scatter(k.G, k.y, s=k.w * 6, color=STORM_COL["Klaus"], alpha=0.85, edgecolor=BG, lw=0.8, zorder=4)
    OFF = {"MERIGNAC, FR": (0.35, -0.035), "BORDEAUX-MERIGNAC": (0.35, -0.03), "CAZATS": (-2.6, 0.012),
           "BISCARROSSE": (0.35, 0.015)}
    for r in k.itertuples():
        dx, dy = OFF.get(r.name, (0.35, 0.012))
        bx.text(r.G + dx, r.y + dy, r.name.title(), fontsize=8.5, color=FG, path_effects=HALO)
    bx.set_xlim(26, 52); bx.set_ylim(-0.02, 1.0)
    bx.set_xlabel("station peak gust, 24 Jan 2009 (m/s)")
    bx.set_ylabel("share of forest within 5 km damaged (FORWIND)")
    bx.grid(color=GRID, lw=0.6)
    bx.set_title("R1: no rising curve, so no U50 (slope below zero)", color=FG, fontsize=12.5, loc="left")
    fig.tight_layout()
    fig.savefig(FIG / "r2_klaus_stations.png", dpi=200, bbox_inches="tight", pad_inches=0.3)
    plt.close(fig)


def fig_station_fragility():
    R = json.load(open(DER / "results_r2.json"))
    k3 = json.load(open(DER / "k3_r2.json"))
    d = A.load("D_H")
    d = d[d.storm.isin(MAIN)]
    other = d[~d.storm.isin(A.eligible(d))]
    d = d[d.storm.isin(A.eligible(d))]
    m = A.model_b(d)
    fig, ax = plt.subplots(figsize=(11, 7))
    ax.axvspan(36, 48, color="#ffffff", alpha=0.035, lw=0)
    ax.axvline(42, color=FG, lw=1, ls=(0, (4, 4)), alpha=0.7)
    g = np.linspace(10, 60, 400)
    ax.plot(g, 1 / (1 + np.exp(-(g - 42) / 3)), color=MUTED, lw=1.3, ls="--")
    ax.text(46, 0.36, f"what a 42 m/s law looks like\n(K3: recovered in {100 * k3['U50_within_2']:.0f}% of 200\n"
            "plants on these same stations)", color=MUTED, fontsize=9.5)
    ax.scatter(other.G, other.y, s=other.w * 1.5, color=MUTED, alpha=0.35, lw=0, label="other storms (not eligible)")
    for s, x in d.groupby("storm"):
        c = STORM_COL[s]
        ax.scatter(x.G, x.y, s=x.w * 1.5, color=c, alpha=0.75, lw=0)
        a = m["params"][f"c_{s}"]
        glow(ax, g, 1 / (1 + np.exp(-(a + m["b"] * g))), c, lw=1.8)
        ax.plot([], [], color=c, lw=2, label=f"{s}: U50 {m['U50'][s]:.0f} m/s")
    ax.set_xlim(10, 60); ax.set_ylim(-0.01, 0.75)
    ax.set_xlabel("station peak gust (m/s)")
    ax.set_ylabel("Hansen excess forest loss within 5 km")
    ax.grid(color=GRID, lw=0.6)
    leg = ax.legend(loc="upper left", frameon=False, fontsize=9.5)
    for t in leg.get_texts():
        t.set_color(FG)
    ax.set_title(f"Station scale: damage barely rises with measured gust. Common scale {m['scale']:.0f} m/s, "
                 f"thresholds {min(m['U50'].values()):.0f} to {max(m['U50'].values()):.0f} m/s", color=FG, fontsize=12.5, loc="left")
    ax.text(46, 0.30, f"{len(d)} station-storms, dot size = forest\nin the circle. Gust explains "
            f"{100 * R['K1']['D_H']['real']:.0f}% of the\ndeviance (calm-year placebo: "
            f"{100 * R['K1']['D_H']['placebo']:.1f}%).", fontsize=8.5, color=MUTED, va="top")
    fig.tight_layout()
    fig.savefig(FIG / "r2_station_fragility.png", dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    fig_klaus_stations()
    fig_station_fragility()
