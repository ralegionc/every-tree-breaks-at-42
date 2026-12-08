"""All figures. Run: python src/figures.py
Dark poster style: near-black ground, glowing damage, thin gust isolines.
"""
import os
import sys
import json
import numpy as np
import pandas as pd
import geopandas as gpd
import xarray as xr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import matplotlib.patheffects as pe

sys.path.insert(0, os.path.dirname(__file__))
from config import RAW, DER, FIG, STORMS, MAIN, FORWIND  # noqa: E402
import analysis as A  # noqa: E402

BG = "#07090d"
FG = "#e8e6df"
MUTED = "#8a8f98"
GRID = "#1c2129"
EMBER = LinearSegmentedColormap.from_list("ember", ["#1a0d05", "#6b1d0c", "#c2410c", "#f59e0b", "#fde68a", "#fffbeb"])
STORM_COL = {"Klaus": "#f59e0b", "Gudrun": "#60a5fa", "Kyrill": "#a78bfa", "Vaia": "#34d399",
             "Friederike": "#f472b6", "Xavier": "#94a3b8", "Xynthia": "#fb7185", "Tatra": "#22d3ee",
             "Darwin": "#facc15"}
plt.rcParams.update({"font.family": "DejaVu Sans", "text.color": FG, "axes.labelcolor": FG,
                     "xtick.color": MUTED, "ytick.color": MUTED, "axes.edgecolor": GRID,
                     "figure.facecolor": BG, "axes.facecolor": BG, "savefig.facecolor": BG})


def glow(ax, x, y, color, lw=2.2):
    for w, a in ((lw * 5, 0.06), (lw * 3, 0.12), (lw * 1.8, 0.25)):
        ax.plot(x, y, color=color, lw=w, alpha=a, solid_capstyle="round")
    ax.plot(x, y, color=color, lw=lw)


def logistic(g, a, b):
    return 1 / (1 + np.exp(-(a + b * g)))


def fig_fragility(outcome="D_H"):
    """Hero 1: every storm's fragility curve against calibrated gust, Virot's 42 m/s line."""
    U = pd.read_csv(DER / "u50.csv")
    fig, ax = plt.subplots(figsize=(11, 7.2))
    ax.axvspan(36, 48, color="#ffffff", alpha=0.035, lw=0)
    ax.axvline(42, color=FG, lw=1, ls=(0, (4, 4)), alpha=0.7)
    ax.text(42.3, 0.93, "Virot et al. 2016:\nhalf the trees down at 42 m/s", color=FG, fontsize=10, va="top")
    ax.axhline(0.5, color=MUTED, lw=0.6, alpha=0.5)
    labels, flat = [], []
    for s in MAIN:
        p = DER / f"cells_{s}.parquet"
        if not p.exists():
            continue
        d = A.load(s, outcome)
        if len(d) < 10 or d.y.max() <= 0:
            continue
        f = A.fit_u50(d)
        if d.y.max() < 0.05 or f["b"] <= 0:   # storms that barely touched the forest
            ax.scatter(d.G, d.y, s=np.sqrt(d.w) * 1.5, color=MUTED, alpha=0.18, lw=0)
            flat.append(s)
            continue
        c = STORM_COL.get(s, FG)
        ax.scatter(d.G, d.y, s=np.sqrt(d.w) * 2.2, color=c, alpha=0.30, lw=0)
        g = np.linspace(d.G.min(), d.G.max(), 100)
        glow(ax, g, logistic(g, f["a"], f["b"]), c)
        gx = np.linspace(d.G.max(), 60, 60)
        ax.plot(gx, logistic(gx, f["a"], f["b"]), color=c, lw=1.1, ls=":", alpha=0.7)
        row = U[(U.storm == s) & (U.outcome == outcome) & (U.calibrated == True)]
        lab = f"{s}"
        if len(row) and np.isfinite(row.U50.iloc[0]):
            u = row.U50.iloc[0]
            lab += f"   U50 {u:.0f}" + (" (beyond data)" if row.extrapolated.iloc[0] else "")
        labels.append([g[-1] + 0.4, float(logistic(g[-1], f["a"], f["b"])), lab, c])
    # spread labels so they never overlap
    labels.sort(key=lambda r: r[1])
    for i in range(1, len(labels)):
        labels[i][1] = max(labels[i][1], labels[i - 1][1] + 0.035)
    for x, y, lab, c in labels:
        txt = ax.text(x, y, lab, color=c, fontsize=10, va="center")
        txt.set_path_effects([pe.withStroke(linewidth=3, foreground=BG)])
    if flat:
        ax.text(0.01, 0.95, "grey dots: " + ", ".join(flat) + "\n(almost no forest lost at any gust)",
                transform=ax.transAxes, color=MUTED, fontsize=9, va="top")
    ax.set_xlim(15, 60)
    ax.set_ylim(-0.02, 1)
    ax.set_xlabel("storm peak gust, station-calibrated ERA5 (m/s)")
    name = "forest lost, Hansen excess loss" if outcome == "D_H" else "forest damaged, FORWIND maps"
    ax.set_ylabel(f"share of {name}")
    ax.set_title("Does every tree break at 42 m/s?  One curve per storm", loc="left", fontsize=15, pad=14)
    ax.text(0, 1.01, "dots: 0.25 deg cells, sized by forest area.  solid: fitted range.  dotted: extrapolation.",
            transform=ax.transAxes, color=MUTED, fontsize=9)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.grid(color=GRID, lw=0.6)
    fig.tight_layout()
    fig.savefig(FIG / f"fragility_{outcome}.png", dpi=200)
    plt.close(fig)


def fig_klaus_map():
    """Hero 2: Klaus damage map, IGN damage degree glowing, ERA5 gust isolines."""
    g = gpd.read_file(FORWIND, engine="pyogrio")
    g = g[(g.StormName == "Klaus") & (g.Country == "FR")].copy()
    g["dd"] = g.Damage_deg.where(g.Damage_deg >= 0, np.nan).fillna(0.3)
    g = g.to_crs(2154)
    adm = gpd.read_file(RAW / "admin" / "ne_10m_admin_1_states_provinces.shp", engine="pyogrio")
    adm = adm[adm.iso_a2.isin(["FR", "ES"])].to_crs(2154)
    ds = xr.open_dataset(RAW / "era5" / "Klaus_storm.nc")
    k = pd.read_csv(DER / "calib.csv").set_index("storm").loc["Klaus", "k"]
    mx = ds.gust.max("time") * k
    from scipy.ndimage import zoom
    fig, ax = plt.subplots(figsize=(10, 10.5))
    adm.dissolve("iso_a2").plot(ax=ax, color="#0d1117", edgecolor="#2a313c", lw=0.6)
    g.plot(ax=ax, column="dd", cmap=EMBER, vmin=0, vmax=1, lw=0)
    # gust isolines: smooth the 0.25 deg field (cubic upsample x8) and draw in projected coords
    sub = mx.sel(longitude=slice(-3.5, 3), latitude=slice(47, 42))
    Z = zoom(sub.values, 8, order=3)
    lo = np.linspace(float(sub.longitude.min()), float(sub.longitude.max()), Z.shape[1])
    la = np.linspace(float(sub.latitude.max()), float(sub.latitude.min()), Z.shape[0])
    LON, LAT = np.meshgrid(lo, la)
    from pyproj import Transformer
    tr = Transformer.from_crs(4326, 2154, always_xy=True)
    X, Y = tr.transform(LON, LAT)
    levels = [30, 33, 36, 39]
    cs = ax.contour(X, Y, Z, levels=levels, colors=["#7d8da3"], linewidths=0.9, alpha=0.85)
    xmin, ymin, xmax, ymax = g.total_bounds
    ax.set_xlim(xmin - 45e3, xmax + 45e3)
    ax.set_ylim(ymin - 35e3, ymax + 35e3)
    # label each isoline at a point inside the frame
    x0, x1, y0, y1 = xmin - 45e3, xmax + 45e3, ymin - 35e3, ymax + 35e3
    for lev, segs in zip(cs.levels, cs.allsegs):
        best = None
        for seg in segs:
            inside = seg[(seg[:, 0] > x0 + 20e3) & (seg[:, 0] < x1 - 20e3) & (seg[:, 1] > y0 + 20e3) & (seg[:, 1] < y1 - 20e3)]
            if len(inside) > (0 if best is None else len(best)):
                best = inside
        if best is not None and len(best):
            px, py = best[len(best) // 2]
            t = ax.text(px, py, f"{lev:.0f} m/s", color=FG, fontsize=9, ha="center", va="center")
            t.set_path_effects([pe.withStroke(linewidth=3, foreground="#0d1117")])
    ax.set_axis_off()
    ax.set_title("Cyclone Klaus, 24 January 2009", loc="left", fontsize=17, pad=12)
    ax.text(0, 1.0, "share of each stand thrown (IGN, via FORWIND), with peak gust isolines (calibrated ERA5)",
            transform=ax.transAxes, color=MUTED, fontsize=9.5, va="bottom")
    sm = plt.cm.ScalarMappable(cmap=EMBER, norm=plt.Normalize(0, 1))
    cb = fig.colorbar(sm, ax=ax, fraction=0.03, pad=0.01, shrink=0.5)
    cb.set_label("share of stand damaged", color=FG)
    cb.outline.set_visible(False)
    fig.tight_layout()
    fig.savefig(FIG / "klaus_map.png", dpi=200, bbox_inches="tight", pad_inches=0.3)
    plt.close(fig)


def fig_u50():
    """U50 per storm with CI, the registered 36-48 band, both damage measures."""
    U = pd.read_csv(DER / "u50.csv")
    U = U[(U.calibrated == True) & U.storm.isin(MAIN)].copy()
    U["lo"] = U.U50_ci.apply(lambda s: json.loads(s.replace("nan", "NaN"))[0] if isinstance(s, str) else np.nan)
    U["hi"] = U.U50_ci.apply(lambda s: json.loads(s.replace("nan", "NaN"))[1] if isinstance(s, str) else np.nan)
    fig, ax = plt.subplots(figsize=(10, 5.5))
    ax.axvspan(36, 48, color="#ffffff", alpha=0.05, lw=0)
    ax.axvline(42, color=FG, lw=1, ls=(0, (4, 4)), alpha=0.7)
    order = [s for s in MAIN if s in set(U.storm) and np.isfinite(U[U.storm == s].U50).any()]
    for j, oc in enumerate(("D_F", "D_H")):
        for i, s in enumerate(order):
            r = U[(U.storm == s) & (U.outcome == oc)]
            if not len(r) or not np.isfinite(r.U50.iloc[0]):
                continue
            r = r.iloc[0]
            y = i + (j - 0.5) * 0.3
            c = STORM_COL.get(s, FG)
            mk = "o" if oc == "D_F" else "s"
            alpha = 1 if r.eligible else 0.35
            u = min(r.U50, 75)
            if np.isfinite(r.lo):
                ax.plot([max(r.lo, 15), min(r.hi, 75)], [y, y], color=c, lw=1.5, alpha=alpha)
            ax.scatter([u], [y], color=c, marker=mk, s=45, alpha=alpha, zorder=3,
                       edgecolor=BG)
            if r.extrapolated or r.U50 > 75:
                ax.annotate("", xy=(min(u + 3, 76), y), xytext=(u, y),
                            arrowprops=dict(arrowstyle="->", color=c, alpha=alpha))
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels(order)
    ax.set_xlim(15, 78)
    ax.set_xlabel("U50: gust at which half the forest in a cell is lost (m/s)")
    ax.set_title("Where would half the forest go?  Each storm's estimate", loc="left", fontsize=14, pad=26)
    ax.text(0, 1.01, "circle: FORWIND damage   square: Hansen loss   faded: not eligible for H2   arrow: beyond the gusts seen",
            transform=ax.transAxes, color=MUTED, fontsize=8.5)
    ax.text(42.3, -0.6, "42", color=FG, fontsize=9)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.grid(axis="x", color=GRID, lw=0.6)
    ax.invert_yaxis()
    fig.tight_layout()
    fig.savefig(FIG / "u50_by_storm.png", dpi=200)
    plt.close(fig)


def fig_tests():
    """Species and height effects against the two predictions."""
    R = json.load(open(DER / "results.json"))
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.6))
    for ax, term, lim, virot, forestry, xl in (
            (axes[0], "H3", (-60, 40), (-4, 4), (-60, -4), "spruce minus broadleaf U50 (m/s)"),
            (axes[1], "H4", (-1, 1), (-0.05, 1), (-1, 0), "elasticity of U50 with tree height")):
        ax.axvspan(*virot, color="#34d399", alpha=0.10, lw=0)
        ax.axvspan(*forestry, color="#f59e0b", alpha=0.10, lw=0)
        ax.text(np.mean(virot) if term == "H3" else 0.5, 1.6, "Virot zone", color="#34d399", ha="center", fontsize=9)
        ax.text(-32 if term == "H3" else -0.5, 1.6, "forestry zone", color="#f59e0b", ha="center", fontsize=9)
        if term == "H4":
            ax.axvline(0.125, color="#34d399", lw=1, ls=":")
        for i, oc in enumerate(("D_F", "D_H")):
            r = R.get(f"{term}_{oc}")
            if not r:
                continue
            lo, hi = r["ci"]
            ax.plot([lo, hi], [i, i], color=FG, lw=2)
            ax.scatter([r["estimate"]], [i], color=FG, s=50, zorder=3)
            ax.text(hi if np.isfinite(hi) else r["estimate"], i - 0.25,
                    f"  {r['estimate']:.2f}  ({r['verdict']})", color=MUTED, fontsize=9)
        ax.set_yticks([0, 1])
        ax.set_yticklabels(["FORWIND", "Hansen"])
        ax.set_ylim(-0.6, 1.9)
        ax.set_xlim(*lim)
        ax.set_xlabel(xl)
        ax.grid(axis="x", color=GRID, lw=0.6)
        for sp in ax.spines.values():
            sp.set_visible(False)
    axes[0].set_title("H3  Does species matter?", loc="left", fontsize=13)
    axes[1].set_title("H4  Does height matter?  (exploratory, K5 failed)", loc="left", fontsize=13)
    fig.tight_layout()
    fig.savefig(FIG / "species_height_tests.png", dpi=200)
    plt.close(fig)


def fig_placebo():
    """K1 for Klaus: the real storm gust and a calm day one year earlier both line up with damage."""
    real = A.load("Klaus", "D_F", gust="G_storm")
    plac = A.load("Klaus", "D_F", gust="G_placebo")
    R = json.load(open(DER / "results.json"))
    ratio = R["K1_placebo_dev_ratio"]["Klaus_D_F"]
    fig, axes = plt.subplots(1, 2, figsize=(12, 5), sharey=True)
    for ax, d, title, c in ((axes[0], real, "Klaus peak gust, 24 Jan 2009", "#f59e0b"),
                            (axes[1], plac, "same hours one year earlier (a calm day)", "#60a5fa")):
        f = A.fit_u50(d)
        ax.scatter(d.G, d.y, s=np.sqrt(d.w) * 3, color=c, alpha=0.55, lw=0)
        g = np.linspace(d.G.min(), d.G.max(), 100)
        glow(ax, g, logistic(g, f["a"], f["b"]), c)
        ax.set_title(title, loc="left", fontsize=12)
        ax.text(0.03, 0.95, f"deviance explained {100 * f['dev_expl']:.0f}%", transform=ax.transAxes,
                color=FG, va="top")
        ax.set_xlabel("gust in the cell (m/s, calibrated ERA5)")
        ax.grid(color=GRID, lw=0.6)
        for sp in ax.spines.values():
            sp.set_visible(False)
    axes[0].set_ylabel("share of forest damaged (FORWIND)")
    fig.suptitle(f"Placebo K1: a calm day predicts Klaus damage as well as the storm (ratio {ratio:.2f})",
                 x=0.01, ha="left", fontsize=14)
    fig.tight_layout()
    fig.savefig(FIG / "placebo_klaus.png", dpi=200)
    plt.close(fig)


def fig_europe():
    """Overview: every storm's damage polygons glowing on a dark Europe, peak gust shading."""
    g = gpd.read_file(FORWIND, engine="pyogrio")
    g = g[g.EventType == "Windstorm"].to_crs(3035)
    g["pt"] = g.representative_point()
    adm = gpd.read_file(RAW / "admin" / "ne_10m_admin_1_states_provinces.shp", engine="pyogrio")
    adm = adm.cx[-12:32, 34:66].to_crs(3035)
    fig, ax = plt.subplots(figsize=(11, 11))
    adm.dissolve("admin").plot(ax=ax, color="#0d1117", edgecolor="#2a313c", lw=0.4)
    pts = g.set_geometry("pt")
    pts["ms"] = g.Area.clip(1, 400) ** 0.5
    pts.plot(ax=ax, color="#fde68a", markersize=pts.ms * 0.6, alpha=0.05, lw=0)
    for s in MAIN:
        m = np.ones(len(g), bool)
        for c, v in STORMS[s]["sel"].items():
            m &= g[c].isin(v).values
        if m.sum() == 0:
            continue
        col = STORM_COL.get(s, FG)
        sub = pts[m]
        sub.plot(ax=ax, color=col, markersize=sub.ms * 3, alpha=0.04, lw=0)
        sub.plot(ax=ax, color=col, markersize=sub.ms * 0.35, alpha=0.55, lw=0)
        x, y = sub.pt.x.median(), sub.pt.y.max()
        dx = {"Kyrill": -170e3, "Friederike": 90e3}.get(s, 0)
        t = ax.text(x + dx, y + 40e3, s, color=col, fontsize=11, ha="center")
        t.set_path_effects([pe.withStroke(linewidth=3, foreground=BG)])
    ax.set_xlim(2.6e6, 5.6e6)
    ax.set_ylim(1.9e6, 4.4e6)
    ax.set_axis_off()
    ax.set_title(f"{len(g):,} patches of wind-thrown forest, Europe 2000-2018", loc="left", fontsize=16)
    ax.text(0, 1.0, "FORWIND (Forzieri et al. 2020) windstorm polygons; coloured: the nine storms tested, pale: the rest", transform=ax.transAxes,
            color=MUTED, fontsize=9.5, va="bottom")
    fig.tight_layout()
    fig.savefig(FIG / "europe_overview.png", dpi=200, bbox_inches="tight", pad_inches=0.3)
    plt.close(fig)


if __name__ == "__main__":
    which = sys.argv[1:] or ["fragility", "klaus", "u50", "tests", "europe", "placebo"]
    if "fragility" in which:
        fig_fragility("D_H")
        fig_fragility("D_F")
    if "klaus" in which:
        fig_klaus_map()
    if "u50" in which:
        fig_u50()
    if "tests" in which:
        fig_tests()
    if "europe" in which:
        fig_europe()
    if "placebo" in which:
        fig_placebo()
    print("figures done")
