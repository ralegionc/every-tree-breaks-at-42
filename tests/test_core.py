"""Unit tests that can fail: tile naming, height decoding, fragility recovery, pixel areas, results sanity."""
import os
import sys
import json
import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
os.environ["NBOOT"] = "0"
from config import tile_name, tiles_for_box, DER, STORMS  # noqa: E402
from cells import decode_height, pixel_area_km2  # noqa: E402
import analysis as A  # noqa: E402


def test_tile_names():
    assert tile_name(-0.7, 44.2) == "50N_010W"      # Landes
    assert tile_name(7.0, 51.0) == "60N_000E"       # NRW
    assert tile_name(11.5, 46.3) == "50N_010E"      # Trento
    assert "60N_020E" in tiles_for_box((19.0, 55.0, 21.0, 56.0))


def test_decode_height():
    v = np.array([0, 24, 25, 40, 48, 125, 148, 244, 250], dtype=np.uint8)
    h = decode_height(v)
    assert np.isnan(h[[0, 1, 7, 8]]).all()
    assert list(h[[2, 3, 4, 5, 6]]) == [3, 18, 26, 3, 26]


def test_pixel_area():
    # a 0.25 deg cell at 45 N is about 27.8 km x 19.7 km = ~547 km2
    n = int(0.25 / 0.00025) ** 2
    assert abs(n * pixel_area_km2(45.0) - 547) < 5


def test_fit_recovers_planted_curve():
    rng = np.random.default_rng(0)
    g = rng.uniform(25, 55, 400)
    mu = 1 / (1 + np.exp(-(g - 42) / 3))
    y = rng.beta(mu * 200 + 1e-3, (1 - mu) * 200 + 1e-3)
    df = pd.DataFrame({"G": g, "y": y, "w": rng.uniform(50, 300, 400)})
    f = A.fit_u50(df)
    assert abs(f["U50"] - 42) < 0.5
    assert abs(1 / f["b"] - 3) < 0.4


def test_storm_windows_ordered():
    for s, c in STORMS.items():
        assert pd.Timestamp(c["start"]) < pd.Timestamp(c["end"]), s


@pytest.mark.skipif(not (DER / "cells_Klaus.parquet").exists(), reason="pipeline not run")
def test_klaus_cells_sane():
    d = pd.read_parquet(DER / "cells_Klaus.parquet")
    d = d[d.forest_share_f >= 0.1]
    assert d.D_F.between(0, 1).all()
    assert (d.F_f <= d.area_f + 1e-6).all()          # forest cannot exceed land in domain
    assert d.G_storm.max() > d.G_placebo.max() + 10  # the storm is stormier than the placebo year
    assert np.corrcoef(d.D_F, d.D_H)[0, 1] > 0.3     # K4 for Klaus


@pytest.mark.skipif(not (DER / "results.json").exists(), reason="analysis not run")
def test_results_file_has_all_tests():
    r = json.load(open(DER / "results.json"))
    for k in ("H1", "H2_D_F", "H2_D_H", "H3_D_F", "H4_D_F", "K1_placebo_dev_ratio", "K4_r"):
        assert k in r


# ---------------- round 2 (station scale) ----------------
def test_daily_peak_needs_peak_date():
    import stations as S
    t0, t1, peak = S.window("Klaus", 0)
    days = pd.date_range(t0.normalize(), t1.normalize(), freq="D")
    d = pd.DataFrame({"date": days, "g": np.arange(len(days), dtype=float) + 20})
    assert S.daily_peak(d, "date", "g", "Klaus", 0) == d.g.max()
    d.loc[d.date == peak, "g"] = np.nan   # station dead on the storm day: censored, not a low value
    assert np.isnan(S.daily_peak(d, "date", "g", "Klaus", 0))


def test_local_distance():
    from station_damage import local_dist_km
    assert abs(local_dist_km(0.0, 45.1, 0.0, 45.0) - 11.06) < 0.05
    assert abs(local_dist_km(1.0, 45.0, 0.0, 45.0) - 78.7) < 0.3


def test_model_b_recovers_storm_shifts():
    import analysis_r2 as A2
    rng = np.random.default_rng(0)
    rows = []
    for s, u in (("A", 38.0), ("B", 46.0)):
        g = rng.uniform(25, 55, 300)
        rows.append(pd.DataFrame({"storm": s, "G": g, "y": 1 / (1 + np.exp(-(g - u) / 3)), "w": 10.0}))
    m = A2.model_b(pd.concat(rows, ignore_index=True))
    assert abs(m["U50"]["A"] - 38) < 0.5 and abs(m["U50"]["B"] - 46) < 0.5 and abs(m["scale"] - 3) < 0.2


def test_station_damage_sane():
    p = DER / "station_damage.csv"
    if not p.exists():
        pytest.skip("round 2 not built")
    d = pd.read_csv(p)
    for r in (3, 5, 10):
        assert (d[f"F_h_{r}"] <= d[f"land_h_{r}"] + 1e-6).all()
        assert d[f"D_F_{r}"].dropna().between(0, 1).all() and d[f"D_H_{r}"].dropna().between(0, 1).all()
        assert d[f"in_h_{r}"].between(0, 1 + 1e-9).all()
    # a 5 km circle holds at most pi*25 km2 of land
    assert d.land_h_5.max() <= np.pi * 25 * 1.02
    assert (d.elev <= 800).all()


def test_results_r2_keys():
    p = DER / "results_r2.json"
    if not p.exists():
        pytest.skip("round 2 not run")
    R = json.load(open(p))
    for k in ("R1", "R2_D_H", "R2_D_F", "R5_D_H", "R3_D_H", "K1", "K2", "K4", "K5"):
        assert k in R
    assert (DER / "k3_r2.json").exists()


# ---------------- round 3 (within-patch contrasts) ----------------
def test_fe_logit_recovers_theta_with_many_groups():
    import analysis_r3 as A3
    rng = np.random.default_rng(5)
    G, C = 1500, 4
    g = np.repeat(np.arange(G), C)
    x = np.tile(np.linspace(-1, 1, C), G)
    X = np.column_stack([x, x * (g % 2)])
    alpha = rng.normal(-2.5, 1.2, G)          # strong group effects must be absorbed, not leak into theta
    n = rng.integers(200, 3000, len(g)).astype(float)
    p = 1 / (1 + np.exp(-(alpha[g] + X @ np.array([-0.4, 0.9]))))
    e = rng.binomial(n.astype(int), p).astype(float)
    th, V = A3.fe_logit(X, n, e, g, cl=g // 2 + 1)
    assert abs(th[0] + 0.4) < 0.05 and abs(th[1] - 0.9) < 0.05
    assert np.all(np.diag(V) > 0)


def test_verdict_rules():
    import analysis_r3 as A3
    assert A3.verdict(0.9, 1.1) == "Virot"
    assert A3.verdict(1.6, 2.5) == "forestry"
    assert A3.verdict(0.5, 0.7) == "reversed"
    assert A3.verdict(1.2, 1.7) == "inconclusive"


def test_efda_years_cover_lookback():
    from efda import year_range, storm_year
    for s in ("Klaus", "Vaia", "Gudrun"):
        ya, yb = year_range(s)
        y = storm_year(s)
        assert ya <= y - 10 and yb >= y + 1      # placebo baseline Y-5 needs a 5-year lookback


def test_r3_tables_sane():
    p = DER / "r3_height_Klaus.parquet"
    if not p.exists():
        pytest.skip("round 3 not built")
    d = pd.read_parquet(p)
    assert (d.e1 <= d.n).all() and (d.e2 <= d.e1).all()
    assert d.cls.between(0, 12).all()
    r = d.groupby("year")[["n", "e1"]].sum()
    assert (r.e1 / r.n).idxmax() == 2009           # Klaus, January 2009


def test_r4_fixed_years():
    import r4_config as C
    assert C.D("Dagmar") == 2012 and C.D("Herwart") == 2018 and C.D("Eunice") == 2022   # Jul-Dec -> Y+1
    assert C.epoch("Alfrida") == 2015 and C.epoch("Herwart") == 2010
    assert C.period("Ivar") == "2002..2006" and C.period("Herwart") == "2006..2010"
    for s in C.R4:
        assert min(C.baseline(s)) > max(C.epoch(s), int(C.period(s)[-4:]))           # calm years after both maps


def test_r4_old_damage_years():
    from r4_overlap import OLD_D
    assert OLD_D["Klaus"] == 2009 and OLD_D["Vaia"] == 2019 and OLD_D["Tatra"] == 2005


def test_bdforet_classes():
    from r4_partb import bd_class
    assert bd_class("vieille futaie de pin maritime") == 1
    assert bd_class("m\u00e9lange de futaie de pin maritime et taillis") == -1
    assert bd_class("for\u00eat ouverte de pin maritime") == -1
    assert bd_class("m\u00e9lange de futaie de feuillus et taillis") == 3
    assert bd_class("futaie mixte de pin maritime et feuillus") == -1
    assert bd_class("grande lande") == -1


def test_r4_tables_sane():
    p = DER / "r4_height_Paula.parquet"
    if not p.exists():
        pytest.skip("round 4 not built")
    d = pd.read_parquet(p)
    assert (d.e1 <= d.n).all() and (d.e2 <= d.e1).all()
    assert d.tb.between(0, 8).all() and d.eb.between(0, 5).all()
    le = d.sle / d.n
    assert ((le >= 0) & (le <= np.log1p(300) + 1e-6)).all()
