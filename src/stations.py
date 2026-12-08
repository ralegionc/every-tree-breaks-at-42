"""Round 2: station peak gusts per storm from Meteo-France, DWD, SMHI and GSOD, real and placebo year.
Run: python src/stations.py  ->  data/derived/station_gusts.csv
"""
import os
import io
import re
import sys
import glob
import time
import zipfile
import numpy as np
import pandas as pd
import requests
from concurrent.futures import ThreadPoolExecutor

sys.path.insert(0, os.path.dirname(__file__))
from config import RAW, DER, STORMS, MAIN  # noqa: E402

ST = RAW / "stations"
for sub in ("mf", "dwd", "smhi", "gsod_placebo"):
    (ST / sub).mkdir(parents=True, exist_ok=True)

PEAK = {"Gudrun": "2005-01-08", "Tatra": "2004-11-19", "Kyrill": "2007-01-18", "Klaus": "2009-01-24",
        "Xynthia": "2010-02-28", "Darwin": "2014-02-12", "Xavier": "2017-10-05",
        "Friederike": "2018-01-18", "Vaia": "2018-10-29"}
MF_DEPS = {"Klaus": ["33", "40", "47"], "Xynthia": ["88", "57", "68", "54", "67", "70"]}
DWD_LAND = {"Kyrill": ["Nordrhein-Westfalen"],
            "Friederike": ["Niedersachsen", "Nordrhein-Westfalen", "Hessen", "Sachsen-Anhalt"],
            "Xavier": ["Mecklenburg-Vorpommern", "Brandenburg"]}
SMHI_STORMS = ["Gudrun"]
MAX_ELEV = 800
KN = 0.514444


def window(storm, years_back=0):
    c = STORMS[storm]
    t0 = pd.Timestamp(c["start"]) - pd.Timedelta(hours=12) - pd.DateOffset(years=years_back)
    t1 = pd.Timestamp(c["end"]) + pd.Timedelta(hours=12) - pd.DateOffset(years=years_back)
    peak = pd.Timestamp(PEAK[storm]) - pd.DateOffset(years=years_back)
    return t0, t1, peak


def daily_peak(df, date_col, val_col, storm, years_back):
    """Max of a daily gust series over the window days; NaN unless the peak date is valid."""
    t0, t1, peak = window(storm, years_back)
    d = df[(df[date_col] >= t0.normalize()) & (df[date_col] <= t1.normalize())]
    v = d[val_col]
    on_peak = d.loc[d[date_col] == peak, val_col]
    if on_peak.isna().all() or len(on_peak) == 0:
        return np.nan
    return float(v.max())


# ---------------- Meteo-France ----------------
def mf_rows():
    rows = []
    for storm, deps in MF_DEPS.items():
        for dep in deps:
            f = ST / "mf" / f"Q_{dep}.csv.gz"
            if not f.exists():
                url = f"https://meteofrance.s3.sbg.io.cloud.ovh.net/data/synchro_ftp/BASE/QUOT/Q_{dep}_previous-1950-2024_RR-T-Vent.csv.gz"
                f.write_bytes(requests.get(url, timeout=300).content)
            d = pd.read_csv(f, sep=";", low_memory=False,
                            usecols=["NUM_POSTE", "NOM_USUEL", "LAT", "LON", "ALTI", "AAAAMMJJ", "FXI", "FXI3S"])
            y = pd.Timestamp(STORMS[storm]["start"]).year
            d = d[d.AAAAMMJJ.between((y - 2) * 10000, (y + 1) * 10000)]
            d["date"] = pd.to_datetime(d.AAAAMMJJ.astype(str), format="%Y%m%d")
            d["g"] = d.FXI3S.where(d.FXI3S.notna(), d.FXI)
            for sid, g in d.groupby("NUM_POSTE"):
                real = daily_peak(g, "date", "g", storm, 0)
                plac = daily_peak(g, "date", "g", storm, 1)
                rows.append(dict(storm=storm, network="meteofrance", station=str(sid), name=g.NOM_USUEL.iloc[0],
                                 lat=g.LAT.iloc[0], lon=g.LON.iloc[0], elev=g.ALTI.iloc[0],
                                 gust=real, gust_placebo=plac))
    return rows


# ---------------- DWD ----------------
DWD_BASE = "https://opendata.dwd.de/climate_environment/CDC/observations_germany/climate/daily/kl/historical/"


def dwd_stations():
    txt = (ST / "dwd" / "stations.txt").read_bytes().decode("latin-1").splitlines()[2:]
    out = []
    for line in txt:
        p = line.split()
        if len(p) < 8:
            continue
        # name may contain spaces; Bundesland is the second-to-last token group before "Frei"
        sid, von, bis, hoehe, lat, lon = p[0], p[1], p[2], p[3], p[4], p[5]
        rest = line[61:].rstrip()
        m = re.match(r"(.{40,41})\s+(\S.*?)\s{2,}", line[61:] + "  ")
        land = None
        for L in set(sum(DWD_LAND.values(), [])):
            if L in rest:
                land = L
        out.append(dict(sid=sid, von=von, bis=bis, elev=float(hoehe), lat=float(lat), lon=float(lon),
                        name=rest[:40].strip(), land=land))
    return pd.DataFrame(out)


def dwd_rows():
    st = dwd_stations()
    idx = requests.get(DWD_BASE, timeout=120).text
    files = re.findall(r"tageswerte_KL_(\d{5})_(\d{8})_(\d{8})_hist\.zip", idx)
    fmap = {}
    for sid, a, b in files:
        fmap.setdefault(sid, []).append(f"tageswerte_KL_{sid}_{a}_{b}_hist.zip")
    rows = []
    todo = []
    for storm, lands in DWD_LAND.items():
        t0, t1, peak = window(storm)
        s = st[st.land.isin(lands) & (st.von <= peak.strftime("%Y%m%d")) & (st.bis >= peak.strftime("%Y%m%d"))]
        for r in s.itertuples():
            for fn in fmap.get(r.sid, []):
                todo.append((storm, r, fn))

    def fetch(fn):
        dest = ST / "dwd" / fn
        if not dest.exists():
            for i in range(3):
                try:
                    dest.write_bytes(requests.get(DWD_BASE + fn, timeout=120).content)
                    break
                except Exception:
                    time.sleep(3)
        return dest

    with ThreadPoolExecutor(12) as ex:
        list(ex.map(fetch, sorted({fn for _, _, fn in todo})))
    cache = {}
    for storm, r, fn in todo:
        if fn not in cache:
            try:
                z = zipfile.ZipFile(ST / "dwd" / fn)
                name = [n for n in z.namelist() if n.startswith("produkt_klima_tag")][0]
                d = pd.read_csv(z.open(name), sep=";", skipinitialspace=True)
                d.columns = [c.strip() for c in d.columns]
                d["date"] = pd.to_datetime(d.MESS_DATUM.astype(str), format="%Y%m%d")
                d["g"] = d.FX.where(d.FX > -999)
                cache[fn] = d[["date", "g"]]
            except Exception:
                cache[fn] = None
        d = cache[fn]
        if d is None:
            continue
        real = daily_peak(d, "date", "g", storm, 0)
        plac = daily_peak(d, "date", "g", storm, 1)
        if np.isnan(real):
            continue
        rows.append(dict(storm=storm, network="dwd", station=r.sid, name=r.name, lat=r.lat, lon=r.lon,
                         elev=r.elev, gust=real, gust_placebo=plac))
    return rows


# ---------------- SMHI ----------------
SMHI = "https://opendata-download-metobs.smhi.se/api/version/1.0/parameter/21"


def smhi_rows():
    meta = requests.get(SMHI + ".json", timeout=60).json()["station"]
    rows = []
    for storm in SMHI_STORMS:
        t0, t1, peak = window(storm)
        lon0, lat0, lon1, lat1 = STORMS[storm]["box"]
        cand = [s for s in meta if lat0 <= s["latitude"] <= lat1 and lon0 <= s["longitude"] <= lon1
                and s["from"] < t0.value // 10**6 and s["to"] > t1.value // 10**6]

        def fetch(s):
            dest = ST / "smhi" / f"{s['id']}.csv"
            if not dest.exists():
                url = f"{SMHI}/station/{s['id']}/period/corrected-archive/data.csv"
                r = requests.get(url, timeout=120)
                if r.status_code == 200:
                    dest.write_bytes(r.content)
            return dest

        with ThreadPoolExecutor(8) as ex:
            list(ex.map(fetch, cand))
        for s in cand:
            f = ST / "smhi" / f"{s['id']}.csv"
            if not f.exists():
                continue
            lines = f.read_text(encoding="utf-8", errors="ignore").splitlines()
            start = next((i for i, l in enumerate(lines) if l.startswith("Datum;Tid")), None)
            if start is None:
                continue
            d = pd.read_csv(io.StringIO("\n".join(lines[start:])), sep=";", usecols=[0, 1, 2],
                            names=["date", "time", "g"], header=0)
            d["t"] = pd.to_datetime(d.date + " " + d.time, errors="coerce")
            d["g"] = pd.to_numeric(d.g, errors="coerce")
            out = {}
            for yb in (0, 1):
                a, b, pk = window(storm, yb)
                w = d[(d.t >= a) & (d.t <= b)]
                ok = w[(w.t.dt.normalize() == pk)].g.notna().any()
                out[yb] = float(w.g.max()) if ok else np.nan
            rows.append(dict(storm=storm, network="smhi", station=str(s["id"]), name=s["name"],
                             lat=s["latitude"], lon=s["longitude"], elev=s["height"],
                             gust=out[0], gust_placebo=out[1]))
    return rows


# ---------------- GSOD ----------------
def gsod_rows():
    rows = []
    for storm in MAIN:
        t0, t1, peak = window(storm)
        files = glob.glob(str(RAW / "gsod" / f"{t0.year}_*.csv"))
        for f in files:
            try:
                d = pd.read_csv(f, usecols=["STATION", "DATE", "LATITUDE", "LONGITUDE", "ELEVATION", "NAME", "GUST"])
            except Exception:
                continue
            lon0, lat0, lon1, lat1 = STORMS[storm]["box"]
            if not (lat0 - 0.5 <= d.LATITUDE.iloc[0] <= lat1 + 0.5 and lon0 - 0.5 <= d.LONGITUDE.iloc[0] <= lon1 + 0.5):
                continue
            d["date"] = pd.to_datetime(d.DATE)
            d["g"] = d.GUST.where(d.GUST < 999) * KN
            real = daily_peak(d, "date", "g", storm, 0)
            if np.isnan(real):
                continue
            sid = str(d.STATION.iloc[0])
            # placebo year file
            py = (t0 - pd.DateOffset(years=1)).year
            pf = ST / "gsod_placebo" / f"{py}_{sid}.csv"
            if not pf.exists():
                r = requests.get(f"https://www.ncei.noaa.gov/data/global-summary-of-the-day/access/{py}/{sid}.csv",
                                 timeout=60)
                pf.write_bytes(r.content if r.status_code == 200 else b"")
            plac = np.nan
            if pf.stat().st_size > 0:
                p = pd.read_csv(pf, usecols=["DATE", "GUST"])
                p["date"] = pd.to_datetime(p.DATE)
                p["g"] = p.GUST.where(p.GUST < 999) * KN
                plac = daily_peak(p, "date", "g", storm, 1)
            rows.append(dict(storm=storm, network="gsod", station=sid, name=d.NAME.iloc[0],
                             lat=d.LATITUDE.iloc[0], lon=d.LONGITUDE.iloc[0], elev=d.ELEVATION.iloc[0],
                             gust=real, gust_placebo=plac))
    return rows


def dedupe(df):
    """Drop GSOD stations within 1 km of a national station for the same storm (keep national)."""
    from sklearn.neighbors import BallTree
    keep = np.ones(len(df), bool)
    for storm, g in df.groupby("storm"):
        nat = g[g.network != "gsod"]
        gs = g[g.network == "gsod"]
        if len(nat) == 0 or len(gs) == 0:
            continue
        tree = BallTree(np.radians(nat[["lat", "lon"]].values), metric="haversine")
        dist, _ = tree.query(np.radians(gs[["lat", "lon"]].values), k=1)
        close = dist[:, 0] * 6371 < 1.0
        keep[df.index.get_indexer(gs.index[close])] = False
    return df[keep]


def main():
    rows = []
    for fn in (mf_rows, dwd_rows, smhi_rows, gsod_rows):
        t = time.time()
        r = fn()
        print(fn.__name__, len(r), f"{time.time() - t:.0f}s", flush=True)
        rows += r
    df = pd.DataFrame(rows)
    df = df[df.gust.notna() & (df.gust > 0)]
    df.to_csv(DER / "station_gusts_all.csv", index=False)   # before dedupe, for K5
    df = df[df.elev <= MAX_ELEV].reset_index(drop=True)
    df = dedupe(df).reset_index(drop=True)
    df.to_csv(DER / "station_gusts.csv", index=False)
    print(df.groupby(["storm", "network"]).size().unstack(fill_value=0))


if __name__ == "__main__":
    main()
