"""Shared settings: paths, storms, tiles. Mirrors PREREGISTRATION.md."""
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
DER = ROOT / "data" / "derived"
FIG = ROOT / "figures"
for p in (RAW, DER, FIG):
    p.mkdir(parents=True, exist_ok=True)

FORWIND = RAW / "forwind" / "FORWIND_v2.shp"

# name: window (UTC), FORWIND selector, region box (lon0, lat0, lon1, lat1),
# GLCLU epoch before the storm, Bonannella period before the storm, Hansen loss years, mapping type
STORMS = {
    "Gudrun": dict(start="2005-01-07T12", end="2005-01-09T12",
                   sel=dict(StormName=["Gudrun"], Country=["SE"]),
                   box=(10.5, 55.0, 18.5, 59.8), epoch=2000, period="2000..2002",
                   loss=(2005, 2006), mapping="systematic", kind="synoptic"),
    "Tatra": dict(start="2004-11-19T06", end="2004-11-20T00",
                  sel=dict(EventDate=["2004-11-19"], Country=["SK"]),
                  box=(18.5, 48.6, 21.5, 49.7), epoch=2000, period="2000..2002",
                  loss=(2004, 2005), mapping="systematic", kind="synoptic"),
    "Kyrill": dict(start="2007-01-18T00", end="2007-01-19T12",
                   sel=dict(StormName=["Kyrill"], Country=["DE", "CZ"]),
                   box=(5.5, 48.5, 19.0, 52.8), epoch=2005, period="2002..2006",
                   loss=(2007, 2008), mapping="systematic", kind="synoptic"),
    "Klaus": dict(start="2009-01-23T18", end="2009-01-25T00",
                  sel=dict(StormName=["Klaus"], Country=["FR"]),
                  box=(-2.0, 42.5, 3.5, 46.0), epoch=2005, period="2006..2010",
                  loss=(2009, 2010), mapping="systematic", kind="synoptic"),
    "Xynthia": dict(start="2010-02-27T12", end="2010-03-01T00",
                    sel=dict(StormName=["Xhynthia"], Country=["FR"]),
                    box=(4.0, 47.5, 8.5, 49.8), epoch=2005, period="2006..2010",
                    loss=(2010, 2011), mapping="study_area", kind="synoptic"),
    "Darwin": dict(start="2014-02-12T00", end="2014-02-13T00",
                   sel=dict(EventDate=["2014-02-12"], Country=["IR"]),
                   box=(-11.0, 51.2, -5.3, 55.5), epoch=2010, period="2010..2014",
                   loss=(2014, 2015), mapping="ems", kind="synoptic"),
    "Xavier": dict(start="2017-10-05T00", end="2017-10-06T00",
                   sel=dict(StormName=["Xavier"], Country=["DE"]),
                   box=(10.5, 53.0, 14.5, 54.8), epoch=2015, period="2014..2018",
                   loss=(2017, 2018), mapping="systematic", kind="synoptic"),
    "Friederike": dict(start="2018-01-18T00", end="2018-01-19T00",
                       sel=dict(StormName=["Friederike"], Country=["DE"]),
                       box=(6.0, 50.0, 15.0, 53.0), epoch=2015, period="2014..2018",
                       loss=(2018, 2019), mapping="ems", kind="synoptic"),
    "Vaia": dict(start="2018-10-28T12", end="2018-10-30T06",
                 sel=dict(StormName=["Vaia"], Country=["IT", "AU"]),
                 box=(9.5, 45.6, 15.0, 47.3), epoch=2015, period="2014..2018",
                 loss=(2018, 2020), mapping="systematic", kind="synoptic"),
    # secondary: convective, reported separately
    "LT2010": dict(start="2010-08-07T12", end="2010-08-09T00",
                   sel=dict(EventDate=["2010-08-10"], Country=["LT"]),
                   box=(20.8, 53.8, 27.0, 56.5), epoch=2005, period="2006..2010",
                   loss=(2010, 2011), mapping="systematic", kind="convective"),
    "PL2017": dict(start="2017-08-11T12", end="2017-08-12T06",
                   sel=dict(EventDate=["2017-08-17"], Country=["PL"]),
                   box=(15.5, 52.5, 19.5, 54.5), epoch=2015, period="2014..2018",
                   loss=(2017, 2018), mapping="study_area", kind="convective"),
    "CH2017": dict(start="2017-08-01T12", end="2017-08-02T12",
                   sel=dict(EventDate=["2017-08-02"], Country=["CH"]),
                   box=(5.9, 45.8, 10.6, 47.9), epoch=2015, period="2014..2018",
                   loss=(2017, 2018), mapping="study_area", kind="convective"),
}

MAIN = [k for k, v in STORMS.items() if v["kind"] == "synoptic"]
SYSTEMATIC = [k for k in MAIN if STORMS[k]["mapping"] == "systematic"]

HANSEN = "https://storage.googleapis.com/earthenginepartners-hansen/GFC-2024-v1.12/Hansen_GFC-2024-v1.12_{layer}_{tile}.tif"
GLCLU = "https://storage.googleapis.com/earthenginepartners-hansen/GLCLU2000-2020/v2/{epoch}/{tile}.tif"

SPECIES = {  # Zenodo record id, file stem
    "spruce": (6961187, "picea.abies"),
    "pine": (6966804, "pinus.sylvestris"),
    "fir": (6953790, "abies.alba"),
    "beech": (6956944, "fagus.sylvatica"),
    "oak": (6967309, "quercus.robur"),
}


def tile_name(lon, lat):
    """Hansen/GLAD 10x10 tile holding (lon, lat); named by its top-left corner."""
    import math
    top = int(math.floor(lat / 10.0) * 10 + 10)
    left = int(math.floor(lon / 10.0) * 10)
    ns = f"{abs(top):02d}{'N' if top >= 0 else 'S'}"
    ew = f"{abs(left):03d}{'E' if left >= 0 else 'W'}"
    return f"{ns}_{ew}"


def tiles_for_box(box):
    lon0, lat0, lon1, lat1 = box
    out = set()
    import numpy as np
    for lon in np.arange(lon0, lon1 + 1e-9, 1.0):
        for lat in np.arange(lat0, lat1 + 1e-9, 1.0):
            out.add(tile_name(lon, lat))
    for lon in (lon0, lon1):
        for lat in (lat0, lat1):
            out.add(tile_name(lon, lat))
    return sorted(out)
