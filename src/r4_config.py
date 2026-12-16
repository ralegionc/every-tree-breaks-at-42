"""Round 4 storms and fixed rules (PREREGISTRATION_ROUND4.md)."""
import pandas as pd

R4 = {  # peak UTC date, ISO-2 countries searched
    "Per": ("2007-01-14", ["SE"]),
    "Paula": ("2008-01-27", ["AT", "SI"]),
    "Emma": ("2008-03-01", ["DE", "AT", "CZ", "PL"]),
    "Dagmar": ("2011-12-26", ["NO", "SE", "FI"]),
    "Ivar": ("2013-12-13", ["SE", "NO"]),
    "Herwart": ("2017-10-29", ["CZ", "DE", "AT", "PL"]),
    "Burglind": ("2018-01-03", ["FR", "CH", "DE"]),
    "Alfrida": ("2019-01-02", ["SE", "FI"]),
    "Sabine": ("2020-02-10", ["DE", "CZ", "PL", "AT", "CH", "FR", "BE", "NL", "LU"]),
    "Eunice": ("2022-02-18", ["GB", "NL", "BE", "DE", "PL"]),
}
GUST_MIN = 25.0
LAT_MAX = 65.0
EPOCHS = [2000, 2005, 2010, 2015, 2020]
PERIODS = ["2000..2002", "2002..2006", "2006..2010", "2010..2014", "2014..2018"]


def peak(s):
    return pd.Timestamp(R4[s][0])


def Y(s):
    return peak(s).year


def D(s):
    """Damage year: the peak's year if January to June, else the next year."""
    p = peak(s)
    return p.year if p.month <= 6 else p.year + 1


def epoch(s):
    return max(e for e in EPOCHS if e <= Y(s) - 4)


def period(s):
    return [p for p in PERIODS if int(p[-4:]) <= Y(s) - 4][-1]


def baseline(s):
    return [Y(s) - 3, Y(s) - 2, Y(s) - 1]


def placebo(s):
    return Y(s) - 1, [Y(s) - 3, Y(s) - 2]


if __name__ == "__main__":
    for s in R4:
        print(f"{s:9s} Y {Y(s)} D {D(s)} GLCLU {epoch(s)} species {period(s)} base {baseline(s)}")
