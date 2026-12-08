# Every Tree Breaks at 42: pre-registration, round 2 (station scale)

Written 2026-12-07, before any station gust was matched to damage around that station.
Known at the time of writing: the round 1 results (README), station counts per storm, and the data
formats of the three national networks. I had looked at the Klaus-day gust values of the Landes
stations to check the Meteo-France file format, but not at damage around them.

## Why round 2

Round 1 used 0.25 deg ERA5 cells. Its known-answer storm (Klaus) matched 42 m/s, but a calm-day placebo
explained the damage just as well, and planted laws were recovered too loosely. Virot et al. used
station gusts. Round 2 does the same: forest damage in a small circle around each station that
logged a peak gust during the storm.

## Data

- **Station peak gusts** for the storm window (round 1 windows, UTC, padded 12 h):
  - France: Meteo-France daily climatology (meteo.data.gouv.fr), departements in each storm domain.
    `FXI3S` (3 s gust), falling back to `FXI` where `FXI3S` is missing.
  - Germany: DWD daily climate `kl`, column `FX` (daily maximum gust).
  - Sweden: SMHI parameter 21 (hourly maximum gust), max over the window hours.
  - Elsewhere (Vaia, Tatra, Darwin) and to fill gaps: NOAA GSOD `GUST`.
  A station must have a valid gust on the storm's peak date (Gudrun 2005-01-08, Tatra 2004-11-19,
  Kyrill 2007-01-18, Klaus 2009-01-24, Xynthia 2010-02-28, Darwin 2014-02-12, Xavier 2017-10-05,
  Friederike 2018-01-18, Vaia 2018-10-29). Stations above 800 m are dropped (summit sites).
  Where two networks have a station within 1 km of each other, the national one is kept.
- **Damage, forest, species, height:** the round 1 rasters and FORWIND polygons, unchanged.

## Unit

A station x storm. Circle of radius **r = 5 km** (3 and 10 km as sensitivities).
Inside the circle and the round 1 domain: forest area F, FORWIND damage share D_F and Hansen excess
loss D_H, defined exactly as in round 1. A station enters if >= 50 % of its circle lies in the domain,
F >= 2 km2 and forest is >= 10 % of the circle's land.
Spruce share S: mean of the Bonannella 960 m pixels whose centres fall in the circle, same formula as
round 1.

## Models

- **A, one curve:** logit E[D] = a + b G.
- **B, storm shifts:** logit E[D] = a_s + b G, one slope, a separate intercept per storm.
  U50_s = -a_s / b.
Quasi-binomial GLM, weights = forest area in the circle. CIs from a bootstrap that resamples stations
within storms, 1,000 draws.

## Hypotheses

**R1 (known answer).** Klaus station-scale U50 from D_F, model A on Klaus alone, lies in [37, 47] m/s.

**R2 (one threshold).** Model B over main storms with >= 8 eligible stations and some station with
D >= 0.10. Virot supported if every U50_s lies in [36, 48] m/s and their SD is <= 4 m/s. Run on D_H
(all main storms) and on D_F (systematic storms). Supported only if both pass.

**R3 (species).** Model B plus c x S. dU50 = -c / b. Virot if the 95 % CI lies inside (-4, 4) m/s;
forestry if it lies wholly below -4; otherwise inconclusive. D_H and D_F.

**R4 (height).** Exploratory only, because K5 failed in round 1. Model B plus d x ln H, elasticity
reported with its CI.

**R5 (a sharp threshold).** Virot's model breaks a stand over a narrow band of wind speed. The common
logistic scale 1 / b of model B on D_H must be <= 5 m/s. Round 1 cells gave 7 to 10 m/s; if stations
are still above 5, the spread is not a resolution artefact.

## Kill tests

**K1 (placebo).** Replace each station's storm gust with its peak gust over the same window one year
earlier. If model A on the placebo explains >= 50 % of the deviance the real gust explains (D_H or D_F),
R2 to R5 are unreliable.

**K2 (gusts are local enough).** For station pairs of the same storm less than 25 km apart, the
Pearson r of their storm gusts must be >= 0.5.

**K3 (recovery).** Plant U50 = 42 m/s, scale 3 m/s, equal for all storms, and a spruce effect of
-6 m/s on the real station gusts, forest weights and S, with beta noise matched to the observed scatter.
The pipeline must recover the common U50 within 2 m/s in >= 90 % of 200 runs, and the sign of the
spruce effect in >= 90 %.

**K4 (radius).** The pooled model A U50 at 3, 5 and 10 km must agree within 3 m/s.

**K5 (networks agree).** Where a GSOD station and a national station sit within 2 km, their storm
gusts must agree within 10 % (median absolute relative difference). If not, R2 carries a
measurement-offset caveat.
