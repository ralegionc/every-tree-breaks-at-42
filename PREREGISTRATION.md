# Every Tree Breaks at 42: pre-registration (round 1)

Written 2026-12-06, before any gust field was matched to any damage figure.
At the time of writing I had looked only at the FORWIND attribute table (storm names, countries,
polygon counts, damage-degree coverage). No gust, height or species data had been opened.

## The claim under test

Virot et al. (2016, Phys. Rev. E 93, 023001) argue that a tree breaks at a critical wind speed
that hardly depends on its size or species. They place the speed at which half the trees fail near
**42 m/s**, from Cyclone Klaus (2009). Their scaling makes the critical speed rise only weakly with
height, about +9 % per doubling of height, i.e. an elasticity d ln U50 / d ln H of about **+0.125**.
Albrecht et al. (2016, Phys. Rev. E 94, 067001, 18 authors) reply that field data do not support a
constant threshold and that species, height, soil and season matter. Forestry wind-risk models
(e.g. ForestGALES) predict that taller trees and spruce fail at *lower* gusts.

So the two sides make opposite, checkable predictions:

| | Virot | Forestry |
|---|---|---|
| U50 across storms | about the same, near 42 m/s | differs storm to storm |
| Spruce vs beech | same U50 | spruce fails at lower gusts |
| Height | U50 rises slightly (+0.125 elasticity) | U50 falls with height |

## Data

- **Damage:** FORWIND v2 (Forzieri et al. 2020, ESSD; figshare 10.6084/m9.figshare.9555008), 89,743
  polygons. Plus **Hansen Global Forest Change v1.12** (treecover2000, lossyear, 30 m), which is the
  same method everywhere and so serves as the uniform damage measure across storms.
- **Gust:** ERA5 instantaneous 10 m wind gust, hourly, 0.25 deg (ARCO-ERA5 public Zarr), storm
  maximum over the window below. Calibrated to station peak gusts from NOAA GSOD (daily `GUST`).
- **Height:** GLAD GLCLU2000-2020 v2 (30 m, tree height classes), the epoch just before each storm.
- **Species:** Bonannella et al. 2022 realized-distribution probabilities (30 m, EPSG:3035) for
  Norway spruce, Scots pine, silver fir, European beech and pedunculate oak, the period before each storm.
- **Stations:** NOAA GSOD daily summaries and isd-history station list.

## Storms and windows (UTC; ERA5 max taken over the window, padded by 12 h each side)

Main set, synoptic winter storms and one bora:

| Storm | Window | FORWIND countries | Mapping |
|---|---|---|---|
| Gudrun | 2005-01-07 12:00 to 2005-01-09 12:00 | SE | systematic (Swedish Forest Agency) |
| Tatra bora | 2004-11-19 06:00 to 2004-11-20 00:00 | SK | systematic |
| Kyrill | 2007-01-18 00:00 to 2007-01-19 12:00 | DE (NRW), CZ | systematic NRW; CZ study area |
| Klaus | 2009-01-23 18:00 to 2009-01-25 00:00 | FR | systematic (IGN), with damage degree |
| Xynthia | 2010-02-27 12:00 to 2010-03-01 00:00 | FR | study area |
| Darwin | 2014-02-12 00:00 to 2014-02-13 00:00 | IE | Copernicus EMS AOIs |
| Xavier | 2017-10-05 00:00 to 2017-10-06 00:00 | DE (MV) | systematic |
| Friederike | 2018-01-18 00:00 to 2018-01-19 00:00 | DE | Copernicus EMS AOIs |
| Vaia | 2018-10-28 12:00 to 2018-10-30 06:00 | IT, AT | systematic in IT provinces, with damage degree; AT EMS |

FORWIND event dates are sometimes wrong (Kyrill is listed as 2007-01-07, Xavier as 2017-11-10), so
windows come from the meteorological record, not from FORWIND.

Secondary set, convective (ERA5 cannot resolve their gusts well, reported separately and never used
for H1 to H4): Lithuania derecho 2010-08-08, Poland derecho 2017-08-11, Switzerland 2017-08-01.
Russian tornado tracks are excluded.

## Unit of analysis

The ERA5 0.25 deg grid cell, per storm. A cell enters when at least 10 % of its land is forest.

- **Forest area F:** Hansen treecover2000 >= 30 %, minus pixels lost before the storm year.
- **FORWIND damage fraction D_F:** sum over polygons of (area inside cell x damage degree) / F,
  capped at 1. Damage degree missing: 1 for providers that never report it (patch maps of thrown
  stands); the provider's median for providers that report it for most polygons.
- **Hansen excess loss D_H:** pixels lost in the storm year and the year after (storm year + 1 and
  + 2 for Vaia, which struck in late October), minus twice the mean annual loss of the three years
  before, divided by F. Negative values are set to 0.
- **Domain:** for systematic maps, the admin-1 regions (Natural Earth) holding >= 1 % of the event's
  damaged area. Cells in the domain with no polygon count as undamaged. For Copernicus EMS events, the
  convex hull of the polygons, buffered by 2 km, flagged as lower quality.
- **Gust G:** cell storm-max ERA5 gust x storm calibration factor k, where k is the median of
  (GSOD station peak gust / ERA5 storm-max gust at that station's cell) over stations in the domain
  plus 150 km. Raw ERA5 results are reported too.
- **Height H:** median height of GLCLU tree pixels in the cell, from the epoch before the storm
  (Gudrun, Tatra: 2000; Kyrill, Klaus, Xynthia: 2005; Darwin: 2010; 2017-18 storms: 2015).
- **Spruce share S:** p_spruce / (p_spruce + p_pine + p_fir + p_beech + p_oak), cell means of the
  Bonannella probabilities for the period before the storm.

## Model

Quasi-binomial GLM, logit link, weights = forest area: logit E[D] = a + b G.
U50 = -a / b, the gust at which half the forest in a cell is lost.
Confidence intervals: spatial block bootstrap over 1 deg blocks, 1,000 resamples.
A storm is **eligible** for H2 if it has >= 40 forested cells, a gust range >= 10 m/s and some cell
with D >= 0.10. A U50 lying more than 10 m/s beyond the highest gust seen is reported only as a
lower bound.

## Hypotheses

**H1 (known answer, Klaus).** The calibrated Klaus U50 from D_F lies in [37, 47] m/s.
This is a check on the pipeline and calibration, not on the theory, since Virot used this storm.

**H2 (one threshold for all storms).** Over eligible storms, every U50 lies in [36, 48] m/s and the
between-storm SD of U50 is <= 4 m/s. Tested twice: with D_F (systematic storms) and with D_H (all
main-set storms). Supported only if both pass. Rejected if either fails.

**H3 (species does not matter).** Pooled model across mixed storms (Kyrill, Xavier, Friederike, Vaia,
Tatra, Gudrun): logit E[D] = storm intercept + storm slope x G + c x S.
dU50 = U50(S=1) - U50(S=0) = -c / b (per storm b, then averaged).
Virot supported if the 95 % CI of dU50 lies inside (-4, +4) m/s.
Forestry supported if the CI lies wholly below -4 m/s (spruce fails at lower gusts).
Otherwise inconclusive.

**H4 (height barely matters, and if anything helps).** Pooled model with storm intercepts and slopes
plus d x ln H. Elasticity e = (-d / b) / U50.
Virot supported if the CI lower bound of e is > -0.05.
Forestry supported if the CI upper bound of e is < 0.
Otherwise inconclusive.

## Kill tests

**K1 (spatial confounding placebo).** Replace each storm's gust field with the max gust over the
same calendar window one year earlier. If the placebo model explains >= 50 % of the real model's
deviance in at least half of the eligible storms, the gust relationship is not causal at cell scale
and H2 to H4 are reported as unreliable.

**K2 (gust calibration).** ERA5 storm-max gust vs GSOD station peak gust, Pearson r >= 0.5 per storm.
Storms that fail are flagged; if Klaus fails, H1 is void.

**K3 (pipeline recovery).** Plant synthetic damage with U50 = 42 m/s, logistic scale 3 m/s, and a
height elasticity of -0.2, on the real gust, forest and height fields, with beta noise matched to the
observed residual spread. The pipeline must recover U50 within +-2 m/s in >= 90 % of 200 runs and the
sign of the planted elasticity in >= 90 %.

**K4 (damage maps agree).** For each systematic storm, the cell correlation between D_F and D_H must
be >= 0.3. Storms below that are flagged for H2.

**K5 (height legend).** The GLCLU tree-height decoding is inferred from the data (the legend is not on
the dataset page). GLCLU tree pixels must agree with Hansen treecover2000 >= 30 % on >= 80 % of pixels
in the Landes, and the Landes median height must fall in 8 to 25 m (mature maritime pine). If not,
H4 is void.

## What would change the plan

Any change after outcomes are seen goes in an addendum with the date and the reason, and results
from both the registered and changed versions are reported.

## Addendum 1 (2026-12-06, before any gust field was opened)

Mapping coverage check. The Klaus polygons stop at exactly 44.95 N, although Gironde runs north to
45.6 N, so IGN's map has an edge inside the registered admin-1 domain. Counting the unmapped Medoc as
"undamaged" would bias D_F. Change: for **D_F**, the domain is the registered admin-1 domain
intersected with the convex hull of the event's polygons buffered by 5 km. The registered
admin-1-only domain is still run and reported as a sensitivity check. **D_H** (Hansen) is wall-to-wall,
so it keeps the registered admin-1 domain unchanged.
Admin-1 domains found by the 1 % rule: Gudrun 8 Swedish counties; Tatra Presov; Kyrill
Nordrhein-Westfalen and Plzen; Klaus Landes, Gironde, Lot-et-Garonne; Xynthia Vosges, Moselle,
Haut-Rhin, Meurthe-et-Moselle, Bas-Rhin, Haute-Saone; Darwin Limerick, Cork, Clare; Xavier
Mecklenburg-Vorpommern, Brandenburg; Friederike Niedersachsen, NRW, Hessen, Sachsen-Anhalt; Vaia
Trento, Bozen, Belluno, Vicenza, Udine, Kaernten.
