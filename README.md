# Every Tree Breaks at 42?

In 2016 Virot and colleagues argued in *Physical Review E* that trees snap at nearly the same wind speed whatever
their size or species, with half of a forest lost at about **42 m/s**. The figure came from one storm, Cyclone Klaus
(2009). Eighteen foresters replied that field data do not support a constant threshold.

This project tests the claim on every mapped windstorm in Europe from 2000 to 2018. It uses the FORWIND damage
database (86,687 windthrow polygons), Hansen forest-loss maps, ERA5 storm gusts calibrated against about 520 weather
stations, pre-storm tree height and pre-storm species maps. The hypotheses and kill tests were written down before
any gust was matched to any damage ([PREREGISTRATION.md](PREREGISTRATION.md)).

![Fragility curves](figures/fragility_D_H.png)

## The short answer (round 1, reanalysis cells)

- **Klaus reproduces the number.** Raw ERA5 puts half the Landes forest down at 42.3 m/s, and station-calibrated
  ERA5 at 39.6 m/s (95 % CI 34 to 56).
- **But Klaus cannot tell 42 m/s apart from noise at this scale.** A calm day's gust field from a year earlier
  "explains" the Klaus damage pattern just as well (placebo K1, ratio 1.00). Planting a true 42 m/s law in the same
  44 cells gets it back within 2 m/s only 59 % of the time (K3).
- **The other storms do not line up on one threshold.** Friederike's U50 is 40 m/s, while Gudrun and Vaia lost
  far less forest than a 42 m/s rule predicts, with U50 at 50 and 54 m/s or more. The registered universality test
  (H2) fails.
- **Species and height: the data cannot say.** Spruce-dominated cells fail about 6 to 8 m/s earlier than broadleaf
  ones, the forestry direction, but the confidence intervals span roughly -50 to +35 m/s.
- **Exploratory: absolute gust beats relative gust.** One curve on absolute gust fits the storms together better
  than one on gust relative to each place's usual winter maximum. So this test does not support the idea that
  forests are tuned to their local wind climate.

In one line: the 42 m/s figure survives as a description of Klaus, but 0.25 deg reanalysis gusts cannot confirm
it as a law of trees, and the storms that can be tested do not share one threshold.

**Round 2 (station scale) sharpens this into a clear negative.** Measured station gusts, matched to the forest
within 5 km of each station, show no 42 m/s step at all. In Klaus the anemometers that logged 41 to 44 m/s sat
next to forest that lost 8 to 15 %, while inland stations at 30 to 35 m/s were surrounded by 42 to 72 % loss.
This time the kill tests that sank round 1 pass: a calm-year placebo explains almost nothing, and a planted
42 m/s law is recovered 98 % of the time on the same stations. So the absence of a threshold is a finding, not a
lack of power. See [Round 2](#round-2-station-scale).

**Round 3 (same storm, different trees) drops the wind measurement altogether.** Within 5 km patches, tall stands
and spruce lost more than short and broadleaf stands in every storm tested: odds 2.05 per doubling of height, 1.72 for
spruce vs broadleaf. The registered versions of these tests were voided by their own kill tests, for a reason that
was traced and fixed afterwards, so the numbers are post-hoc. See [Round 3](#round-3-same-storm-different-trees).

## Results against the pre-registration

| Test | Rule (registered) | Result | Verdict |
|---|---|---|---|
| H1 Klaus known answer | calibrated U50 in [37, 47] | 39.6 m/s (34.4 to 55.6) | pass |
| H2 one threshold | all U50 in [36, 48] and SD <= 4, on both damage measures | FORWIND: only Klaus eligible. Hansen: Klaus 47.5, Friederike 40.4, SD 5.0; Gudrun 50+, Vaia 54+ beyond data | **fail** |
| H3 species | CI of spruce minus broadleaf U50 inside (-4, 4) for Virot, below -4 for forestry | FORWIND -7.9 (-44.9 to 35.7); Hansen -6.4 (-55.5 to 33.9) | inconclusive |
| H4 height | elasticity CI > -0.05 for Virot, < 0 for forestry | FORWIND +0.24 (-0.18 to 0.36); Hansen -0.11 (-0.90 to 0.74) | inconclusive, and void (K5) |
| K1 placebo gust | fail if placebo explains >= 50 % of real deviance in half the eligible storms | 2 of 6 (Klaus on both measures) | pass overall, **fails for Klaus** |
| K2 calibration | ERA5 vs station r >= 0.5 | 6 of 9 main storms pass; Kyrill 0.26, Vaia 0.35, Tatra 0.28 fail; all convective fail | partial |
| K3 recovery | U50 within 2 m/s in 90 % and elasticity sign in 90 % | 59 % and 100 % | **fail** on U50 precision |
| K4 maps agree | FORWIND vs Hansen r >= 0.3 per systematic storm | Gudrun 0.41, Tatra 0.42, Kyrill 0.90, Klaus 0.88, Vaia 0.79 | pass |
| K5 height legend | GLCLU vs Hansen tree agreement >= 80 % in the Landes | 75 %, median height 12 m | **fail**, so H4 is void |

Station calibration factors (station peak gust / ERA5 storm max): 0.85 to 1.10 for the winter storms. ERA5 runs a
little high in the lowlands and badly low on mountain stations, which is why the Alpine and Tatra storms fail K2.

![U50 by storm](figures/u50_by_storm.png)

## The figures

| | |
|---|---|
| ![Klaus](figures/klaus_map.png) | ![Europe](figures/europe_overview.png) |
| Klaus: IGN's map of the share of each stand thrown, with calibrated peak-gust isolines. The worst damage sits inland at 33 to 36 m/s, not at the 39 m/s coast. | Every windstorm polygon in FORWIND, the nine storms tested in colour. |

![Placebo](figures/placebo_klaus.png)

The placebo panel is the most important caveat. At 44 cells, any smooth field "explains" about 12 % of Klaus's
damage pattern, including a calm day's wind (with the wrong sign).

![Species and height](figures/species_height_tests.png)
![Acclimation](figures/acclimation_D_H.png)

## Exploratory (not pre-registered)

**Do forests break relative to their own wind climate?** For each cell, the mean winter-maximum gust over
2000/01 to 2009/10 (ERA5, 6-hourly, storm windows removed). One common curve across the five storms with real
damage:

| Damage measure | Deviance explained, absolute gust | ... relative gust | Difference (95 % CI) |
|---|---|---|---|
| Hansen | 23.7 % | 19.3 % | -0.14 to +0.06 |
| FORWIND | 44.1 % | 13.9 % | -0.55 to +0.17 |

Relative gust never does better. On this test, Virot's absolute framing holds up better than acclimation.

## Why round 1 was hard

- **Resolution.** ERA5 gusts are 0.25 deg (about 25 km) averages. Virot's 42 m/s is a point gust. A cell mixes
  sheltered valleys and exposed ridges, which flattens every curve. Fitted logistic scales are about 10 m/s, where
  Virot's model implies a much sharper step.
- **Most storms never reached 42 m/s over forest.** Calibrated cell maxima were 31 to 39 m/s outside Darwin, so
  every U50 above 40 is an extrapolation.
- **Damage measures differ.** FORWIND is complete only where providers mapped it systematically. Hansen sees only
  stand-replacing loss, so its damage shares run at about half of IGN's in the Landes.

Round 2 therefore tests at station scale, closer to what Virot did.

## Round 2: station scale

Pre-registered in [PREREGISTRATION_ROUND2.md](PREREGISTRATION_ROUND2.md) before any station gust was matched to
damage. Unit: one station in one storm. Inside a 5 km circle (3 and 10 km as checks): forest area, FORWIND damaged
share and Hansen excess loss, as in round 1. Gusts come from national networks where they are open (Meteo-France
`FXI3S`, DWD daily `FX`, SMHI hourly maximum gust) and NOAA GSOD elsewhere. A station counts only if it has a
value on the storm's peak date and sits below 800 m.

574 station-storms were built. 158 pass the registered filters on the Hansen measure, from the three storms with
enough stations and some real damage (Friederike 117, Gudrun 28, Klaus 13). On FORWIND only Klaus qualifies (10).

![Klaus stations](figures/r2_klaus_stations.png)

| Test | Rule (registered) | Result | Verdict |
|---|---|---|---|
| R1 Klaus known answer | FORWIND U50, Klaus alone, in [37, 47] | slope below zero: damage falls as station gust rises, so no U50 | **fail** |
| R2 one threshold | every storm U50 in [36, 48] and SD <= 4, on Hansen and FORWIND | Hansen: Friederike 95, Gudrun 97, Klaus 79 m/s (lower CI bounds 53 to 56), SD 10. FORWIND: one storm only | **fail** |
| R3 species | spruce effect CI inside (-4, 4) for Virot, below -4 for forestry | more spruce, more damage at the same gust: logit +6.7 (2.2 to 9.4). In m/s -148 (-1,474 to -24) | forestry by the rule, but see note |
| R4 height (exploratory) | elasticity with CI | -0.22 (-4.1 to 0.29) | nothing |
| R5 sharp threshold | common logistic scale <= 5 m/s | 17.5 m/s (7.0 to 128) | **fail** |
| K1 placebo gust | placebo deviance < 50 % of real | real gust 8.8 %, calm-year gust 0.3 % (ratio 0.03) | pass |
| K2 gusts local enough | r >= 0.5 for pairs < 25 km | 430 pairs, r 0.75, median gap 1.9 m/s | pass |
| K3 recovery | plant 42 m/s, scale 3, spruce -6: U50 within 2 m/s in 90 %, sign in 90 % | 98.5 % and 99.5 % | pass |
| K4 radius | pooled U50 at 3, 5, 10 km within 3 m/s | 59.0, 65.5, 59.1 | **fail** (all three are extrapolations) |
| K5 networks agree | GSOD vs national within 2 km, median gap <= 10 % | 27 pairs, 2.0 % | pass |

**Reading it.** Round 1 could not tell 42 m/s from noise. Round 2 can: K1 and K3 now pass, so if forests in these
storms broke near 42 m/s of measured gust, the curve below would bend sharply there. It does not. Damage of 10 to
70 % happens at station gusts of 27 to 38 m/s, and the few stations above 40 m/s are mostly coastal or airport sites
with little damaged forest nearby. Every fitted threshold lies far above any gust measured, with a logistic scale
of about 17 m/s instead of Virot's sharp step.

![Station fragility](figures/r2_station_fragility.png)

**What this does and does not say.** It does not show that trees are weaker or stronger than Virot's mechanics
predict. It shows that the 42 m/s figure cannot be read off measured winds. An anemometer on an open airfield or a
dune records an open-terrain gust. The forest a few km away, on rougher ground with its own exposure, feels a
different wind. Virot's number came from comparing Klaus damage with mapped gusts, and at station scale the same storm
gives no rising curve at all. Within each storm, station gust and damage are barely related (Spearman rho for
Hansen: Kyrill 0.41, p 0.008; Klaus 0.38, p 0.20; Gudrun 0.15; Friederike 0.09; Xavier -0.17; Xynthia 0.05).

**The species note.** R3 passes the registered "forestry" rule, and the raw logit coefficient is clearly positive:
at the same gust, spruce-rich circles lost more forest. Converting that to m/s divides by a slope that is close to
flat, so the -148 m/s figure means nothing physically. The sign is the result, and it agrees with the foresters.

**Deviations and caveats.**
- R2 on FORWIND could not run: only Klaus has 8 eligible stations. By the registered rule R2 cannot pass.
- K1 ran on Hansen only. Too few FORWIND rows had a placebo-year gust.
- "Forest >= 10 % of the circle's land" used land inside the Hansen domain for both measures (land inside the
  FORWIND domain was not stored). For FORWIND this is slightly stricter.
- Stations that broke or lost power at the peak drop out, because the peak date must have a value. Sabres, in
  the middle of the Landes, is one. That censors the highest gusts over forest.
- Hansen counts only stand-replacing loss in the storm and next year, and its damage shares run about half of
  IGN's in the Landes.
- 158 station-storms in three storms is a small sample. The bootstrap CIs are wide, but every lower bound on U50
  (53 to 56 m/s) still sits above Virot's band.

## Round 3: same storm, different trees

Pre-registered in [PREREGISTRATION_ROUND3.md](PREREGISTRATION_ROUND3.md) before any disturbance pixel was opened.
Rounds 1 and 2 needed a number for the wind each forest felt. Round 3 drops it and tests the other half of Virot's
claim: that size and species barely matter.

**The test.** Within a 5 km patch, every stand faced roughly the same storm. If the breaking wind is universal, tall
and short stands, and spruce and broadleaf stands, should lose the same share. The model compares each stand class's
loss in the storm year with the same class in the calm years before, inside the same patch. So ordinary harvest
preferences cancel out, and the unknown local gust drops out entirely.
- Damage: the European Forest Disturbance Atlas (Landsat, 30 m, annual, with agents).
- Stand classes: GLCLU pre-storm height and Bonannella 30 m species maps.
- Confidence intervals: 1,000 bootstrap draws that resample whole patches.

![Within-patch contrasts](figures/r3_within_patch.png)

### Registered results: every verdict voided by its own kill test

| Test | Result | Kill test | Status |
|---|---|---|---|
| P1 height (odds per doubling) | 2.68 (2.57 to 2.80), 5 of 5 storms above 1 | K1: calm-year placebo gives 2.16, 78 % of the effect | **void** |
| P2 spruce vs broadleaf | 2.05 (1.95 to 2.15), 5 of 5 storms | K5: species legend check fails | **void** |
| P2 spruce vs pine | 4.03 (3.48 to 4.67), Gudrun only | K1: placebo 3.00 | **void** |
| K2 height legend vs GEDI | Spearman 0.62 to 0.88, median gap 1 to 2 m in 7 storms; Gudrun and Xavier lie above GEDI's 52 N | | pass |
| K3 recovery | height: planted 2.0 recovered as 2.00 in 100 % of runs, planted null covered in 95 %. Species null covered in 82 % | | **fail** (species) |
| K4 storm visible | Gudrun, Tatra, Kyrill, Klaus, Friederike, Vaia show >= 2x calm-year disturbance; Xynthia, Darwin and Xavier do not and are dropped. Landes vs IGN damage map: r 0.83 over 651 patches | | pass |
| K5 species legend | the Landes comes out as broadleaf | | **fail** |
| K6 patch size | 2, 5 and 10 km within 5 % of each other | | pass |

**Why K1 fired, and the fix (post-hoc).** Stand classes come from maps of a fixed year (GLCLU epoch, end of the
Bonannella period). A stand cleared in or before that year shows up on the map as cleared or short, so it drops out of
its class. In those years tall stands then look as if they were never disturbed. Every registered placebo window, and
the baselines of three storms, fell in such years. Addendum R3-1 reruns everything using only years after the map
year. It was decided after seeing K1 and is labelled as such.

**Why K5 failed.** The Landes is maritime pine, and maritime pine is not one of the 16 species in the Bonannella
atlas, so the check could never pass. Klaus never entered the species test anyway (too little spruce).

### Post-hoc results (Addendum R3-1)

| Contrast | Pooled odds ratio (95 % CI) | Per storm | Calm-year placebo | Verdict by the registered rule |
|---|---|---|---|---|
| Height, per doubling | **2.05 (1.96 to 2.15)** | Tatra 7.2, Friederike 5.3, Kyrill 2.1, Klaus 1.8, Vaia 1.7 | 0.97 (0.88 to 1.61 per storm) | forestry |
| Spruce vs broadleaf | **1.72 (1.63 to 1.82)** | Friederike 1.96, Gudrun 1.72, Vaia 1.54, Tatra 1.33 (CI 0.87 to 2.07) | 1.03 | forestry |
| Spruce vs pine | 2.10 (1.78 to 2.45), Gudrun only | | 1.81 | void (K1) |

All five storms point the same way on height, and all four on species. Counting only the wind/bark-beetle and mixed agents,
leaving out harvest labels, gives 1.80 and 1.87, so salvage logging of tall spruce is not what drives the result.

![Height profile](figures/r3_height_profile.png)

**The shape matters more than the single number.** Within a patch, stands under 15 m were spared in four of five
storms. Above 19 m the odds of loss kept climbing in Friederike, Tatra and Kyrill, reaching 3 to 9 times those of
15 m stands, and in Vaia up to 25 m. **Klaus is the exception:** in the Landes the 15 to 17 m pine took the worst of
it, and taller stands lost less (odds 0.3 at 25 m and above). The Landes is a young, even pine plantation, so its
few tall stands may be a different kind of forest (riparian broadleaf, older reserves), which ties to round 1's GLCLU
legend trap. The pooled 1.77 for Klaus comes from the short end.

**Caveats.**
- These results are post-hoc. The registered verdicts are void, and the fix was chosen after seeing why.
- The species result is mostly Sweden: Gudrun carries 80 % of the pooled weight.
- Under the registered rule Friederike's damage year is 2019, a German bark-beetle year (2018 and 2019 rates were
  1.53 % and 1.55 %). With 2018 instead, Friederike's height effect drops from 5.3 to 2.1 and spruce from 1.96 to
  1.69. Both still point the same way.
- K3 fails for species. Tatra, the smallest storm, breaks the fit in 35 % of simulated runs, and the other three
  storms cover a planted null in 95 %. Tatra carries 1.5 % of the pooled weight.
- K3 uses cluster-robust intervals instead of a bootstrap per run (sandwich SE 0.284 vs bootstrap SD 0.299 on Tatra).
- Stands that share a patch share its storm gust, but not its exposure. Tall stands stick out of the canopy and
  stand on ridges more often. In Virot's terms, a tall stand may feel more wind at the same 10 m gust. That is still
  what "size matters" means to a forester.

**What three rounds add up to.** The 42 m/s figure describes Klaus. It cannot be confirmed as a law from reanalysis
cells (round 1) or measured station gusts (round 2). Where the wind measurement is taken out of the problem
(round 3), stands in the same place and storm did not break alike: height and spruce raised the odds of loss in every
storm tested. That last result is post-hoc, so it needs a fresh registered test to be confirmed.

## Round 4: new storms, exposure, and the Landes stand map

[PREREGISTRATION_ROUND4.md](PREREGISTRATION_ROUND4.md) set out to confirm round 3's post-hoc finding on ten storms
the project had not used. Choices the plan left open are in [ROUND4_LOG.md](ROUND4_LOG.md), written before results.

**Registered verdicts: not confirmed, because the test could not run.**
- **K4 leaves one storm in ten.** Domains are land where ERA5 gusts reached 25 m/s, and most of that forest was not
  damaged. Only Herwart's damage-year loss reaches twice its calm-year rate (2.12). The others range from 0.40 to 1.37.
  EFDA also detects less in some years (2008, 2012), which pushes several storm years below their baselines.
- **K2 fails north of 52 N.** GLCLU heights agree with GEDI in every storm (Spearman 0.68 to 0.84) but not with the
  ETH 2020 map (0.17 to 0.56). Averaging ETH to 30 m (post hoc) changes nothing. Herwart fails, so no storm is
  left for the height test.
- **Q1 (height): not testable. Q2 (spruce): void.** Herwart alone gives 1.29 for spruce vs broadleaf, but its
  placebo year gives 1.69 and the next year 1.64: a bark-beetle wave, not a storm pulse. **Q3: not testable.**

![Why round 4 could not run](figures/r4_why_untestable.png)

**Part B, Klaus with BD Foret v1 (photos 1995 to 1997), ran as registered.**
- K5 passes: pure maritime pine is 85 % of the Landes forest.
- **Q4: maritime pine lost more than broadleaf in the same patch.** OR 2.19 (1.87 to 2.53), verdict forestry. The
  placebo is 1.20 and K6 passes. Loss in 2009 was 25.5 % of at-risk pine against 1.1 % of broadleaf.
- **Q5:** by the registered rule, taller pine lost more (OR 2.05 per doubling, CI above 1). But the bin profile
  shows that number is driven by stands under 15 m. Inside pure pine the odds still peak at 17 m and fall to about
  0.47 by 25 m, against 0.30 across all stands. Mixing stand types explains part of round 3's drop, not all of it.

![Klaus inside pure pine](figures/r4_klaus_pine.png)

**Post hoc (not registered): only the patches each storm visibly hit** (loss at least 2x the calm-year rate and at
least 2 %).
- Height per doubling: pooled 1.12 (1.05 to 1.19), with only half the storms pointing the same way. Herwart 2.56,
  Eunice 1.02, Emma 0.94, Burglind 0.46. The pooled placebo is 1.35, larger than the effect.
- Spruce vs broadleaf: pooled 1.34 (1.21 to 1.48). The placebo is 1.52, and K7 flags Herwart and Emma as beetle
  waves.
- Adding exposure (TPI, edge distance) leaves the height effect where it was (1.14).
- Raising the floor to 5 % leaves three storms; height 1.44, placebo 1.58.

![Post-hoc hit patches](figures/r4_hit_patches.png)

**What four rounds add up to.** No round confirms a single breaking speed. Klaus shows a clear species effect
(pine over broadleaf) and a hump-shaped height effect within pine. Round 3's "tall stands and spruce lose more
everywhere" did not replicate on new storms: where storm years can be told apart from harvest and beetle years at
all, the height and spruce contrasts are no bigger than in placebo years. A better round 5 would draw domains from
mapped damage, not from a gust line.

## Run it

```
python src/download.py all      # FORWIND by hand from figshare first (see below); ~2.4 GB kept after cropping
python src/cells.py             # one table per storm, data/derived/cells_<storm>.parquet
python src/calib.py             # station calibration (K2)
python src/checks.py            # K5 height legend
NBOOT=1000 python src/analysis.py   # H1-H4, K1, K4 (about 1.5 h with the bootstrap)
python src/recovery.py          # K3
python src/climatology.py       # exploratory wind climate (~15 min)
python src/acclimation.py
python src/figures.py
# round 2
python src/stations.py          # station gusts: Meteo-France, DWD, SMHI, GSOD (~20 min)
python src/station_damage.py    # forest and damage in 3, 5, 10 km circles (~10 min)
NBOOT=1000 python src/analysis_r2.py
python src/recovery_r2.py
python src/figures_r2.py
# round 3
python src/efda.py              # EFDA agent stack + forest mask by HTTP range, cropped (~2 GB fetched, 96 MB kept)
python src/species30.py         # 30 m species probabilities per storm domain (~40 min)
python src/patches.py           # 1 km cell x class x year counts
python src/r3_checks.py         # K2 (GEDI), K4 Landes, K5
NBOOT=1000 R3_MODE=registered python src/analysis_r3.py
NBOOT=1000 R3_MODE=posthoc python src/analysis_r3.py
R3_MODE=registered python src/recovery_r3.py
R3_MODE=posthoc python src/recovery_r3.py
python src/figures_r3.py
# round 4
python src/r4_domains.py && python src/r4_overlap.py && python src/r4_efda.py
python src/r4_rasters.py hansen; python src/r4_rasters.py glclu 2000   # and 2005, 2010, 2015
python src/r4_rasters.py species && python src/r4_build.py Per Paula Emma Dagmar Ivar Herwart Burglind Alfrida Sabine Eunice
python src/r4_k2.py
NBOOT=1000 python src/r4_analysis.py && python src/r4_recovery.py && python src/r4_analysis.py verdicts
NBOOT=1000 python src/r4_posthoc.py
python src/r4_partb.py build && NBOOT=1000 python src/r4_partb.py analyse
python src/figures_r4.py
python -m pytest tests
```

FORWIND v2 goes in `data/raw/forwind/` (`FORWIND_v2.shp` and companions from
https://doi.org/10.6084/m9.figshare.9555008). `download.py` fetches everything else.

## Data

- FORWIND v2, Forzieri et al. 2020, *Earth Syst. Sci. Data* 12, 257.
- Hansen et al. 2013 Global Forest Change, v1.12 (2024): treecover2000, lossyear.
- GLAD GLCLU2000-2020 v2, Potapov et al. 2022: tree height classes for 2000, 2005, 2010, 2015.
- Bonannella et al. 2022 realized tree species distributions at 30 m (Zenodo), read at the 960 m overview.
- ERA5 instantaneous 10 m wind gust, via the public ARCO-ERA5 Zarr on Google Cloud.
- NOAA Global Summary of the Day station peak gusts and the ISD station history.
- Meteo-France daily climatology (meteo.data.gouv.fr), DWD Climate Data Center daily `kl`, SMHI open data
  parameter 21 (round 2).
- European Forest Disturbance Atlas v2.1.1, Viana-Soto and Senf, Zenodo 13333034, CC BY 4.0 (round 3).
- GLAD Potapov et al. 2020 forest canopy height 2019 (GEDI and Landsat), for K2 (round 3).
- Natural Earth admin-1 boundaries.

## Traps found on the way

- **FORWIND event dates are sometimes wrong.** Kyrill is filed as 2007-01-07 and Xavier as 2017-11-10. Storm
  windows come from the meteorological record instead.
- **FORWIND damage degree** is filled for Klaus, Vaia and the Lithuanian derecho only. Other providers map thrown
  patches, so their polygons count as fully damaged.
- **IGN's Klaus map stops at exactly 44.95 N** inside Gironde. Counting the unmapped Medoc as undamaged would bias
  the fit, hence the hull-limited domain in Addendum 1.
- **The GLCLU legend is not on the dataset page.** Codes 25 to 48 (and 125 to 148 in wetlands) read as height =
  value - 22 m and rise steadily with Hansen canopy cover. Code 250 covers 15 % of the Landes forest core with 44 %
  mean canopy cover, so it is not only built-up land. K5 failed partly because of it.
- **GLCLU tiles are striped (one row per block),** so windowed reads over HTTP are slow. Download whole tiles in
  parallel and crop at once. One connection ran at 1 MB/s; four ran at about 25 MB/s.
- **Zenodo returns 429** to bursts of COG range requests. Wait 15 s between species files.
- **ARCO-ERA5 chunks are one hour of the whole globe** (about 3.3 MB). A 10-winter climatology at 6-hourly steps
  is about 7,000 chunks and takes about 15 minutes with 16 threads. A gcsfs Python process can hang on exit, so
  scripts end with `os._exit(0)`.
- **Coastal ERA5 cells are partly sea,** so their gusts run high. Klaus's windiest cells are coastal and among the
  least damaged.
- **Copernicus EMS events (Friederike, Darwin, Vaia in Austria)** map only areas of interest. Their FORWIND damage
  shares are too sparse to fit.
- **Convective storms** (Lithuania 2010, Poland 2017, Switzerland 2017) have ERA5 gusts of 10 to 25 m/s against
  station gusts near 30 m/s, with no correlation. They are reported but never used for H1 to H4.
- **Most Meteo-France posts record rain only.** Of 369 posts in the Klaus and Xynthia departements, 58 have a gust
  on the storm day.
- **One airport, two anemometers.** GSOD's Merignac and Meteo-France's Bordeaux-Merignac sit 2 km apart, just
  outside the 1 km duplicate rule, and log 41.2 and 40.9 m/s. Both stay in, as registered.
- **GSOD downloads one file per request.** Fetching about 600 placebo-year station files one by one runs at about
  30 a minute. Twelve threads, writing to a temporary file and renaming, finish in about 3 minutes.

- **EFDA marks whole years as no data** where Landsat coverage was thin (73 % of Slovak forest in 2004). A no-data
  year is unknown, not undisturbed. Requiring five valid prior years cut the at-risk set to a third.
- **EFDA country zips are mostly layers you may not need.** The agent stack and forest mask are about 20 % of each
  zip. Reading the zip's central directory over HTTP and fetching only those members in parallel ranges cut 20 GB
  to about 2 GB.
- **Stand maps date the stands.** A class map of year E hides every stand cleared in or before E. Any calm-year
  comparison that reaches back to E or earlier fakes a height or species effect (round 3, Addendum R3-1).
- **Bonannella has no maritime pine,** so it cannot describe the Landes at all.
- **The GEDI-Landsat height mosaic is one-row strips** spanning 89 degrees of longitude, with no overviews. Reading
  every 20th row is cheap. A windowed read of a block is not.
