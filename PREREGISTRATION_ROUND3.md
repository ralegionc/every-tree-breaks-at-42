# Every Tree Breaks at 42: pre-registration, round 3 (same wind, different trees)

Written 2026-12-07, before any European Forest Disturbance Atlas (EFDA) pixel was opened.
Known at the time of writing: the round 1 and round 2 results (README), the EFDA metadata on Zenodo (layers,
agent codes, projection, file sizes), and the GEDI canopy height map's documented range (52 N to 52 S). No
disturbance, height or species value has been tabulated by stand class for this round.

## Why round 3

Rounds 1 and 2 needed a number for the wind each forest felt, and neither had one. Reanalysis cells average over
25 km, and anemometers sit on airfields and dunes. Both rounds failed for the threshold, but it is hard to tell how
much of that comes from the wind measure.

Virot et al. make two claims. One is a number (about 42 m/s). The other is universality: the critical wind is
nearly the same whatever the tree's size or species. The second can be tested without measuring the wind. Stands a
few km apart felt roughly the same storm, so within a small patch, tall and short stands and spruce and broadleaf
stands faced the same gust. If the threshold is universal, they should lose the same share. If the foresters are
right, tall stands and spruce lose more.

What this round does not test: the value 42 m/s itself. What it tests is the operational content of
universality: same storm gust in the same place, same damage, whatever the trees.

## Data

- **Damage: EFDA v2.1.1** (Viana-Soto and Senf, Zenodo 13333034, CC BY 4.0). Annual 30 m Landsat disturbance maps,
  1985 to 2023, EPSG 3035, with an annual agent stack: wind/bark beetle (1), fire (2), harvest (3), mixed (4).
  Countries downloaded one at a time, cropped to the round 1 storm boxes, zip deleted (D: has 27 GB free; the
  needed zips are about 18 GB in total).
- **Pre-storm height:** GLAD GLCLU height classes for the epoch before each storm (round 1 decoding:
  value - 22 m for codes 25 to 48 and value - 122 for 125 to 148). Validated by K2 before use.
- **Height check:** GLAD Potapov et al. 2020 global canopy height 2019 (GEDI and Landsat, 30 m), which covers only
  up to 52 N.
- **Species:** Bonannella et al. 2022 realized-distribution probabilities at full 30 m resolution (not the 960 m
  overview of rounds 1 and 2), for the period that ends before each storm. Species: Norway spruce, Scots pine,
  silver fir, beech, pedunculate oak.
- **Forest mask:** Hansen treecover2000 >= 30 %, as in round 1.
- **Storms:** the nine main storms of round 1, inside their round 1 domains (admin-1 regions). EFDA countries are
  those that intersect each domain.

## Unit and periods

A **patch** is a 5 x 5 km cell of the EPSG 3035 grid (2 and 10 km as checks). Inside a patch, every 30 m forest
pixel is assigned a height class and a species class.

- **Height class:** pre-storm GLCLU height in 2 m bins from 6 to 30 m, plus one bin above 30 m. Pixels below 6 m are
  dropped.
- **Species class:** the species with the highest probability, if that probability is >= 50 %. Spruce, pine, fir,
  and broadleaf (beech plus oak). Other pixels are dropped from the species test only.

**Damage year D.** Either the storm's calendar year Y or Y + 1, whichever has the higher domain-wide EFDA
disturbance rate. This is chosen from domain totals before any class contrast is computed.

**Baseline years.** Y - 3 to Y - 1, with no storm.

**At risk.** A pixel is at risk in year t if EFDA shows no disturbance in t - 5 to t - 1.

**Outcome.**
- Primary: EFDA disturbance with any agent except fire (1, 3 or 4) in that year. Harvest is kept because salvage
  logging of windthrow can be labelled harvest.
- Secondary: agents 1 and 4 only.

## Model

Counts are aggregated to patch x class x period (period = damage year or baseline). Binomial GLM with patch x period
fixed effects, class main effects and a class x damage-year interaction. The interaction is a
difference-in-differences: how much more one class is disturbed than another in the storm year, beyond how it
differed in the calm years before. Ordinary harvest preferences (spruce is cut more) are removed this way.

- **Height:** class replaced by ln(height). Reported as the odds ratio per doubling of height, OR_H.
- **Species:** spruce vs broadleaf (OR_SB) and spruce vs pine (OR_SP), each vs the reference class.

Each storm is fitted separately, then pooled by inverse variance on the log scale. CIs come from a cluster bootstrap
that resamples patches within storms, 1,000 draws. A storm enters a contrast if it has >= 30 patches holding
>= 200 at-risk pixels in each of the two classes being compared.

## Hypotheses

**P1 (height).** Pooled OR_H per doubling, damage year, primary outcome:
- Virot if the 95 % CI lies inside (0.8, 1.25)
- forestry if the CI lies wholly above 1.5
- reversed if wholly below 0.8
- otherwise inconclusive.

Gudrun is excluded from the primary P1 because its height cannot be checked (K2), and is reported separately.

**P2 (species).** Pooled OR_SB (spruce vs broadleaf), same rule and bounds as P1. OR_SP (spruce vs pine) is reported
by the same rule as a second contrast.

**P3 (consistency).** In each verdict, the storm-level estimates must point the same way (OR above 1 or below 1)
in at least three quarters of the storms that enter. Otherwise the pooled verdict is downgraded to "mixed".

**Universality is supported** only if P1 and P2 both give Virot. **The forestry view is supported** if both give
forestry.

## Kill tests

**K1 (placebo storm).** Rerun the full model with a fake damage year Y - 2 and baseline Y - 5 to Y - 3. If the
placebo interaction for height or spruce has the same sign as the real one and >= 50 % of its size, that contrast is
attributed to background disturbance (beetle, harvest), not the storm, and its verdict is void.

**K2 (height legend).** On pixels below 52 N with no EFDA disturbance between the GLCLU epoch and 2019, GLCLU
pre-storm height vs GEDI-Landsat 2019 height: Spearman >= 0.5 and median absolute difference <= 5 m, per storm
domain. A storm that fails is dropped from P1.

**K3 (recovery).** Plant a known law on the real pixel structure:
- Each patch's baseline and storm-year rates are drawn from its observed domain-level rates.
- Damage is placed in 3 x 3 pixel blocks, so stands fall together.
- Planted values: OR_H = 2 per doubling, OR_SB = 1.

Over 100 runs, the pipeline must:
- recover OR_H within +-20 % in >= 90 % of runs
- give an OR_SB CI that contains 1 in >= 90 % of runs
- with OR_H = 1 planted, give an OR_H CI that contains 1 in >= 90 % of runs.

**K4 (EFDA sees the storm).** In each storm domain, the damage-year disturbance rate must be >= 2 x the mean of the
baseline years. A storm that fails is dropped. In the Landes, the per-patch EFDA damage share must correlate with
FORWIND (IGN) at r >= 0.5.

**K5 (species legend).** In the Landes, >= 60 % of species-classified forest pixels must be pine and <= 5 % spruce
(the Landes is a maritime pine plantation). If this fails, the species map is not trusted at 30 m and P2 is void.

**K6 (patch size).** Pooled OR_H and OR_SB at 2, 5 and 10 km patches must agree within 15 % of each other. If they
do not, the verdict carries a scale caveat.

## Exploratory, not tested

- The same contrasts on the secondary outcome (agents 1 and 4 only), and with D and D + 1 combined.
- Whether the height and species contrasts shrink in patches where most forest fell (saturation), which would hide
  differences in the worst-hit places.
- Gudrun's height contrast, flagged as unvalidated.

## What would change my mind about each outcome

- **A Virot verdict** would be weakened if K1 shows that the storm-year contrast is about the same in calm years.
  That would mean the method cannot see class differences at all.
- **A forestry verdict** would be weakened if the effect sits only in the secondary outcome and vanishes once harvest
  labels are included. That would point to salvage logging choosing tall spruce stands, not the wind.

## Addendum R3-1 (post-hoc, written 2026-12-07 after the registered run)

Everything in this addendum was decided after seeing the registered results. Results that use it are labelled
post-hoc in the README.

**1. Map-year artefact.** Stand classes come from maps of a fixed year: the GLCLU height epoch and the end year of
the Bonannella species period. A stand disturbed in or before that year shows up on the map as cleared, short, or with
no dominant species. It drops out of its class, so in those years tall and spruce stands look almost never disturbed.
Any year at or before the map year therefore inflates the storm-year contrast and the placebo alike. This affects:
- the registered baselines of Kyrill (height, map year 2005), Friederike and Vaia (height, 2015), and Gudrun,
  Tatra, Kyrill and Klaus (species)
- every registered placebo window.

The registered K1 caught it, which is what K1 is for.

**Fix.** Use only years strictly after the map year.
- Damage year: as registered.
- Baseline: the registered years Y - 3 to Y - 1, minus any at or before the map year.
- Placebo: the last calm year Y - 1 against the clean calm years before it.
- A storm without a clean baseline year leaves that contrast.

Verdict rules, bounds, bootstrap and every other kill test are unchanged.

**2. K5 could never pass.** The Bonannella atlas maps 16 species and maritime pine (*Pinus pinaster*), the Landes
tree, is not among them. In the Landes the map leaves the pine unclassified and calls the few classified pixels
broadleaf. K5 therefore failed by its letter, and P2 is void under the registration. Klaus never entered P2 (too
little spruce), so the species contrasts come from Sweden, Slovakia, Germany and Italy, where the compared species are
mapped. They are reported as post-hoc, with that caveat.

**3. Fit stability.** The registered run's placebo fits diverged for Kyrill and Friederike (odds ratio of infinity)
because of the artefact in point 1. The fitting routine now caps each Newton step and flags quasi-separation as "no
finite estimate". The registered analysis was rerun with this routine. Converged estimates are unchanged.

**4. K3 confidence intervals.** K3 uses cluster-robust (patch) sandwich intervals instead of a bootstrap in each of
100 runs. On Tatra the sandwich SE (0.284) matched the bootstrap SD (0.299).
