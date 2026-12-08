# Every Tree Breaks at 42: pre-registration, round 4 (confirmatory)

Written 2026-12-07, before any disturbance, height, species, elevation or stand-map value was read for the storms,
regions or questions below.

**What I had seen at the time of writing:**
- All round 1 to 3 results.
- The post-hoc round 3 findings this round sets out to confirm: height odds ratio 2.05 per doubling, spruce vs
  broadleaf 1.72, and the Klaus height profile that falls above 17 m.
- Round 3 crops that overlap a few of the regions and years below: Kyrill (Germany and Czechia, 1997 to 2008) and
  Vaia (Austria, 2008 to 2019). From those I printed only domain-wide yearly disturbance rates, never a rate by
  stand class.

## Why round 4

Round 3's finding, that tall stands and spruce lost more inside the same patch and storm, is post-hoc. Its
registered versions were voided by K1 and K5, and the map-year rule that rescued them was chosen after seeing why.
Round 4 tests that rule, unchanged and fixed in advance, on storms the project has not used. It adds two things:
- a check on whether exposure, not size, explains the height effect
- a French stand map (BD Foret), so the Landes can enter the species test and the Klaus height reversal can be
  examined within pine stands.

## Part A: new storms

### Storms

| Storm | Peak (UTC date) | Countries searched |
|---|---|---|
| Per | 2007-01-14 | Sweden |
| Paula | 2008-01-27 | Austria, Slovenia |
| Emma | 2008-03-01 | Germany, Austria, Czechia, Poland |
| Dagmar | 2011-12-26 | Norway, Sweden, Finland |
| Ivar | 2013-12-13 | Sweden, Norway |
| Herwart | 2017-10-29 | Czechia, Germany, Austria, Poland |
| Burglind | 2018-01-03 | France, Switzerland, Germany |
| Alfrida | 2019-01-02 | Sweden, Finland |
| Sabine | 2020-02-10 | Germany, Czechia, Poland, Austria, Switzerland, France, Belgium, Netherlands, Luxembourg |
| Eunice | 2022-02-18 | United Kingdom, Netherlands, Belgium, Germany, Poland |

**Domain.** Land in the listed countries where the raw ERA5 instantaneous 10 m gust reached >= 25 m/s, between the
day before and the day after the peak. This uses wind only, never damage.

**Exclusions.**
- Pixels north of 65 N. EFDA is known to have commission errors there.
- Any 5 km patch inside a round 1 to 3 storm domain whose damage year lies within 2 years of the new storm's
  damage year. That keeps already-used storm years out.

### Damage year and map years (fixed in advance)

**Damage year D.** The peak's calendar year if the peak falls in January to June, otherwise the next year. This is
set from the date, not from the data. It fixes round 3's Friederike problem, where a rate-based rule chose a
bark-beetle year.

**Height map.** The latest GLCLU epoch (2000, 2005, 2010, 2015, 2020) that is <= Y - 4, where Y is the peak's year.

**Species map.** The latest Bonannella period ending <= Y - 4.

**Calm years.**
- Baseline: Y - 3 to Y - 1. Every one of these lies after both map years.
- Placebo: Y - 1 against Y - 3 and Y - 2.

The rules above give these map years:

| Storm | Y | D | GLCLU epoch | Bonannella period |
|---|---|---|---|---|
| Per | 2007 | 2007 | 2000 | 2000..2002 |
| Paula | 2008 | 2008 | 2000 | 2000..2002 |
| Emma | 2008 | 2008 | 2000 | 2000..2002 |
| Dagmar | 2011 | 2012 | 2005 | 2002..2006 |
| Ivar | 2013 | 2014 | 2005 | 2002..2006 |
| Herwart | 2017 | 2018 | 2010 | 2006..2010 |
| Burglind | 2018 | 2018 | 2010 | 2010..2014 |
| Alfrida | 2019 | 2019 | 2015 | 2010..2014 |
| Sabine | 2020 | 2020 | 2015 | 2010..2014 |
| Eunice | 2022 | 2022 | 2015 | 2014..2018 |

(Ivar and Herwart get older species periods than their neighbours because 2006..2010 ends after 2009 and
2010..2014 ends after 2013.)

**Storms that overlap each other.** Several new storms hit the same forests within a few years (Paula and Emma in
Austria, Herwart, Burglind and Sabine in Germany). So:
- A patch inside two new storm domains whose damage years lie within 2 years of each other is used by neither.
- A baseline or placebo year that is the damage year of any storm from rounds 1 to 4 at that patch is dropped from
  that patch's calm years. A patch left with no calm year is dropped.

### Unit, outcome, model

As in round 3, with these changes:
- **Patches:** 5 km EPSG 3035 cells. Pixels: 30 m EFDA forest, Hansen treecover2000 >= 30 %.
- **At risk:** no EFDA disturbance in the five years before. A no-data year counts as unknown, not disturbed.
- **Primary outcome:** EFDA agents 1, 3 or 4. Secondary: agents 1 and 4.
- **Classes:**
  - height: GLCLU 2 m bins from 6 m
  - species: dominant Bonannella species >= 50 %, grouped as spruce, pine, fir and broadleaf (beech plus oak).
- **Tiny classes:** a class with < 2,000 at-risk pixels in D within a storm is dropped before fitting. This is new;
  it fixes round 3's K3 failure.
- **Model:** fixed-effects logit with patch x period effects absorbed, and class x damage-year interactions.
  - OR_H per doubling of height.
  - OR_SB, spruce vs broadleaf.
- **Pooling:** inverse variance on the log scale.
- **CIs:** a patch bootstrap within storms, 1,000 draws.
- **Eligibility:** a storm enters a contrast with >= 30 patches holding >= 200 at-risk pixels in each compared class
  (for height, below and above the storm's median bin).

### Hypotheses

Verdict rule for every contrast below (95 % CI of the pooled odds ratio):
- Virot if the CI lies inside (0.8, 1.25)
- forestry if it lies wholly above 1.5
- reversed if wholly below 0.8
- inconclusive otherwise.

At least three quarters of the entering storms must point the same way, or the verdict is downgraded to "mixed".

**Q1 (height replicates).** Pooled OR_H on the new storms. **Replication succeeds** only if the verdict is forestry.

**Q2 (species replicates).** Pooled OR_SB on the new storms. **Replication succeeds** only if the verdict is forestry
**and** the leave-one-storm-out pooled estimate without the heaviest storm still has a lower CI bound > 1.0. This
guards against round 3's dependence on Gudrun.

**Q3 (exposure).** Two covariates, both computed within each patch:
- topographic position: elevation minus the mean elevation within 500 m, from Copernicus DEM GLO-30
- log(1 + distance to the nearest non-forest pixel, capped at 300 m), from Hansen treecover2000 and EFDA
  disturbances before Y - 3.

Both are standardised and entered as main effects and x damage-year terms, alongside ln H. Then:
- **Size, not exposure,** if the adjusted OR_H is forestry and keeps >= 70 % of the unadjusted log odds ratio.
- **Exposure explains much of it** if it keeps < 50 %.
- **Partly** in between.

Pooled on the Q1 storms.

**Overall.** Round 3's post-hoc finding counts as confirmed only if Q1 and Q2 both succeed.

## Part B: the Landes with a stand map

BD Foret (IGN, open data) maps forest stands with their species composition.

**Edition rule.** Use BD Foret v2 for Gironde (33), Landes (40) and Lot-et-Garonne (47) if a departement's
photography is from 2008 or earlier. Otherwise use v1 if it is openly downloadable. Otherwise that departement
is out.

**Calm years.** Strictly after the edition's photo year and before 2009, as in Addendum R3-1. If no such year
exists, Part B does not run.

**Q4 (pine vs broadleaf in Klaus).** Pure maritime pine stands vs pure broadleaf stands, as BD Foret's forest-type
codes classify them. Within-patch odds ratio OR_PB, verdict rule as above. Forestry means pine lost more. Damage year
2009, same model.

**Q5 (the Klaus height reversal, two-sided).** OR_H per doubling within pure maritime pine stands only, GLCLU 2005
heights.
- If OR_H > 1 with its CI above 1, round 3's fall above 17 m came from mixing stand types.
- If its CI lies below 1, taller pine really lost less in Klaus.
- Otherwise it is unresolved.

No verdict about Virot is drawn from Q5.

## Kill tests

**K1 (placebo).** Placebo year Y - 1 against Y - 3 and Y - 2. If a pooled placebo odds ratio has the same sign as the
real one and >= 50 % of its log size, that contrast is void.

**K2 (height legend).** GLCLU vs a reference height on stable forest (Hansen no loss through the reference year):
- GEDI-Landsat 2019 below 52 N
- ETH global canopy height 2020 (Lang et al. 2023) at or above 52 N.

Pass if Spearman >= 0.5 and median absolute difference <= 5 m. A storm that fails leaves Q1 and Q3. If the ETH map
cannot be downloaded, storms above 52 N leave Q1 and Q3, as in round 3.

**K3 (recovery).** On the real structure of the Q1 and Q2 storms, 100 runs each:
- Planted OR_H = 2: recovered within +-20 % in >= 90 % of runs.
- Planted OR_H = 1: CI covers 1 in >= 90 %.
- Planted OR_SB = 1: CI covers 1 in >= 90 %.
- Planted OR_H = 2 with an exposure effect added and correlated with height, as observed: adjusted OR_H recovered
  within +-20 % in >= 90 %.

CIs are cluster-robust over patches. A failure voids the matching hypothesis.

**K4 (storm visible).** The disturbance rate in D must be >= 2x the mean of the baseline years, or the storm is
dropped. If fewer than 3 storms remain for a contrast, its replication test is not run (reported as "not testable").

**K5 (legends).**
- Bonannella: each compared class must be >= 5 % of species-classified forest in a storm domain, or that storm
  leaves the contrast.
- BD Foret (Part B): pure maritime pine must be >= 60 % of the classified forest in Landes departement stands, or
  Part B is void.

**K6 (patch size).** Pooled OR_H and OR_SB at 2, 5 and 10 km within 15 % of each other, or the verdict carries a
scale caveat.

**K7 (pulse, not wave).** A storm makes a pulse; a bark-beetle or harvest wave grows over years. For each storm,
the spruce contrast in D + 1 is estimated with the same baseline. Storms where D + 1 exceeds D are flagged.
- Q2 is reported with and without the flagged storms.
- Replication must hold in both. If every storm is flagged, Q2 is not testable.

## What would change my mind

- **Q1 fails** (inconclusive or Virot on new storms): round 3's height effect was specific to those storms, or to
  the post-hoc rule.
- **Q3 lands at "exposure explains much of it":** "tall stands lose more" is mostly "exposed stands lose more", and
  Virot's mechanics survive in spirit.
- **Q2 passes only with the flagged storms included:** the spruce effect is beetle, not wind.
