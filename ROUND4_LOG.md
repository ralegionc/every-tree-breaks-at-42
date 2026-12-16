# Round 4 run log

Choices the pre-registration left open, written down on 2026-12-08 before any round 4 disturbance rate, contrast
or covariate was computed.

## Domains and patches

- ERA5 gust: the hourly instantaneous 10 m gust from the ARCO-ERA5 store. The window runs from 00 UTC the day before
  the peak to 23 UTC the day after. Every 0.25 degree cell with a maximum >= 25 m/s counts as windy.
- Domain: Natural Earth admin-1 land of the listed countries, intersected with the windy cells, south of 65 N.
- A 5 km patch is inside a domain when its centre is. Pixels must also fall inside the domain polygon.
- Damage year of an earlier storm (rounds 1 to 3) uses the same date rule as round 4 (January to June -> Y, July to
  December -> Y+1).
  - Gudrun 2005, Tatra 2005, Kyrill 2007, Klaus 2009, Xynthia 2010, Darwin 2014, Xavier 2018, Friederike 2018,
    Vaia 2019, LT2010 2011, PL2017 2018, CH2017 2018.
  - Domains are the round 1 admin domains.
- Patches kept after the overlap rules (`src/r4_overlap.py`):

  | Storm | Patches kept |
  |---|---|
  | Emma | 18,396 |
  | Eunice | 13,282 |
  | Dagmar | 5,707 |
  | Herwart | 3,266 |
  | Burglind | 2,510 |
  | Sabine | 2,380 |
  | Alfrida | 683 |
  | Per | 379 |
  | Paula | 208 |
  | Ivar | 18 |

  Ivar is nearly emptied by Dagmar (same forests, damage years 2014 and 2012).

## Pixels and covariates

- Processing runs in 50 km blocks with a 600 m margin, on the 30 m EPSG 3035 grid.
- Topographic position (TPI): Copernicus GLO-30 elevation (bilinear onto the 30 m grid) minus its mean over a
  500 m radius disc.
- Edge distance:
  - It is the Euclidean distance from the pixel to the nearest non-forest pixel, capped at 300 m.
  - Non-forest means Hansen treecover2000 < 30, or an EFDA disturbance (agents 1 to 4) in Y-8 to Y-4, the five
    years before the baseline. Older disturbances are taken as regrown.
- Covariates are stored as sums within 1 km cell x height bin x TPI bin x edge bin cells. The model uses each
  aggregated row's mean, standardised within the storm (pixel weighted).
  - TPI bin edges: -20, -10, -5, -2, 2, 5, 10, 20 m.
  - Edge bins: 30 | 42-60 | 67-90 | 95-150 | 150-299 | 300 m.
  - Within a bin the covariate keeps its exact mean, so the only loss is mixing within a cell.
- Pixels with no DEM value are left out of the height table only.

## Part B (BD Foret)

- Editions available for Gironde (33), Landes (40) and Lot-et-Garonne (47): v1 and v2.
  - v2 photo years from the delivery metadata: 2010-2013 (33), 2010-2012 (40), 2010-2014 (47). All are after
    2008, so v2 is out.
  - v1 is openly downloadable. Its reference-year field ANREF reads 1995 (33), 1997 (40) and 1997 (47), so v1 is
    used for all three.
  - The v1 delivery XML for Landes gives a 2010-2012 extent, which contradicts its own ANREF field. ANREF is taken
    as the photo year because it is stored on every polygon.
- Calm years 2006 to 2008 are all after 1997.
- Class rules, applied to the v1 LIBELLE text (accents removed, lower case):
  - pure maritime pine: contains "pin maritime" and none of "melange", "mixte", "ouverte"
  - pure broadleaf: contains one of "feuillus", "chene", "taillis", "peupleraie" and none of "pin", "conifer",
    "mixte", "ouverte"
  - everything else is unclassified
- Part B domain: the three departements inside the round 1 Klaus domain, on the round 3 Klaus EFDA, Hansen and
  GLCLU 2005 crops.
- K5 for BD Foret: pure maritime pine area / area of all forest classes (all labels except "lande" and
  "inculte ou friche") in the Landes v1 map.

## Analysis details

- A height-bin or species class with < 2,000 at-risk pixels in D within a storm is dropped before fitting.
- The unadjusted height model sums rows over the covariate bins (an exact aggregation, since the covariates are not
  in that model).
- K2 compares GLCLU with GEDI-Landsat 2019 where latitude < 52 and with ETH 2020 where latitude >= 52, on stable
  forest. Stable forest means no EFDA disturbance in any stored year, which stands in for "Hansen no loss" because
  the Hansen loss layer was not fetched for round 4.
