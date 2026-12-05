# Data

No data files are stored in this repository. 

## Restricted

| File | Contents | Source |
|---|---|---|
| `rad_pain_obj02_2018_revB.csv` | Patient-level opioid dispensing records used to build the weekly LTOT outcome | IQVIA, under licence |

These data were obtained from IQVIA under licence and cannot be shared or
redistributed by the authors. Researchers may request access directly from
IQVIA, which makes data available to approved researchers at academic pricing
through the IQVIA Institute
(<https://www.iqvia.com/insights/the-iqvia-institute/research-support>).
Access is subject to IQVIA's own approval and licensing terms.

Without this file, `R/01_application.R` and `R/02_loo_comparison.R` cannot be
run. Everything in `R/03_simulation.R` runs without it.

## Publicly available

| File | Contents | Source |
|---|---|---|
| `ZIP_TRACT_122020.xlsx` | HUD ZIP-to-census-tract crosswalk, December 2020, used to apportion tract populations to ZIP3 regions | HUD USPS Crosswalk Files |
| `NC_2016_reduced.xlsx` | North Carolina tract-level population | [Link](https://github.com/evamurphy100/Impact-of-Resource-Accessibility-Disruptions-on-Addiction-Treatments/blob/main/NC_2016_reduced.xlsx)  |
| `nc_soil_2017_2018.Rdata` | Soil moisture and streamflow covariates for North Carolina | [Link](https://github.com/evamurphy100/Impact-of-Resource-Accessibility-Disruptions-on-Addiction-Treatments/blob/main/nc_soil_2017_2018.Rdata) |
