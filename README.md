# Evacuation, Displacement, and Medication Access

Code for *Evacuation, Displacement, and Medication Access: Analysis of
Hurricane Florence on Long-Term Opioid Therapy*.

The paper estimates the effect of the Hurricane Florence evacuation orders of
September 2018 on weekly opioid dispensing to patients on long-term opioid
therapy across North Carolina three-digit ZIP code regions. It uses a
hierarchical Bayesian synthetic control model that decomposes each region's
treatment effect into the proportion of its population displaced and a
coefficient for how strongly displacement affected dispensing.

## What can and cannot be reproduced

The outcome data are licensed from IQVIA and cannot be shared, so the
application cannot be rerun from this repository alone. The methodological
results can.

| | Runs without the licensed data |
|---|---|
| Simulation study (`R/03_simulation.R`) | Yes, in full |
| Model code (`stan/`) | Yes |
| Application (`R/01_application.R`) | No |
| Model comparison (`R/02_loo_comparison.R`) | No, needs the fitted models |

The construction of the displaced proportions uses publicly available inputs
(the HUD ZIP-to-tract crosswalk, population figures, the evacuation orders, and
post-hurricane business recovery figures), so that part of
`R/01_application.R` can be checked against the manuscript's supplement
without the IQVIA data.

## Requirements

R, with `cmdstanr` and a working CmdStan installation, plus `dplyr`, `tidyr`,
`tidyverse`, `purrr`, `stringr`, `readxl`, `lubridate`, `ISOweek`, `ggplot2`,
`sf`, `tigris`, `terra`, `tidycensus`, `posterior` and `loo`.

The application script also uses `sc.interface`, which wraps the Stan models.

## Data availability

The data that support the findings of this study were obtained from IQVIA under
licence and are not publicly available. The authors are not permitted to share
or redistribute these data. Researchers may request access directly from IQVIA,
which makes data available to approved researchers at academic pricing through
the IQVIA Institute
(<https://www.iqvia.com/insights/the-iqvia-institute/research-support>).
Access is subject to IQVIA's own approval and licensing terms.

## Citation

TODO: add the citation once the paper has a DOI or preprint link.


