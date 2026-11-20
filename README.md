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

See `data/README.md` for how to request the restricted data.

## Layout

```
R/
  01_application.R      data preparation, exposure construction, model fitting, figures
  02_loo_comparison.R   approximate leave-one-out comparison of the three models
  03_simulation.R       simulation study (self-contained)
stan/
  sc_stan.stan                        proposed hierarchical decomposition model
  sc_stan_kappa_sens.stan             sensitivity to the prior on kappa
  sc_stan_hierarchical_reparam.stan   reparameterised hierarchical version
  sc_stan_spillover.stan              spillover extension
data/                   not tracked; see data/README.md
figures/                output, not tracked
```

## Requirements

R, with `cmdstanr` and a working CmdStan installation, plus `dplyr`, `tidyr`,
`tidyverse`, `purrr`, `stringr`, `readxl`, `lubridate`, `ISOweek`, `ggplot2`,
`sf`, `tigris`, `terra`, `tidycensus`, `posterior` and `loo`.

The application script also uses `sc.interface`, which wraps the Stan models.

Run the scripts from the top level of the repository.

## Known gaps

These are listed here rather than left for a reader to discover.

- `stan/sc_stan_no_decomp.stan` is referenced by `R/01_application.R` and
  `R/03_simulation.R` but is not yet in this repository. It needs to be added.
- `R/03_simulation.R` carries a `TODO` where the disruption trajectory supplied
  to the model is set. The placeholder values there should be replaced with the
  values used in the application, which are reported in the supplement.
- The figure comparing ZIP3s 279 and 285 in the paper is not produced by
  `R/01_application.R`, which writes only the 278 and 284 panel. The code for
  the second panel needs to be added.
- `R/01_application.R` writes `delta_vs_beta_278_284.pdf` twice, at two
  different points. One of those is likely meant to be a different file.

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


