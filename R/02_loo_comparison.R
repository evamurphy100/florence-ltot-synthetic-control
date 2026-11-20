# ============================================================================
# LOO model comparison for the Florence application
#
# Computes the pointwise log-likelihood for the three fitted models
# (proposed, static, no decomposition) from the EXISTING posterior draws,
# using cmdstanr's generate_quantities() -- no refitting needed --
# and compares them with LOO.
# ============================================================================

library(cmdstanr)
library(posterior)
library(loo)

# Folder containing stan_sc_florence.rds, stan_sc_static.rds,
# stan_sc_no_decomp.rds AND their CmdStan CSV files
# Run this script from the top level of the repository.

stan_dir <- "stan"

# ----------------------------------------------------------------------------
# 1. Make copies of both Stan models with log_lik added
# ----------------------------------------------------------------------------
add_loglik <- function(in_file, out_file) {
  l  <- readLines(in_file)
  gq <- grep("^generated quantities \\{", l)
  if (length(gq) != 1) stop("Could not find the generated quantities block in ", in_file)
  ll_code <- c(
    "  // Pointwise log-likelihood (added for LOO)",
    "  matrix[T_times, N_units] log_lik;",
    "  for (n in 1:N_units) {",
    "    vector[T_times] mean_n = unit_intercept[n] + delta[:,n]",
    "                             + regression_component[:,n] + latent_component[:,n];",
    "    real sd_n = sqrt(1 - frac_var_latent);",
    "    for (t in 1:T_times)",
    "      log_lik[t, n] = normal_lpdf(Y_obs_scaled[t, n] | mean_n[t], sd_n);",
    "  }"
  )
  writeLines(append(l, ll_code, after = gq), out_file)
}

add_loglik(file.path(stan_dir, "sc_stan.stan"),
           file.path(stan_dir, "sc_stan_loglik.stan"))
add_loglik(file.path(stan_dir, "sc_stan_no_decomp.stan"),
           file.path(stan_dir, "sc_stan_no_decomp_loglik.stan"))

mod_full_ll     <- cmdstan_model(file.path(stan_dir, "sc_stan_loglik.stan"),
                                 stanc_options = list("O1"))
mod_nodecomp_ll <- cmdstan_model(file.path(stan_dir, "sc_stan_no_decomp_loglik.stan"),
                                 stanc_options = list("O1"))

# ----------------------------------------------------------------------------
# 2. Load each original fit (from its CSV files) and its data
# ----------------------------------------------------------------------------
load_fit <- function(rds_file) {
  obj   <- readRDS(rds_file)
  fit   <- if (inherits(obj, "CmdStanMCMC")) obj else obj$st_fit$posterior
  files <- file.path(getwd(), basename(fit$runset$output_files()))
  if (!all(file.exists(files))) stop("CSV files not found for ", rds_file)
  list(fit = as_cmdstan_fit(files), obj = obj)
}

fl <- load_fit("stan_sc_florence.rds")
st <- load_fit("stan_sc_static.rds")
nd <- load_fit("stan_sc_no_decomp.rds")

data_fl <- fl$obj$st_fit$meta$stan_data
data_st <- st$obj$st_fit$meta$stan_data
data_nd <- data_fl   # same data; mu_p is not used by the no-decomposition model

# ----------------------------------------------------------------------------
# 3. Compute log_lik from the existing draws
# ----------------------------------------------------------------------------
gq_fl <- mod_full_ll$generate_quantities(fitted_params = fl$fit, data = data_fl)
gq_st <- mod_full_ll$generate_quantities(fitted_params = st$fit, data = data_st)
gq_nd <- mod_nodecomp_ll$generate_quantities(fitted_params = nd$fit, data = data_nd)

# ----------------------------------------------------------------------------
# 4. LOO for each model and comparison
# ----------------------------------------------------------------------------
get_loo <- function(gq) {
  ll <- gq$draws("log_lik")
  loo(ll, r_eff = relative_eff(exp(ll)))
}

loo_fl <- get_loo(gq_fl)
loo_st <- get_loo(gq_st)
loo_nd <- get_loo(gq_nd)

print(loo_fl)
print(loo_st)
print(loo_nd)

comparison <- loo_compare(list(Proposed           = loo_fl,
                               Static             = loo_st,
                               `No decomposition` = loo_nd))
print(comparison)

saveRDS(list(loo_fl = loo_fl, loo_st = loo_st, loo_nd = loo_nd,
             comparison = comparison),
        "loo_results.rds")
