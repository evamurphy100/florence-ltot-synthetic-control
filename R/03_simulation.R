# ============================================================================
# Simulation study: hierarchical Bayesian synthetic control (Florence paper)
#
# Usage on the HPC:
#   Rscript simulation_hpc.R run 1      # run scenario 1 (all reps)
#   Rscript simulation_hpc.R run 2
#   Rscript simulation_hpc.R run 3
#   Rscript simulation_hpc.R combine    # after all runs finish: build metrics
#
# With a SLURM array job (--array=1-3), you can call
#   Rscript simulation_hpc.R run
# and the scenario is taken from SLURM_ARRAY_TASK_ID.
#
# Each replicate is saved to its own file as soon as it finishes, so a job
# that is stopped can be resubmitted and will skip replicates already done.
# ============================================================================

suppressPackageStartupMessages({
  library(cmdstanr)
  library(dplyr)
  library(tidyr)
  library(posterior)
})

# ----------------------------------------------------------------------------
# 0. Settings (EDIT HERE)
# ----------------------------------------------------------------------------

# Paths
stan_file_full     <- "stan/sc_stan.stan"
stan_file_nodecomp <- "stan/sc_stan_no_decomp.stan"
out_dir            <- "sim_output"          # results are written here
# set_cmdstan_path("/path/to/cmdstan")      # uncomment if needed on the HPC

# Simulation size
N_reps <- 100

# Sampler settings (same as the original simulation; adjust if desired)
n_chains      <- 2
iter_warmup   <- 300
iter_sampling <- 700
adapt_delta   <- 0.95
max_treedepth <- 12

# Design
N_units      <- 18
N_treated    <- 4
T_times      <- 28
treated_time <- 22
K_latent     <- 4
T_treated    <- T_times - treated_time + 1

# True parameters
p_true     <- c(0.25, 0.40, 0.70, 0.45)
phi_true   <- c(0.6, 0.7, 0.5, 0.8)
sigma_true <- c(0.3, 0.2, 0.4, 0.25)     # marginal SDs of the beta processes
beta0_true <- c(-2.0, -1.5, -3.0, -2.5)  # long-run means of the beta processes
gamma_true <- 0.45
d_true     <- exp(-gamma_true * (seq_len(T_treated) - 1))

# Disruption trajectory supplied to the model (d_tilde_t).
# TODO: replace with the d_tilde_t values used in the application
#       (from stan_sc_florence$st_fit$meta$stan_data$mu_p, divided by week 1).
d_prior_florence <- c(1.000, 0.677, 0.426, 0.273, 0.103, 0.069, 0.069)

# Misspecified evacuated proportions supplied to the model (drawn once)
set.seed(456)
p_prior_small  <- pmin(pmax(p_true * runif(N_treated, 0.95, 1.05), 0.01), 0.99)
p_prior_medium <- pmin(pmax(p_true * runif(N_treated, 0.80, 1.20), 0.01), 0.99)

scenarios <- list(
  list(name = "Small misspecification",
       p_prior = p_prior_small,  d_prior = d_prior_florence),
  list(name = "Medium misspecification",
       p_prior = p_prior_medium, d_prior = d_prior_florence),
  list(name = "Static prior",
       p_prior = p_prior_small,  d_prior = rep(1, T_treated))
)

# ----------------------------------------------------------------------------
# 1. Data generation
# ----------------------------------------------------------------------------

generate_beta <- function(T, phi, sigma, beta0) {
  beta <- numeric(T)
  beta[1] <- beta0 + rnorm(1, 0, sigma)
  for (t in 2:T) {
    beta[t] <- phi * beta[t - 1] + (1 - phi) * beta0 +
      rnorm(1, 0, sigma * sqrt(1 - phi^2))
  }
  beta
}

generate_data <- function() {
  N_control <- N_units - N_treated

  p_it_true    <- outer(d_true, p_true)
  beta_it_true <- sapply(seq_len(N_treated), function(n)
    generate_beta(T_treated, phi_true[n], sigma_true[n], beta0_true[n]))
  delta_it_true <- beta_it_true * p_it_true

  Lambda <- matrix(rnorm(N_units * K_latent), nrow = N_units, ncol = K_latent)
  for (k in seq_len(K_latent)) {
    if (k > 1) Lambda[1:(k - 1), k] <- 0
    Lambda[k, k] <- abs(Lambda[k, k])
  }
  F_t     <- matrix(rnorm(T_times * K_latent), nrow = T_times, ncol = K_latent)
  epsilon <- matrix(rnorm(T_times * N_units, 0, 0.1), nrow = T_times, ncol = N_units)
  Y       <- F_t %*% t(Lambda) + epsilon

  treated_cols <- (N_control + 1):N_units
  for (n in seq_len(N_treated)) {
    Y[treated_time:T_times, treated_cols[n]] <-
      Y[treated_time:T_times, treated_cols[n]] + delta_it_true[, n]
  }

  list(Y = Y, delta_true = delta_it_true)
}

# ----------------------------------------------------------------------------
# 2. Stan data
# ----------------------------------------------------------------------------

format_stan_data <- function(Y, p_prior, d_prior) {
  treated_units <- (N_units - N_treated + 1):N_units
  mu_p <- pmin(pmax(outer(d_prior, p_prior), 0.001), 0.999)

  list(
    Y_obs                      = Y,
    N_units                    = N_units,
    T_times                    = T_times,
    K_latent                   = K_latent,
    L_covars                   = 0,
    X                          = array(dim = c(N_units, T_times, 0)),
    treated_time               = treated_time,
    N_treated                  = N_treated,
    treated_units              = treated_units,
    causal_effects_prior_scale = 2,
    unit_intercept_prior_scale = 1,
    unit_coefs_sd_prior_scale  = numeric(0),
    time_coefs_sd              = numeric(0),
    phi_latent_lb              = 0,
    phi_latent_ub              = 0.99999,
    phi_zeta_lb                = numeric(0),
    phi_zeta_ub                = numeric(0),
    lambda_ub                  = 0.999,
    lambda_lb                  = 0,
    T_treated_data             = T_treated,
    mu_p                       = mu_p,
    cov_eff_re_df              = 5,
    cov_eff_re_S               = diag(N_treated),
    include_intercepts         = 1,
    include_time_coefs         = 0,
    include_unit_coefs         = 0,
    include_ce_random_effects  = 0,
    zap                        = 0,
    hierarchical_delta         = 1,
    t_df                       = 0
  )
}

# ----------------------------------------------------------------------------
# 3. Fitting and extraction
# ----------------------------------------------------------------------------

fit_model <- function(model, stan_data, seed, csv_dir) {
  tryCatch(
    model$sample(
      data            = stan_data,
      chains          = n_chains,
      parallel_chains = n_chains,
      iter_warmup     = iter_warmup,
      iter_sampling   = iter_sampling,
      adapt_delta     = adapt_delta,
      max_treedepth   = max_treedepth,
      seed            = seed,
      output_dir      = csv_dir,
      refresh         = 0,
      show_messages   = FALSE
    ),
    error = function(e) {
      message("Model fitting failed: ", conditionMessage(e))
      NULL
    }
  )
}

# Weekly posterior summaries + truth + diagnostics, one row per week x unit
extract_raw <- function(fit, delta_true) {
  if (is.null(fit)) return(NULL)

  draws <- fit$draws("causal_effects_scaled")
  summ  <- summarise_draws(
    draws, mean, sd,
    ~quantile2(.x, probs = c(0.025, 0.05, 0.95, 0.975)),
    "rhat", "ess_bulk", "ess_tail"
  )
  diag <- fit$diagnostic_summary(quiet = TRUE)

  summ |>
    mutate(
      week     = as.integer(sub(".*\\[(\\d+),(\\d+)\\]", "\\1", variable)),
      col      = as.integer(sub(".*\\[(\\d+),(\\d+)\\]", "\\2", variable)),
      true_val = delta_true[cbind(week, col)],
      n_div    = sum(diag$num_divergent),
      n_maxtd  = sum(diag$num_max_treedepth),
      min_ebfmi = min(diag$ebfmi)
    ) |>
    select(week, col, true_val, mean, sd, q2.5, q5, q95, q97.5,
           rhat, ess_bulk, ess_tail, n_div, n_maxtd, min_ebfmi)
}

# ----------------------------------------------------------------------------
# 4. Run one scenario
# ----------------------------------------------------------------------------

run_scenario <- function(s) {
  scenario <- scenarios[[s]]
  scen_dir <- file.path(out_dir, paste0("scenario", s))
  csv_dir  <- file.path(scen_dir, "csv_tmp")
  dir.create(csv_dir, recursive = TRUE, showWarnings = FALSE)

  message("Compiling models...")
  model_full     <- cmdstan_model(stan_file_full,     stanc_options = list("O1"))
  model_nodecomp <- cmdstan_model(stan_file_nodecomp, stanc_options = list("O1"))

  message("=== Scenario ", s, ": ", scenario$name, " === ", format(Sys.time()))

  for (rep in seq_len(N_reps)) {
    rep_file <- file.path(scen_dir, sprintf("rep_%03d.rds", rep))
    if (file.exists(rep_file)) next   # already done (allows resubmitting)

    message("Replicate ", rep, "/", N_reps, " - ", format(Sys.time()))

    # Same seed per replicate in every scenario, so all scenarios use
    # the same 100 simulated datasets
    set.seed(rep)
    sim <- generate_data()

    data_full   <- format_stan_data(sim$Y, scenario$p_prior, scenario$d_prior)
    data_static <- format_stan_data(sim$Y, scenario$p_prior, rep(1, T_treated))

    fit_full     <- fit_model(model_full,     data_full,   seed = 10000 + rep, csv_dir)
    fit_static   <- fit_model(model_full,     data_static, seed = 20000 + rep, csv_dir)
    fit_nodecomp <- fit_model(model_nodecomp, data_full,   seed = 30000 + rep, csv_dir)

    res <- bind_rows(
      extract_raw(fit_full,     sim$delta_true) |> mutate(model = "Proposed"),
      extract_raw(fit_static,   sim$delta_true) |> mutate(model = "Static"),
      extract_raw(fit_nodecomp, sim$delta_true) |> mutate(model = "No decomposition")
    ) |>
      mutate(rep = rep, scenario = scenario$name, scenario_id = s)

    saveRDS(res, rep_file)

    # Remove CmdStan CSV files to save disk space
    unlink(list.files(csv_dir, full.names = TRUE))
  }

  message("Scenario ", s, " complete: ", format(Sys.time()))
}

# ----------------------------------------------------------------------------
# 5. Combine results and compute metrics
# ----------------------------------------------------------------------------

combine_results <- function() {
  files <- list.files(out_dir, pattern = "^rep_\\d+\\.rds$",
                      recursive = TRUE, full.names = TRUE)
  raw <- bind_rows(lapply(files, readRDS))
  saveRDS(raw, file.path(out_dir, "sim_raw_all.rds"))

  message("Replicates per scenario and model:")
  print(raw |> distinct(scenario, model, rep) |> count(scenario, model))

  metrics <- raw |>
    group_by(scenario, model, col) |>
    summarise(
      bias      = mean(mean - true_val),
      rmse      = sqrt(mean((mean - true_val)^2)),
      mae       = mean(abs(mean - true_val)),
      rel_error = sum(abs(mean - true_val)) / sum(abs(true_val)),
      cov90     = mean(q5   <= true_val & true_val <= q95),
      cov95     = mean(q2.5 <= true_val & true_val <= q97.5),
      width90   = mean(q95   - q5),
      width95   = mean(q97.5 - q2.5),
      n_reps    = n_distinct(rep),
      .groups   = "drop"
    ) |>
    mutate(p_true = p_true[col]) |>
    arrange(scenario, p_true, model)

  saveRDS(metrics, file.path(out_dir, "sim_metrics.rds"))
  write.csv(metrics, file.path(out_dir, "sim_metrics.csv"), row.names = FALSE)

  # Convergence summary across all fits
  conv <- raw |>
    group_by(scenario, model) |>
    summarise(
      max_rhat         = max(rhat, na.rm = TRUE),
      min_ess_bulk     = min(ess_bulk, na.rm = TRUE),
      fits_with_div    = n_distinct(rep[n_div > 0]),
      fits_low_ebfmi   = n_distinct(rep[min_ebfmi < 0.3]),
      .groups = "drop"
    )
  saveRDS(conv, file.path(out_dir, "sim_convergence.rds"))

  print(metrics, n = Inf)
  print(conv)
  invisible(metrics)
}

# ----------------------------------------------------------------------------
# 6. Command-line entry point
# ----------------------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args) >= 1) args[1] else "run"

if (mode == "run") {
  s <- if (length(args) >= 2) as.integer(args[2]) else
         as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", unset = NA))
  if (is.na(s)) {
    for (s in seq_along(scenarios)) run_scenario(s)
  } else {
    run_scenario(s)
  }
} else if (mode == "combine") {
  combine_results()
} else {
  stop("Unknown mode. Use 'run' or 'combine'.")
}
