# ==============================================================================
# 01 - Simulation - Run Monte Carlo.R
# Section 4: Monte Carlo simulation study comparing Cross-Prediction Symmetry
# Distance (PRTree) against DTW, Correlation, and ACF dissimilarities across
# 9 clustering algorithms (PAM + 8 agglomerative hierarchical linkages).
#
# Run from the repository root:
#   Rscript "01 - Simulation - Run Monte Carlo.R"
#
# Outputs:
#   results/mc_results.rds          (7,200 rows: 200 reps x 4 measures x 9 algs)
#   results/mc_results.csv
#   results/mc_example_rep1.rds     (Replication 1 series & exogenous for plots)
#   results/mc_diagnostics.rds      (Per-series PRTree/PAM error diagnostics)
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(truncnorm)
  library(rugarch)
  library(mclust)
  library(pbapply)
  library(PRTree)
  library(cluster)
  library(dtw)
})

source("00 - functions.R")

dir.create("results", showWarnings = FALSE, recursive = TRUE)

# ------------------------------------------------------------------------------
# Data-Generating Process (Section 4.1)
# ------------------------------------------------------------------------------

#' Scaled logistic link mapping R -> (a, b)
inv_logit_scaled <- function(eta, a = 0, b = 15) {
  a + (b - a) / (1 + exp(-eta))
}

#' Generate the five exogenous covariates X1..X5 and conditional volatility factors
#'
#' Note: The RNG call order (X1, X3, X4, X2 [GARCH], X5 [GARCH]) is preserved
#' exactly so that seeds 1:200 reproduce the paper's draws bit-for-bit.
generate_exogenous <- function(t_idx, n, alpha, dates) {
  # X1: positive linear trend with AR(1) shocks
  X1_raw <- alpha * t_idx +
    as.numeric(stats::arima.sim(model = list(ar = 0.1), n = n, sd = 0.20))

  # X3: AR(1) process
  X3_raw <- as.numeric(stats::arima.sim(model = list(ar = 0.2), n = n, sd = 0.15))

  # X4: moderately correlated with X3
  X4_raw <- 0.5 * X3_raw + stats::rnorm(n, mean = 0, sd = 0.15)

  # X2: GARCH(1,1) process (omega = 0.01, alpha1 = 0.15, beta1 = 0.80)
  spec_X2 <- rugarch::ugarchspec(
    variance.model = list(model = "sGARCH", garchOrder = c(1, 1)),
    mean.model = list(armaOrder = c(0, 0), include.mean = TRUE),
    fixed.pars = list(mu = 0, omega = 0.01, alpha1 = 0.15, beta1 = 0.80)
  )
  sim_X2 <- rugarch::ugarchpath(spec_X2, n.sim = n, n.start = 100)
  X2_raw <- as.numeric(rugarch::fitted(sim_X2))
  sigma_X2 <- as.numeric(rugarch::sigma(sim_X2))
  vol_factor_X2 <- sigma_X2 / mean(sigma_X2)

  # X5: GARCH(1,1) process (omega = 0.02, alpha1 = 0.20, beta1 = 0.70)
  spec_X5 <- rugarch::ugarchspec(
    variance.model = list(model = "sGARCH", garchOrder = c(1, 1)),
    mean.model = list(armaOrder = c(0, 0), include.mean = TRUE),
    fixed.pars = list(mu = 0, omega = 0.02, alpha1 = 0.20, beta1 = 0.70)
  )
  sim_X5 <- rugarch::ugarchpath(spec_X5, n.sim = n, n.start = 100)
  X5_raw <- as.numeric(rugarch::fitted(sim_X5))
  sigma_X5 <- as.numeric(rugarch::sigma(sim_X5))
  vol_factor_X5 <- sigma_X5 / mean(sigma_X5)

  data.frame(
    date = dates,
    X1 = X1_raw,
    X2 = X2_raw,
    X3 = X3_raw,
    X4 = X4_raw,
    X5 = X5_raw,
    vol_factor_X2 = vol_factor_X2,
    vol_factor_X5 = vol_factor_X5
  )
}

#' Generate a single time series for a given cluster specification
generate_series <- function(
    cluster_id,
    specs,
    Xmat,
    t_idx,
    n,
    a,
    b,
    vol_target_D,
    vol_target_E,
    vol_factor_X2,
    vol_factor_X5
) {
  b_strong <- specs$beta_strong *
    stats::runif(length(specs$beta_strong), 0.75, 1.50)
  names(b_strong) <- specs$strong

  b_weak <- specs$beta_weak *
    stats::runif(length(specs$beta_weak), 0.10, 2.00)
  names(b_weak) <- specs$weak

  beta <- rep(0, ncol(Xmat))
  names(beta) <- colnames(Xmat)
  beta[names(b_strong)] <- b_strong
  beta[names(b_weak)] <- b_weak

  expl <- as.numeric(Xmat %*% beta)

  if (cluster_id == "A1") {
    eta <- expl
    sigma <- 0.005
    mu <- inv_logit_scaled(eta, a, b)
    y <- truncnorm::rtruncnorm(n, a = a, b = b, mean = mu, sd = sigma)
  } else if (cluster_id == "A2") {
    eta <- expl + specs$trend_coef * t_idx
    sigma <- 0.005
    mu <- inv_logit_scaled(eta, a, b)
    y <- truncnorm::rtruncnorm(n, a = a, b = b, mean = mu, sd = sigma)
  } else if (cluster_id == "B") {
    amp <- stats::runif(1, 0.15, 2.50)
    phase <- specs$phase + stats::runif(1, -specs$phase_jitter, specs$phase_jitter)
    eta <- expl + amp * sin(2 * pi * t_idx / 12 + phase)
    sigma <- 0.005
    mu <- inv_logit_scaled(eta, a, b)
    y <- truncnorm::rtruncnorm(n, a = a, b = b, mean = mu, sd = sigma)
  } else if (cluster_id == "C") {
    amp <- stats::runif(1, 0.15, 2.50)
    phase <- specs$phase + stats::runif(1, -specs$phase_jitter, specs$phase_jitter)
    eta <- expl + amp * sin(2 * pi * t_idx / 3 + phase)
    sigma <- 0.005
    mu <- inv_logit_scaled(eta, a, b)
    y <- truncnorm::rtruncnorm(n, a = a, b = b, mean = mu, sd = sigma)
  } else if (cluster_id == "D") {
    eta <- expl
    mu <- inv_logit_scaled(eta, a, b)
    sigma <- mu * vol_target_D * vol_factor_X2
    y <- truncnorm::rtruncnorm(n, a = a, b = b, mean = mu, sd = sigma)
  } else if (cluster_id == "E") {
    eta <- expl
    mu <- inv_logit_scaled(eta, a, b)
    sigma <- mu * vol_target_E * vol_factor_X5
    y <- truncnorm::rtruncnorm(n, a = a, b = b, mean = mu, sd = sigma)
  } else {
    stop("Unknown cluster_id: ", cluster_id)
  }

  y
}

# ------------------------------------------------------------------------------
# Simulation Configuration (Table 1 in the paper)
# ------------------------------------------------------------------------------

dates <- seq(as.Date("2010-01-01"), as.Date("2025-01-01"), by = "month")
n <- length(dates)   # 181 monthly observations
t_idx <- seq_len(n)
alpha <- 0.0070
a <- 0
b <- 15

k_lag <- 3L
dtw_window_size <- NULL   # unrestricted DTW
acf_lag_max <- 24L        # 24 monthly lags (2 annual cycles)
standardize <- TRUE
k_real <- 6L

# Weak covariate order c("X4", "X3") preserves the exact runif() draw assignment
cluster_specs <- list(
  A1 = list(
    strong = c("X1"), weak = character(0),
    beta_strong = c(1.75), beta_weak = numeric(0)
  ),
  A2 = list(
    strong = c("X1"), weak = character(0),
    beta_strong = c(-1.75), beta_weak = numeric(0),
    trend_coef = 3.9375 * alpha
  ),
  B = list(
    strong = c("X4"), weak = c("X3"),
    beta_strong = c(0.50), beta_weak = c(0.10),
    phase = 0, phase_jitter = pi / 4
  ),
  C = list(
    strong = c("X4"), weak = c("X3"),
    beta_strong = c(0.50), beta_weak = c(0.10),
    phase = pi / 2, phase_jitter = pi / 4
  ),
  D = list(
    strong = c("X2"), weak = c("X4", "X3"),
    beta_strong = c(1.00), beta_weak = c(0.10, 0.10)
  ),
  E = list(
    strong = c("X5"), weak = c("X4", "X3"),
    beta_strong = c(1.00), beta_weak = c(0.10, 0.10)
  )
)

clusters <- c("A1", "A2", "B", "C", "D", "E")
n_per_cluster <- c(A1 = 2L, A2 = 2L, B = 4L, C = 4L, D = 4L, E = 4L)

series_names <- unlist(lapply(clusters, function(cl) {
  sprintf("%s_%02d", cl, seq_len(n_per_cluster[cl]))
}))

map_df <- data.frame(
  series = series_names,
  cluster = gsub("_.*$", "", series_names),
  stringsAsFactors = FALSE
)

# ------------------------------------------------------------------------------
# Single Monte Carlo Replication
# ------------------------------------------------------------------------------

run_mc_replication <- function(sim_seed, save_plot_data = FALSE) {
  set.seed(sim_seed)

  X_df <- generate_exogenous(t_idx = t_idx, n = n, alpha = alpha, dates = dates)
  vol_factor_X2 <- X_df$vol_factor_X2
  vol_factor_X5 <- X_df$vol_factor_X5
  X_df$vol_factor_X2 <- NULL
  X_df$vol_factor_X5 <- NULL

  X_df_plot <- X_df
  Xmat <- as.matrix(X_df[, -1L, drop = FALSE])

  vol_target_D <- 0.20 / sqrt(12)
  vol_target_E <- 0.02 / sqrt(12)

  Y_list <- lapply(seq_len(nrow(map_df)), function(i) {
    generate_series(
      cluster_id = map_df$cluster[i],
      specs = cluster_specs[[map_df$cluster[i]]],
      Xmat = Xmat,
      t_idx = t_idx,
      n = n,
      a = a,
      b = b,
      vol_target_D = vol_target_D,
      vol_target_E = vol_target_E,
      vol_factor_X2 = vol_factor_X2,
      vol_factor_X5 = vol_factor_X5
    )
  })
  names(Y_list) <- map_df$series
  Y_df <- cbind(data.frame(date = dates), as.data.frame(Y_list))
  Y_df_plot <- Y_df

  true_labels <- stats::setNames(map_df$cluster, map_df$series)
  ids <- map_df$series

  # Align exogenous matrix after constructing k_lag endogenous lags
  T_full <- nrow(Xmat)
  n_eff <- T_full - k_lag
  X_exo_eff <- Xmat[(T_full - n_eff + 1L):T_full, , drop = FALSE]

  if (standardize) {
    Y_df[ids] <- lapply(ids, function(id) standardize_series(Y_df[[id]]))
  }

  y_eff_list <- vector("list")
  X_list <- vector("list")
  trees <- vector("list")

  for (id in ids) {
    lag_info <- build_lags(Y_df[[id]], k_lag = k_lag)
    stopifnot(length(lag_info$y) == n_eff, nrow(lag_info$X_lag) == n_eff)

    y_eff_list[[id]] <- lag_info$y
    X_list[[id]] <- cbind(lag_info$X_lag, X_exo_eff)
    trees[[id]] <- fit_prtree_compact(y = y_eff_list[[id]], X = X_list[[id]])
  }

  dissimilarities <- list(
    PRTree = compute_dist_prtree(trees = trees, X_list = X_list),
    DTW = compute_dist_dtw(Y = Y_df[ids], window_size = dtw_window_size),
    Correlation = compute_dist_correlation(Y_df[ids]),
    ACF = compute_dist_acf(Y_df[ids], lag_max = acf_lag_max)
  )

  res <- dplyr::bind_rows(lapply(names(dissimilarities), function(m_name) {
    evaluate_dissimilarity(
      d = dissimilarities[[m_name]],
      measure_name = m_name,
      true_labels = true_labels,
      k = k_real,
      seed = sim_seed
    )
  }))

  diag_df <- diagnose_partition(
    d = dissimilarities$PRTree,
    ids = ids,
    true_labels = unname(true_labels),
    k = k_real,
    seed = sim_seed,
    algorithm = "pam"
  )

  out <- list(results = res, diagnostics = diag_df)
  if (save_plot_data) {
    out$plot_data <- list(
      series = Y_df_plot,
      exogenous = X_df_plot,
      map_df = map_df
    )
  }
  out
}

# ------------------------------------------------------------------------------
# Execute 200 Monte Carlo Replications
# ------------------------------------------------------------------------------

n_replications <- 200L
seeds <- seq_len(n_replications)

message("Running ", n_replications, " Monte Carlo replications (seeds 1:", n_replications, ")...")
t0 <- proc.time()

rep_list <- pbapply::pblapply(seeds, function(s) {
  run_mc_replication(sim_seed = s, save_plot_data = (s == seeds[1L]))
})

elapsed <- (proc.time() - t0)[["elapsed"]]
message(sprintf("Completed %d replications in %.1f seconds.", n_replications, elapsed))

mc_results <- dplyr::bind_rows(lapply(rep_list, `[[`, "results"))
mc_diagnostics <- dplyr::bind_rows(lapply(rep_list, `[[`, "diagnostics"))
mc_example_rep1 <- rep_list[[1L]]$plot_data

saveRDS(mc_results, "results/mc_results.rds")
utils::write.csv(mc_results, "results/mc_results.csv", row.names = FALSE)
saveRDS(mc_diagnostics, "results/mc_diagnostics.rds")
saveRDS(mc_example_rep1, "results/mc_example_rep1.rds")

message("Saved outputs to results/mc_results.{rds,csv}, results/mc_diagnostics.rds, and results/mc_example_rep1.rds.")
