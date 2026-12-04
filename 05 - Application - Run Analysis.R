# ==============================================================================
# 05 - Application - Run Analysis.R
# Section 5: Real-world empirical application to N = 25 Brazilian investment
# fund classes (May 2024 - May 2026) with p = 17 domestic and international
# market predictors.
#
# Run from the repository root:
#   Rscript "05 - Application - Run Analysis.R"
#
# Inputs:
#   data/funds_metadata.csv
#   data/funds_daily_quotas.csv
#   data/exogenous/*.csv (17 market predictor files)
#
# Outputs:
#   results/application_fit.rds
#   results/application_clustering.rds
#   results/application_risk_stats.csv
# ==============================================================================

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(tibble)
  library(PRTree)
  library(cluster)
  library(mclust)
})

source("00 - functions.R")

dir.create("results", showWarnings = FALSE, recursive = TRUE)

# ------------------------------------------------------------------------------
# 1. Load Fund Quotas and Metadata
# ------------------------------------------------------------------------------

funds_meta <- readr::read_csv("data/funds_metadata.csv", show_col_types = FALSE) %>%
  arrange(cnpj)

funds_quotas <- readr::read_csv("data/funds_daily_quotas.csv", show_col_types = FALSE) %>%
  mutate(date = as.Date(date)) %>%
  filter(cnpj %in% funds_meta$cnpj) %>%
  distinct(cnpj, date, .keep_all = TRUE) %>%
  arrange(cnpj, date)

cnpjs <- sort(unique(funds_meta$cnpj))
stopifnot(length(cnpjs) == 25L)

# ------------------------------------------------------------------------------
# 2. Load and Harmonize the 17 Exogenous Market Predictors
# ------------------------------------------------------------------------------

exo_dir <- "data/exogenous"

expected_exo_files <- c(
  "USD_BRL Dados Históricos.csv",
  "Dados Históricos - Ibovespa.csv",
  "IMAB5MAIS-HISTORICO(Historico).csv",
  "IMAS-HISTORICO(Historico).csv",
  "Dados Históricos - Minério de ferro refinado 62% Fe CFR Futuros.csv",
  "Dados Históricos - Ouro Futuros.csv",
  "Dados Históricos - Índice Brasil 100.csv",
  "Dados Históricos - Índice de Materiais Básicos.csv",
  "Dados Históricos - Índice Financeiro.csv",
  "Dados Históricos - Índice de Consumo.csv",
  "Dados Históricos - Índice Utilidade Pública.csv",
  "TIP - Histórico.csv",
  "UTEN - Histórico.csv",
  "Dados Históricos - S&P 500.csv",
  "EEM - Histórico.csv",
  "Dados Históricos - Petróleo Brent Futuros.csv",
  "Dados Históricos - Soja Chicago Futuros.csv"
)

missing_exo <- expected_exo_files[!file.exists(file.path(exo_dir, expected_exo_files))]
if (length(missing_exo) > 0L) {
  stop(
    "Missing ", length(missing_exo), " exogenous predictor CSV file(s) in '", exo_dir, "'.\n",
    "Third-party market CSVs (Investing.com and ANBIMA) are not redistributed in this repository.\n",
    "See 'data/exogenous/README.md' for sources and download instructions, or run scripts 06 and 07\n",
    "directly using the pre-computed outputs in 'results/'."
  )
}

locale_br_utf8 <- readr::locale(
  decimal_mark = ",",
  grouping_mark = ".",
  encoding = "UTF-8"
)
locale_br_latin1 <- readr::locale(
  decimal_mark = ",",
  grouping_mark = ".",
  encoding = "Latin1"
)

read_investing_csv <- function(filename, var_name) {
  readr::read_csv(
    file.path(exo_dir, filename),
    locale = locale_br_utf8,
    show_col_types = FALSE
  ) %>%
    transmute(
      date = as.Date(Data, format = "%d.%m.%Y"),
      variable = var_name,
      value = as.numeric(`Último`)
    )
}

read_anbima_csv <- function(filename, var_name) {
  readr::read_delim(
    file.path(exo_dir, filename),
    delim = ";",
    locale = locale_br_latin1,
    show_col_types = FALSE
  ) %>%
    transmute(
      date = as.Date(`Data de Referência`, format = "%d/%m/%Y"),
      variable = var_name,
      value = as.numeric(`Número Índice`)
    )
}

exogenous_raw <- bind_rows(
  read_investing_csv("USD_BRL Dados Históricos.csv", "Dolar"),
  read_investing_csv("Dados Históricos - Ibovespa.csv", "Ibovespa"),
  read_anbima_csv("IMAB5MAIS-HISTORICO(Historico).csv", "IMAB5+"),
  read_anbima_csv("IMAS-HISTORICO(Historico).csv", "IMA-S"),
  read_investing_csv("Dados Históricos - Minério de ferro refinado 62% Fe CFR Futuros.csv", "Ferro"),
  read_investing_csv("Dados Históricos - Ouro Futuros.csv", "Ouro"),
  read_investing_csv("Dados Históricos - Índice Brasil 100.csv", "IBrX100"),
  read_investing_csv("Dados Históricos - Índice de Materiais Básicos.csv", "IMAT"),
  read_investing_csv("Dados Históricos - Índice Financeiro.csv", "IFNC"),
  read_investing_csv("Dados Históricos - Índice de Consumo.csv", "ICON"),
  read_investing_csv("Dados Históricos - Índice Utilidade Pública.csv", "UTIL"),
  read_investing_csv("TIP - Histórico.csv", "TIPS_Bond"),
  read_investing_csv("UTEN - Histórico.csv", "Treasury_10Years"),
  read_investing_csv("Dados Históricos - S&P 500.csv", "S&P_500"),
  read_investing_csv("EEM - Histórico.csv", "MSCI Emerging Markets ETF"),
  read_investing_csv("Dados Históricos - Petróleo Brent Futuros.csv", "Petróleo"),
  read_investing_csv("Dados Históricos - Soja Chicago Futuros.csv", "Soja")
) %>%
  distinct(variable, date, .keep_all = TRUE)

# Linear interpolation to align exogenous series to all fund trading dates;
# endpoints carry nearest valid observation (rule = 2).
impute_predictor <- function(d, v) {
  valid <- !is.na(v)
  if (!any(valid)) stop("Predictor has no valid observations.")
  if (sum(valid) == 1L) return(rep(v[valid][1L], length(v)))
  stats::approx(
    x = as.numeric(d[valid]),
    y = v[valid],
    xout = as.numeric(d),
    method = "linear",
    rule = 2
  )$y
}

model_dates <- sort(unique(funds_quotas$date[!is.na(funds_quotas$date)]))
exo_vars <- sort(unique(exogenous_raw$variable[!is.na(exogenous_raw$variable)]))

X_wide <- tidyr::expand_grid(date = model_dates, variable = exo_vars) %>%
  left_join(exogenous_raw, by = c("date", "variable")) %>%
  group_by(variable) %>%
  arrange(date, .by_group = TRUE) %>%
  mutate(value = impute_predictor(date, value)) %>%
  ungroup() %>%
  pivot_wider(names_from = variable, values_from = value) %>%
  arrange(date)

stopifnot(identical(X_wide$date, model_dates), !anyNA(X_wide))

feature_names <- setdiff(names(X_wide), "date")
X_mat_full <- as.matrix(X_wide[, feature_names, drop = FALSE])
T_full <- nrow(X_mat_full)

# ------------------------------------------------------------------------------
# 3. Standardize Fund Series and Fit Individual PRTrees (No Endogenous Lags)
# ------------------------------------------------------------------------------

y_eff_list <- lapply(cnpjs, function(id) {
  y_raw <- funds_quotas %>%
    filter(cnpj == id) %>%
    right_join(tibble(date = model_dates), by = "date") %>%
    arrange(date) %>%
    pull(quota)
  standardize_series(y_raw)
})
names(y_eff_list) <- cnpjs

X_list <- stats::setNames(replicate(length(cnpjs), X_mat_full, simplify = FALSE), cnpjs)

message("Fitting 25 fund-specific PRTrees (seed = 1004, T = ", T_full, ", p = ", ncol(X_mat_full), ")...")
set.seed(1004)
trees <- lapply(seq_along(cnpjs), function(i) {
  fit_prtree_compact(y = y_eff_list[[i]], X = X_list[[i]])
})
names(trees) <- cnpjs

# In-sample fit metrics (RMSE, MAE, R2) and tree split features
fit_metrics <- purrr::map_dfr(cnpjs, function(id) {
  y <- y_eff_list[[id]]
  yhat <- trees[[id]]$yhat
  nmi <- trees[[id]]$nodes_matrix_info
  feats <- colnames(X_mat_full)[nmi[, "feature"]]
  tibble(
    cnpj = id,
    RMSE = sqrt(mean((y - yhat)^2)),
    MAE = mean(abs(y - yhat)),
    R2 = 1 - sum((y - yhat)^2) / sum((y - mean(y))^2),
    n_splits = nrow(nmi),
    root_feature = feats[1L],
    split_features = paste(unique(feats), collapse = ", ")
  )
}) %>%
  left_join(funds_meta, by = "cnpj") %>%
  select(fund_id, short_name, cnpj, RMSE, MAE, R2, n_splits, root_feature, split_features)

fitted_df <- purrr::map2_dfr(y_eff_list, trees, function(y, tr) {
  tibble(date = model_dates, y = y, yhat = tr$yhat)
}, .id = "cnpj") %>%
  left_join(funds_meta %>% select(cnpj, short_name), by = "cnpj")

# ------------------------------------------------------------------------------
# 4. Compute Dissimilarity Matrices and Cluster (PAM & Ward.D2, k = 7)
# ------------------------------------------------------------------------------

Y_comp <- do.call(cbind, y_eff_list)
colnames(Y_comp) <- cnpjs
complete_rows <- apply(Y_comp, 1L, function(x) all(is.finite(x)))
Y_comp <- Y_comp[complete_rows, , drop = FALSE]

k_clusters <- 7L
dtw_window <- 21L
acf_lags <- 21L

dist_list <- list(
  PRTree = compute_dist_prtree(trees = trees, X_list = X_list),
  Correlation = compute_dist_correlation(Y_comp)
)

if (requireNamespace("dtw", quietly = TRUE)) {
  dist_list$DTW <- compute_dist_dtw(Y_comp, window_size = dtw_window)
} else {
  warning("Package 'dtw' is not installed; skipping DTW dissimilarity. Install 'dtw' to compute all four benchmarks.")
}

dist_list$ACF <- compute_dist_acf(Y_comp, lag_max = acf_lags)
dist_list <- purrr::imap(dist_list, validate_dissimilarity)

# Silhouette profile for PRTree/PAM over k = 2 .. (N - 1)
k_grid <- seq.int(2L, length(cnpjs) - 1L)
silhouette_grid <- purrr::map_dfr(k_grid, function(k) {
  fit_k <- cluster::pam(dist_list$PRTree, k = k, diss = TRUE)
  sil_k <- cluster::silhouette(fit_k$clustering, dist = dist_list$PRTree)
  tibble(k = k, mean_silhouette = mean(sil_k[, "sil_width"]))
})

# PAM and Ward.D2 at k = 7 for every dissimilarity
pam_fits <- purrr::map(dist_list, ~ cluster::pam(.x, k = k_clusters, diss = TRUE))
hc_fits <- purrr::map(dist_list, ~ stats::hclust(.x, method = "ward.D2"))

partitions_pam <- purrr::imap_dfr(pam_fits, function(fit, m_name) {
  cl <- fit$clustering[cnpjs]
  tibble(cnpj = cnpjs, Dissimilarity = m_name, Algorithm = "PAM", Cluster = as.integer(cl))
})

partitions_ward <- purrr::imap_dfr(hc_fits, function(fit, m_name) {
  cl <- stats::cutree(fit, k = k_clusters)[cnpjs]
  tibble(cnpj = cnpjs, Dissimilarity = m_name, Algorithm = "Ward.D2", Cluster = as.integer(cl))
})

partitions_all <- bind_rows(partitions_pam, partitions_ward) %>%
  left_join(funds_meta %>% select(fund_id, short_name, cnpj), by = "cnpj")

ari_vs_prtree <- partitions_all %>%
  group_by(Algorithm) %>%
  group_modify(~ {
    ref <- .x %>% filter(Dissimilarity == "PRTree") %>% arrange(cnpj) %>% pull(Cluster)
    .x %>%
      filter(Dissimilarity != "PRTree") %>%
      group_by(Dissimilarity) %>%
      arrange(cnpj, .by_group = TRUE) %>%
      summarise(
        ARI_vs_PRTree = mclust::adjustedRandIndex(ref, Cluster),
        .groups = "drop"
      )
  }) %>%
  ungroup()

# ------------------------------------------------------------------------------
# 5. Realized Financial Risk and Performance Statistics (Daily Simple Returns)
# ------------------------------------------------------------------------------

compute_max_drawdown <- function(r) {
  wealth <- cumprod(1 + r)
  min(wealth / cummax(wealth) - 1)
}

trading_days_year <- 252

risk_stats <- funds_quotas %>%
  group_by(cnpj) %>%
  arrange(date, .by_group = TRUE) %>%
  mutate(ret = quota / lag(quota) - 1) %>%
  filter(is.finite(ret)) %>%
  summarise(
    start_date = min(date),
    end_date = max(date),
    n_returns = n(),
    calendar_years = as.numeric(difftime(max(date), min(date), units = "days")) / 365.25,
    cum_return = prod(1 + ret) - 1,
    ann_return = (1 + cum_return)^(1 / calendar_years) - 1,
    ann_volatility = sd(ret) * sqrt(trading_days_year),
    max_drawdown = compute_max_drawdown(ret),
    sharpe_rf0 = ifelse(sd(ret) > 0, (mean(ret) * trading_days_year) / (sd(ret) * sqrt(trading_days_year)), NA_real_),
    pct_positive_days = mean(ret > 0),
    .groups = "drop"
  ) %>%
  left_join(funds_meta %>% select(fund_id, short_name, cnpj), by = "cnpj") %>%
  left_join(
    partitions_pam %>% filter(Dissimilarity == "PRTree") %>% select(cnpj, pam_cluster = Cluster),
    by = "cnpj"
  ) %>%
  select(fund_id, short_name, cnpj, pam_cluster, everything()) %>%
  arrange(pam_cluster, fund_id)

# ------------------------------------------------------------------------------
# 6. Save Lightweight Outputs
# ------------------------------------------------------------------------------

application_fit <- list(
  dates = model_dates,
  feature_names = feature_names,
  fit_metrics = fit_metrics,
  fitted_df = fitted_df,
  dist_prtree = dist_list$PRTree
)

application_clustering <- list(
  k_clusters = k_clusters,
  dtw_window = dtw_window,
  acf_lags = acf_lags,
  dist_matrices = dist_list,
  silhouette_grid = silhouette_grid,
  pam_medoids = purrr::map(pam_fits, ~ .x$medoids),
  partitions = partitions_all,
  ari_vs_prtree = ari_vs_prtree
)

saveRDS(application_fit, "results/application_fit.rds")
saveRDS(application_clustering, "results/application_clustering.rds")
utils::write.csv(risk_stats, "results/application_risk_stats.csv", row.names = FALSE)

message("Saved results/application_fit.rds, results/application_clustering.rds, and results/application_risk_stats.csv.")
