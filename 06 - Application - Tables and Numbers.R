# ==============================================================================
# 06 - Application - Tables and Numbers.R
# Section 5: Generates all summary tables (CSV & LaTeX) and quantitative metrics
# cited in the real-world data application from pre-computed outputs in results/.
#
# Run from the repository root:
#   Rscript "06 - Application - Tables and Numbers.R"
#
# Outputs:
#   tables/tab_sample_funds.{csv,tex}         (Table 7: sample of N = 25 funds)
#   tables/tab_fit_summary.{csv,tex}          (Supplementary: in-sample PRTree fit summary)
#   tables/tab_fit_per_fund.csv               (Supplementary: per-fund RMSE, MAE, R2, splits)
#   tables/tab_pam_clusters.{csv,tex}         (Table 8: PRTree/PAM clusters)
#   tables/tab_ari_benchmarks.{csv,tex}       (Table 9: ARI vs benchmarks)
#   tables/tab_cluster_risk_summary.csv       (Supplementary: cluster-level realized risk/return)
#   results/application_numbers.txt           (Text digest of Section 5 numbers)
# ==============================================================================

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
})

dir.create("tables", showWarnings = FALSE, recursive = TRUE)
dir.create("results", showWarnings = FALSE, recursive = TRUE)

funds_meta <- readr::read_csv("data/funds_metadata.csv", show_col_types = FALSE) %>%
  arrange(fund_id)
app_fit <- readRDS("results/application_fit.rds")
app_cl <- readRDS("results/application_clustering.rds")
risk_stats <- readr::read_csv("results/application_risk_stats.csv", show_col_types = FALSE)

# ------------------------------------------------------------------------------
# 1. Sample Description Table (tab:sample_description_application)
# ------------------------------------------------------------------------------

utils::write.csv(funds_meta, "tables/tab_sample_funds.csv", row.names = FALSE)

tex_escape <- function(x) {
  gsub("&", "\\\\&", x)
}

tex_sample <- c(
  "\\begin{table}[t]",
  "\\centering",
  "\\footnotesize",
  "\\caption{Sample of $N=25$ Brazilian fund classes: full legal name, short name and CNPJ.}",
  "\\label{tab:sample_description_application}",
  "\\begin{tabulary}{\\textwidth}{@{}c L l l@{}}",
  "\\toprule",
  " & Full legal name & Short name & CNPJ\\\\",
  "\\midrule",
  vapply(seq_len(nrow(funds_meta)), function(i) {
    r <- funds_meta[i, ]
    sprintf("%d & %s & %s & %s\\\\",
            r$fund_id, tex_escape(r$full_name), tex_escape(r$short_name), r$cnpj)
  }, character(1)),
  "\\bottomrule",
  "\\end{tabulary}",
  "\\end{table}"
)
writeLines(tex_sample, "tables/tab_sample_funds.tex")

# ------------------------------------------------------------------------------
# 2. In-Sample Fit Summary Table (tab:fit_summary_application)
# ------------------------------------------------------------------------------

fit_metrics <- app_fit$fit_metrics %>% arrange(fund_id)
utils::write.csv(fit_metrics, "tables/tab_fit_per_fund.csv", row.names = FALSE)

summarize_metric <- function(x, label) {
  tibble(
    Metric = label,
    Minimum = min(x),
    Q1 = unname(stats::quantile(x, 0.25)),
    Median = stats::median(x),
    Mean = mean(x),
    Maximum = max(x)
  )
}

tab_fit <- bind_rows(
  summarize_metric(fit_metrics$RMSE, "RMSE"),
  summarize_metric(fit_metrics$MAE, "MAE"),
  summarize_metric(fit_metrics$R2, "R2")
)
utils::write.csv(tab_fit, "tables/tab_fit_summary.csv", row.names = FALSE)

tex_fit <- c(
  "\\begin{table}[H]",
  "\\centering",
  "\\caption{Summary of the in-sample fit of the fund-specific PRTrees.}",
  "\\label{tab:fit_summary_application}",
  "\\begin{tabular}{lrrrrr}",
  "\\toprule",
  "Metric & Minimum & 1st quartile & Median & Mean & Maximum\\\\",
  "\\midrule",
  vapply(seq_len(nrow(tab_fit)), function(i) {
    r <- tab_fit[i, ]
    lbl <- if (r$Metric == "R2") "$R^2$" else r$Metric
    sprintf("%s & %.3f & %.3f & %.3f & %.3f & %.3f\\\\",
            lbl, r$Minimum, r$Q1, r$Median, r$Mean, r$Maximum)
  }, character(1)),
  "\\bottomrule",
  "\\end{tabular}",
  "\\end{table}"
)
writeLines(tex_fit, "tables/tab_fit_summary.tex")

# ------------------------------------------------------------------------------
# 3. PRTree / PAM Cluster Composition (tab:prtree_pam_clusters_application)
# ------------------------------------------------------------------------------

pam_cl <- app_cl$partitions %>%
  filter(Dissimilarity == "PRTree", Algorithm == "PAM") %>%
  arrange(Cluster, fund_id)

medoid_cnpjs <- app_cl$pam_medoids$PRTree
medoid_df <- tibble(Cluster = seq_along(medoid_cnpjs), medoid_cnpj = medoid_cnpjs) %>%
  left_join(funds_meta %>% select(cnpj, medoid_id = fund_id, medoid_name = short_name),
            by = c("medoid_cnpj" = "cnpj"))

tab_clusters <- pam_cl %>%
  left_join(fit_metrics %>% select(cnpj, root_feature, split_features), by = "cnpj") %>%
  group_by(Cluster) %>%
  summarise(
    n_funds = n(),
    Members = paste(sprintf("%s (%d)", short_name, fund_id), collapse = "; "),
    Root_Features = paste(unique(root_feature), collapse = ", "),
    .groups = "drop"
  ) %>%
  left_join(medoid_df, by = "Cluster") %>%
  mutate(Medoid = sprintf("%s (%d)", medoid_name, medoid_id)) %>%
  select(Cluster, n_funds, Medoid, Members, Root_Features)

utils::write.csv(tab_clusters, "tables/tab_pam_clusters.csv", row.names = FALSE)

tex_clusters <- c(
  "\\begin{table}[t]",
  "\\centering",
  "\\footnotesize",
  "\\caption{Composition and medoids of the seven PRTree/PAM clusters ($k=7$).}",
  "\\label{tab:prtree_pam_clusters_application}",
  "\\begin{tabularx}{\\textwidth}{@{}c >{\\raggedright\\arraybackslash}p{3.0cm} X p{3.2cm}@{}}",
  "\\toprule",
  "Cluster & Medoid & Fund members & Root split feature(s)\\\\",
  "\\midrule",
  vapply(seq_len(nrow(tab_clusters)), function(i) {
    r <- tab_clusters[i, ]
    sprintf("%d & %s & %s & %s\\\\",
            r$Cluster, tex_escape(r$Medoid), tex_escape(r$Members), tex_escape(r$Root_Features))
  }, character(1)),
  "\\bottomrule",
  "\\end{tabularx}",
  "\\end{table}"
)
writeLines(tex_clusters, "tables/tab_pam_clusters.tex")

# ------------------------------------------------------------------------------
# 4. ARI Between PRTree and Benchmark Partitions (tab:ari_benchmark_application)
# ------------------------------------------------------------------------------

bench_order <- intersect(c("Correlation", "DTW", "ACF"), unique(app_cl$ari_vs_prtree$Dissimilarity))

tab_ari <- app_cl$ari_vs_prtree %>%
  mutate(
    Algorithm = factor(Algorithm, levels = c("PAM", "Ward.D2")),
    Dissimilarity = factor(Dissimilarity, levels = bench_order)
  ) %>%
  arrange(Algorithm, Dissimilarity) %>%
  pivot_wider(names_from = Dissimilarity, values_from = ARI_vs_PRTree) %>%
  mutate(Algorithm = as.character(Algorithm))

utils::write.csv(tab_ari, "tables/tab_ari_benchmarks.csv", row.names = FALSE)

tex_ari <- c(
  "\\begin{table}[H]",
  "\\centering",
  "\\caption{Adjusted Rand indices between the PRTree and benchmark partitions.}",
  "\\label{tab:ari_benchmark_application}",
  sprintf("\\begin{tabular}{l%s}", paste(rep("c", length(bench_order)), collapse = "")),
  "\\toprule",
  paste("Clustering algorithm &", paste(bench_order, collapse = " & "), "\\\\"),
  "\\midrule",
  vapply(seq_len(nrow(tab_ari)), function(i) {
    vals <- sprintf("%.3f", as.numeric(tab_ari[i, -1]))
    sprintf("%s & %s\\\\", tab_ari$Algorithm[i], paste(vals, collapse = " & "))
  }, character(1)),
  "\\bottomrule",
  "\\end{tabular}",
  "\\end{table}"
)
writeLines(tex_ari, "tables/tab_ari_benchmarks.tex")

# ------------------------------------------------------------------------------
# 5. Cluster-Level Realized Risk/Return Summary & Section 5 Numbers Digest
# ------------------------------------------------------------------------------

cluster_risk <- risk_stats %>%
  group_by(pam_cluster) %>%
  summarise(
    n_funds = n(),
    min_ann_vol_pct = min(ann_volatility) * 100,
    max_ann_vol_pct = max(ann_volatility) * 100,
    mean_ann_vol_pct = mean(ann_volatility) * 100,
    mean_ann_ret_pct = mean(ann_return) * 100,
    mean_max_dd_pct = mean(max_drawdown) * 100,
    .groups = "drop"
  ) %>%
  rename(Cluster = pam_cluster)

utils::write.csv(cluster_risk, "tables/tab_cluster_risk_summary.csv", row.names = FALSE)

weakest_fits <- fit_metrics %>% arrange(R2) %>% head(3)

num_lines <- c(
  "=== Real-World Application Summary (Section 5) ===",
  sprintf("Funds: N = %d | Trading days: %d (%s to %s) | Daily returns per fund: %d",
          nrow(funds_meta), length(app_fit$dates),
          as.character(min(app_fit$dates)), as.character(max(app_fit$dates)),
          unique(risk_stats$n_returns)[1]),
  sprintf("Exogenous predictors: p = %d (%s)",
          length(app_fit$feature_names), paste(app_fit$feature_names, collapse = ", ")),
  "",
  "--- In-Sample PRTree Fit Summary ---",
  utils::capture.output(print(as.data.frame(tab_fit), row.names = FALSE)),
  "",
  "--- Three Weakest In-Sample Fits ---",
  utils::capture.output(print(
    as.data.frame(weakest_fits[, c("fund_id", "short_name", "cnpj", "RMSE", "MAE", "R2")]),
    row.names = FALSE
  )),
  "",
  "--- ARI vs Benchmark Partitions ---",
  utils::capture.output(print(as.data.frame(tab_ari), row.names = FALSE)),
  "",
  "--- PRTree / PAM Clusters (k = 7) ---",
  utils::capture.output(print(as.data.frame(tab_clusters[, c("Cluster", "n_funds", "Medoid", "Members")]), row.names = FALSE)),
  "",
  "--- Cluster-Level Realized Risk / Return Summary (%) ---",
  utils::capture.output(print(as.data.frame(cluster_risk), row.names = FALSE)),
  "",
  "--- Per-Fund Realized Risk / Return Summary (%) ---",
  utils::capture.output(print(
    as.data.frame(risk_stats %>% transmute(
      Cluster = pam_cluster,
      Fund = short_name,
      Ann_Return_Pct = round(ann_return * 100, 2),
      Ann_Vol_Pct = round(ann_volatility * 100, 2),
      Max_DD_Pct = round(max_drawdown * 100, 2)
    )),
    row.names = FALSE
  ))
)
writeLines(num_lines, "results/application_numbers.txt")

message("Application tables written to tables/tab_*.{csv,tex} and summary to results/application_numbers.txt.")
