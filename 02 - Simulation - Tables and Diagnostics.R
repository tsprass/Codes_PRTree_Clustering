# ==============================================================================
# 02 - Simulation - Tables and Diagnostics.R
# Section 4: Reads pre-computed Monte Carlo outputs (results/mc_results.rds and
# results/mc_diagnostics.rds) and produces all Section 4 tables (CSV & LaTeX)
# and replication-level error diagnostics.
#
# Run from the repository root:
#   Rscript "02 - Simulation - Tables and Diagnostics.R"
#
# Outputs:
#   tables/tab_mc_overall_summary.{csv,tex}   (Table 3 in paper)
#   tables/tab_mc_best_algorithm.{csv,tex}    (Table 4 in paper)
#   tables/tab_mc_full_grid.{csv,tex}         (Table 5 in paper)
#   tables/tab_mc_internal.{csv,tex}          (Table 6 in paper)
#   tables/tab_mc_all_methods.csv             (Full 36-row summary)
#   results/mc_diagnostics_errors.csv
#   results/mc_diagnostics_confusions.csv
#   results/mc_diagnostics_summary.txt
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
})

dir.create("tables", showWarnings = FALSE, recursive = TRUE)
dir.create("results", showWarnings = FALSE, recursive = TRUE)

mc_results <- readRDS("results/mc_results.rds")
mc_diagnostics <- readRDS("results/mc_diagnostics.rds")

measure_order <- c("PRTree", "Correlation", "ACF", "DTW")
alg_order <- c(
  "pam", "ward.D2", "ward.D", "mcquitty", "average",
  "complete", "single", "centroid", "median"
)
alg_labels <- c(
  pam = "PAM",
  ward.D2 = "Ward.D2",
  ward.D = "Ward.D",
  mcquitty = "McQuitty",
  average = "Average",
  complete = "Complete",
  single = "Single",
  centroid = "Centroid",
  median = "Median"
)

# ------------------------------------------------------------------------------
# 1. Full 36-Row Summary (4 Dissimilarities x 9 Clustering Algorithms)
# ------------------------------------------------------------------------------

summary_all <- mc_results %>%
  group_by(Dissimilarity, Algorithm, Method) %>%
  summarise(
    n = n(),
    ARI_Mean = mean(ARI, na.rm = TRUE),
    ARI_Median = median(ARI, na.rm = TRUE),
    ARI_SD = sd(ARI, na.rm = TRUE),
    ARI_Min = min(ARI, na.rm = TRUE),
    ARI_Max = max(ARI, na.rm = TRUE),
    ARI_CI_low = ARI_Mean - qt(0.975, df = n - 1) * ARI_SD / sqrt(n),
    ARI_CI_high = ARI_Mean + qt(0.975, df = n - 1) * ARI_SD / sqrt(n),
    Perfect_Recovery_Pct = mean(ARI == 1, na.rm = TRUE) * 100,
    PA_080 = mean(ARI >= 0.80, na.rm = TRUE) * 100,
    PA_090 = mean(ARI >= 0.90, na.rm = TRUE) * 100,
    NMI_Mean = mean(NMI, na.rm = TRUE),
    NMI_Median = median(NMI, na.rm = TRUE),
    NMI_SD = sd(NMI, na.rm = TRUE),
    Silhouette_Mean = mean(Silhouette, na.rm = TRUE),
    Silhouette_SD = sd(Silhouette, na.rm = TRUE),
    DB_Mean = mean(DB, na.rm = TRUE),
    DB_SD = sd(DB, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(desc(ARI_Mean))

utils::write.csv(summary_all, "tables/tab_mc_all_methods.csv", row.names = FALSE)

# ------------------------------------------------------------------------------
# 2. Overall Summary Averaged Across Clustering Algorithms (tab:overall_summary)
# ------------------------------------------------------------------------------

tab_overall <- summary_all %>%
  group_by(Dissimilarity) %>%
  summarise(
    Mean_ARI = mean(ARI_Mean),
    SD_Mean_ARI = sd(ARI_Mean),
    Mean_NMI = mean(NMI_Mean),
    Mean_Perfect_Recovery_Pct = mean(Perfect_Recovery_Pct),
    .groups = "drop"
  ) %>%
  mutate(Dissimilarity = factor(Dissimilarity, levels = measure_order)) %>%
  arrange(Dissimilarity) %>%
  mutate(Dissimilarity = as.character(Dissimilarity))

utils::write.csv(tab_overall, "tables/tab_mc_overall_summary.csv", row.names = FALSE)

tex_overall <- c(
  "\\begin{table}[H]",
  "\\centering",
  "\\caption{Adjusted Rand Index (ARI) and Normalized Mutual Information (NMI) averaged over the clustering algorithms, by dissimilarity measure.}",
  "\\label{tab:overall_summary}",
  "\\begin{threeparttable}",
  "\\begin{tabular}{lcccc}",
  "\\toprule",
  "Dissimilarity & Mean ARI & SD of mean ARI\\tnote{a} & Mean NMI & Mean perfect-recovery rate (\\%)\\\\",
  "\\midrule",
  vapply(seq_len(nrow(tab_overall)), function(i) {
    r <- tab_overall[i, ]
    if (r$Dissimilarity == "PRTree") {
      sprintf(
        "%-11s & \\textbf{%.3f} & \\textbf{%.3f} & \\textbf{%.3f} & \\textbf{%.1f} \\\\",
        r$Dissimilarity, r$Mean_ARI, r$SD_Mean_ARI, r$Mean_NMI, r$Mean_Perfect_Recovery_Pct
      )
    } else {
      sprintf(
        "%-11s & %.3f & %.3f & %.3f & %.1f \\\\",
        r$Dissimilarity, r$Mean_ARI, r$SD_Mean_ARI, r$Mean_NMI, r$Mean_Perfect_Recovery_Pct
      )
    }
  }, character(1)),
  "\\bottomrule",
  "\\end{tabular}",
  "\\begin{tablenotes}",
  "\\footnotesize",
  "\\item[a] Standard deviation of the algorithm-level mean ARI across the clustering algorithms, used here as a measure of sensitivity to the choice of clustering algorithm rather than as a replication-level standard error.",
  "\\end{tablenotes}",
  "\\end{threeparttable}",
  "\\end{table}"
)
writeLines(tex_overall, "tables/tab_mc_overall_summary.tex")

# ------------------------------------------------------------------------------
# 3. Best Algorithm (PAM) per Dissimilarity (tab:best_algorithm)
# ------------------------------------------------------------------------------

tab_best <- summary_all %>%
  filter(Algorithm == "pam") %>%
  mutate(Dissimilarity = factor(Dissimilarity, levels = measure_order)) %>%
  arrange(Dissimilarity) %>%
  transmute(
    Dissimilarity = as.character(Dissimilarity),
    Mean_ARI = ARI_Mean,
    CI_95_Low = ARI_CI_low,
    CI_95_High = ARI_CI_high,
    Median_ARI = ARI_Median,
    Min_ARI = ARI_Min,
    PA_080 = PA_080,
    PA_090 = PA_090,
    Perfect_Recovery_Pct = Perfect_Recovery_Pct,
    Mean_NMI = NMI_Mean
  )

utils::write.csv(tab_best, "tables/tab_mc_best_algorithm.csv", row.names = FALSE)

tex_best <- c(
  "\\begin{table}[H]",
  "\\centering",
  "\\caption{Detailed external-validation statistics for each dissimilarity measure combined with its best clustering algorithm (PAM in every case). PA(0.80) and PA(0.90) denote the proportion of replications with ARI at or above 0.80 and 0.90, respectively.}",
  "\\label{tab:best_algorithm}",
  "\\setlength{\\tabcolsep}{4pt}",
  "\\begin{tabular}{lccccccc}",
  "\\toprule",
  "Dissimilarity & Mean ARI & Median ARI & Min ARI & PA(0.80) & PA(0.90) & Perfect recovery (\\%)\\\\",
  "\\midrule",
  vapply(seq_len(nrow(tab_best)), function(i) {
    r <- tab_best[i, ]
    if (r$Dissimilarity == "PRTree") {
      sprintf(
        "%-11s & \\textbf{%.3f} & %.3f & %.3f & %.1f & %.1f & \\textbf{%.1f} \\\\",
        r$Dissimilarity, r$Mean_ARI, r$Median_ARI, r$Min_ARI,
        r$PA_080, r$PA_090, r$Perfect_Recovery_Pct
      )
    } else {
      sprintf(
        "%-11s & %.3f & %.3f & %.3f & %.1f & %.1f & %.1f \\\\",
        r$Dissimilarity, r$Mean_ARI, r$Median_ARI, r$Min_ARI,
        r$PA_080, r$PA_090, r$Perfect_Recovery_Pct
      )
    }
  }, character(1)),
  "\\bottomrule",
  "\\end{tabular}",
  "\\end{table}"
)
writeLines(tex_best, "tables/tab_mc_best_algorithm.tex")

# ------------------------------------------------------------------------------
# 4. Full 4 x 9 Mean ARI Grid (tab:full_grid)
# ------------------------------------------------------------------------------

tab_grid <- summary_all %>%
  select(Dissimilarity, Algorithm, ARI_Mean) %>%
  mutate(
    Dissimilarity = factor(Dissimilarity, levels = measure_order),
    Algorithm = factor(Algorithm, levels = alg_order, labels = alg_labels[alg_order])
  ) %>%
  arrange(Dissimilarity, Algorithm) %>%
  pivot_wider(names_from = Algorithm, values_from = ARI_Mean) %>%
  mutate(Dissimilarity = as.character(Dissimilarity))

utils::write.csv(tab_grid, "tables/tab_mc_full_grid.csv", row.names = FALSE)

grid_cols <- names(tab_grid)[-1]
tex_grid <- c(
  "\\begin{table}[H]",
  "\\centering",
  "\\caption{Mean Adjusted Rand Index for every combination of dissimilarity measure and clustering algorithm.}",
  "\\label{tab:full_grid}",
  "\\small",
  "\\setlength{\\tabcolsep}{5pt}",
  "\\begin{tabular}{lccccccccc}",
  "\\toprule",
  paste("Dissimilarity &", paste(grid_cols, collapse = " & "), "\\\\"),
  "\\midrule",
  vapply(seq_len(nrow(tab_grid)), function(i) {
    vals <- sprintf("%.3f", as.numeric(tab_grid[i, -1]))
    sprintf("%-11s & %s \\\\", tab_grid$Dissimilarity[i], paste(vals, collapse = " & "))
  }, character(1)),
  "\\bottomrule",
  "\\end{tabular}",
  "\\end{table}"
)
writeLines(tex_grid, "tables/tab_mc_full_grid.tex")

# ------------------------------------------------------------------------------
# 5. Internal Validation Criteria for PAM Partitions (tab:internal)
# ------------------------------------------------------------------------------

internal_order <- c("PRTree", "ACF", "Correlation", "DTW")
tab_internal <- summary_all %>%
  filter(Algorithm == "pam") %>%
  mutate(Dissimilarity = factor(Dissimilarity, levels = internal_order)) %>%
  arrange(Dissimilarity) %>%
  transmute(
    Dissimilarity = as.character(Dissimilarity),
    Mean_Silhouette = Silhouette_Mean,
    Mean_DB_Medoid = DB_Mean
  )

utils::write.csv(tab_internal, "tables/tab_mc_internal.csv", row.names = FALSE)

tex_internal <- c(
  "\\begin{table}[H]",
  "\\centering",
  "\\caption{Internal validation criteria for the PAM partitions.}",
  "\\label{tab:internal}",
  "\\begin{tabular}{lcc}",
  "\\toprule",
  "Dissimilarity & Mean Silhouette & Mean Davies--Bouldin (medoid-based)\\\\",
  "\\midrule",
  vapply(seq_len(nrow(tab_internal)), function(i) {
    r <- tab_internal[i, ]
    sprintf("%-11s & %.3f & %.3f \\\\", r$Dissimilarity, r$Mean_Silhouette, r$Mean_DB_Medoid)
  }, character(1)),
  "\\bottomrule",
  "\\end{tabular}",
  "\\end{table}"
)
writeLines(tex_internal, "tables/tab_mc_internal.tex")

# ------------------------------------------------------------------------------
# 6. PRTree / PAM Error Diagnostics Across 200 Replications
# ------------------------------------------------------------------------------

errors_df <- mc_diagnostics %>%
  filter(Error) %>%
  arrange(Seed, True_Cluster, Series)

confusions_df <- errors_df %>%
  count(True_Cluster, Aligned_Cluster, sort = TRUE, name = "Occurrences")

utils::write.csv(errors_df, "results/mc_diagnostics_errors.csv", row.names = FALSE)
utils::write.csv(confusions_df, "results/mc_diagnostics_confusions.csv", row.names = FALSE)

imperfect_seeds <- sort(unique(errors_df$Seed))
prtree_pam <- tab_best %>% filter(Dissimilarity == "PRTree")

diag_lines <- c(
  "=== Monte Carlo Simulation Summary (Section 4) ===",
  sprintf("Total replications: %d", length(unique(mc_results$Seed))),
  sprintf(
    "PRTree + PAM: Mean ARI = %.3f (95%% CI: %.3f--%.3f), Mean NMI = %.3f, Perfect recovery = %.1f%%",
    prtree_pam$Mean_ARI, prtree_pam$CI_95_Low, prtree_pam$CI_95_High,
    prtree_pam$Mean_NMI, prtree_pam$Perfect_Recovery_Pct
  ),
  sprintf(
    "Imperfect PRTree + PAM replications (%d of %d): %s",
    length(imperfect_seeds), length(unique(mc_results$Seed)),
    paste(imperfect_seeds, collapse = ", ")
  ),
  "",
  "--- Confusion Counts (True_Cluster -> Aligned_Cluster) ---",
  utils::capture.output(print(as.data.frame(confusions_df), row.names = FALSE)),
  "",
  "--- Misclassified Series Detail ---",
  utils::capture.output(print(
    as.data.frame(errors_df[, c("Seed", "Series", "True_Cluster", "PRTree_Cluster",
                                "Aligned_Cluster", "Dest_Composition")]),
    row.names = FALSE
  ))
)
writeLines(diag_lines, "results/mc_diagnostics_summary.txt")

message("Monte Carlo tables written to tables/tab_mc_*.{csv,tex} and diagnostics to results/mc_diagnostics_*.")
