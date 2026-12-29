# Codes_PRTree_Clustering

Reproducible R code, datasets, simulation outputs, summary tables, and figures for the paper:

> Alonso, C. O., & Prass, T. S. (2026). *Cross-Prediction Symmetry Distance: A Tree-Based Method for Time Series Clustering with Exogenous Variables*.

Related R package: [PRTree](https://github.com/tsprass/PRTree) ([CRAN](https://CRAN.R-project.org/package=PRTree)).

> **Status:** All Monte Carlo simulation scripts, pre-computed simulation outputs and error diagnostics (Section 4), empirical application scripts and filtered datasets for the *N* = 25 Brazilian investment funds (Section 5), paper tables and figures, and supplementary repository-only figures/tables have been organized and verified.

Run all scripts from the repository root.

---

## Scripts

### Shared Helpers

| File | Description |
|---|---|
| `00 - functions.R` | Core reusable functions sourced by scripts `01` through `07`: z-score standardization, lag matrix construction, compact `PRTree` fitting, symmetric cross-prediction dissimilarity (Algorithm 1), benchmark dissimilarities (DTW, Correlation, ACF), clustering wrappers (PAM and 8 agglomerative hierarchical linkages), external/internal validation indices (ARI, NMI, Silhouette, medoid-based Davies–Bouldin), and optimal-alignment error diagnostics. Not meant to be run directly. |

### Section 4 — Monte Carlo Simulation Study

Pre-computed outputs from all 200 replications (`results/mc_results.rds`, `results/mc_diagnostics.rds`, `results/mc_example_rep1.rds`) are included in the repository, so scripts `02` and `03` can be run immediately without re-running the full Monte Carlo loop in `01`.

| File | Description |
|---|---|
| `01 - Simulation - Run Monte Carlo.R` | Runs 200 Monte Carlo replications (`seeds = 1:200`) of the synthetic data-generating process (*N* = 20 monthly series across 6 latent clusters `A1`, `A2`, `B`, `C`, `D`, `E`; *n* = 181; *p* = 5 exogenous covariates *X*₁, ..., *X*₅; *k* = 3 endogenous lags). Evaluates PRTree, DTW (`symmetric2`, unrestricted), Correlation (`sqrt(2 * (1 - rho))`), and ACF (lags 1–24) across PAM and 8 hierarchical clustering algorithms, plus series-level PRTree/PAM diagnostics. Saves `results/mc_results.{rds,csv}`, `results/mc_diagnostics.rds`, and `results/mc_example_rep1.rds`. |
| `02 - Simulation - Tables and Diagnostics.R` | Reads `results/mc_results.rds` and `results/mc_diagnostics.rds` and generates all Section 4 tables in `tables/` (both `.csv` and `.tex`): overall summary across algorithms (`tab_mc_overall_summary`, Table 3), PAM detailed statistics (`tab_mc_best_algorithm`, Table 4), full 4 × 9 mean ARI grid (`tab_mc_full_grid`, Table 5), internal validation criteria (`tab_mc_internal`, Table 6), and the complete 36-method supplementary summary (`tab_mc_all_methods.csv`). Also writes replication-level error diagnostics to `results/mc_diagnostics_{errors,confusions}.csv` and `results/mc_diagnostics_summary.txt`. |
| `03 - Simulation - Figures.R` | Reads `results/mc_example_rep1.rds` and produces `figures/painel_simulacao.pdf` (**Figure 1** in the paper: 20 simulated series colored by true latent cluster) and `figures/exogenas.pdf` (**supplementary figure**, repository only: five exogenous covariates *X*₁, ..., *X*₅). |

### Section 5 — Real-World Data Application (Brazilian Investment Funds)

The filtered daily quota panel for the *N* = 25 selected funds (`data/funds_daily_quotas.csv`, sourced from CVM public open data) and the pre-computed analysis objects (`results/application_*.rds`) are included in the repository. To respect third-party provider terms of service, the *p* = 17 daily exogenous market CSV files (sourced from [Investing.com](https://br.investing.com/) and [ANBIMA](https://www.anbima.com.br/informacoes/ima/ima-sh.asp)) are **not redistributed**; see [`data/exogenous/README.md`](data/exogenous/README.md) for exact sources, series names, and download instructions if you wish to re-run script `05` from scratch. Script `04` is **optional**, and scripts `06` and `07` can be run immediately from the saved outputs in `results/`.

| File | Description |
|---|---|
| `04 - Application - Prepare Data.R` | **Optional.** Documents ingestion from the monthly CVM open-data zip archives (`inf_diario_fi_202405.zip` through `inf_diario_fi_202605.zip`, sourced from `https://dados.cvm.gov.br/dados/FI/DOC/INF_DIARIO/DADOS/`) placed in `data/raw_cvm/` and filters the *N* = 25 funds listed in `data/funds_metadata.csv` into `data/funds_daily_quotas.csv`. |
| `05 - Application - Run Analysis.R` | Loads `data/funds_daily_quotas.csv`, `data/funds_metadata.csv`, and the 17 exogenous market CSV files placed in `data/exogenous/` (downloaded separately from Investing.com and ANBIMA; see `data/exogenous/README.md`). Aligns exogenous series to the 523 common trading days via linear interpolation, standardizes each fund's daily unit value, fits 25 fund-specific PRTrees (`set.seed(1004)`, no endogenous lags), computes PRTree, Correlation, DTW (Sakoe–Chiba window = 21), and ACF (max lag = 21) dissimilarities, evaluates the PAM silhouette profile (*K* = 2, ..., 24), runs PAM and Ward.D2 at *K* = 7, computes in-sample fit metrics (RMSE, MAE, R²) and tree split features, and calculates realized daily-return risk/performance statistics (522 daily returns per fund). Saves `results/application_fit.rds`, `results/application_clustering.rds`, and `results/application_risk_stats.csv`. |
| `06 - Application - Tables and Numbers.R` | Reads `results/application_*.{rds,csv}` and generates Section 5 tables in `tables/` (`.csv` and `.tex`): sample description (`tab_sample_funds`, Table 7), *K* = 7 PRTree/PAM cluster composition and medoids (`tab_pam_clusters`, Table 8), ARI against benchmark partitions (`tab_ari_benchmarks`, Table 9), plus supplementary summaries of in-sample PRTree fit (`tab_fit_summary.{csv,tex}` and `tab_fit_per_fund.csv`), cluster-level realized risk (`tab_cluster_risk_summary.csv`), and a complete numeric digest (`results/application_numbers.txt`). |
| `07 - Application - Figures.R` | Reads `results/application_*.rds` and `data/` and produces `figures/clusters_PAM_short_name.pdf` (**Figure 2** in the paper: daily fund unit values colored and ordered by PRTree/PAM cluster, *K* = 7) and `figures/metrics_all_short_name.pdf` (**supplementary figure**, repository only, referenced in Section 5.2: standardized daily unit values vs. PRTree self-predictions for all 25 funds). |

### Helper Functions in `00 - functions.R`

| Function | Description |
|---|---|
| `standardize_series()` | Z-score standardization `(y - mean(y)) / sd(y)` (returns zeros for constant series). |
| `build_lags()` | Constructs aligned response vector and lagged endogenous predictor matrix via `embed()`. |
| `fit_prtree_compact()` | Fits `PRTree::pr_tree()` and retains only the fields required for prediction and diagnostics. |
| `compute_dist_prtree()` | Computes the symmetric cross-prediction dissimilarity matrix from fitted PRTrees (Algorithm 1). |
| `compute_dist_dtw()` | Normalized DTW dissimilarity (`dtw::symmetric2`, optional Sakoe–Chiba window). |
| `compute_dist_correlation()` | Correlation-based dissimilarity `sqrt(2 * (1 - rho))`. |
| `compute_dist_acf()` | Euclidean distance between sample autocorrelation vectors (lags 1 through `lag_max`). |
| `evaluate_dissimilarity()` | Runs PAM and 8 hierarchical linkages (`ward.D`, `ward.D2`, `single`, `complete`, `average`, `mcquitty`, `median`, `centroid`) and computes ARI, NMI, Silhouette, and medoid-based Davies–Bouldin. |
| `calc_nmi()`, `calc_silhouette_mean()`, `calc_db_medoid()` | External and internal clustering validation indices. |
| `diagnose_partition()` | Optimal permutation label alignment and series-level misclassification diagnostics. |

---

## Figures and Supplementary Material

| File | Location in Paper | Description |
|---|---|---|
| `figures/painel_simulacao.pdf` | **Figure 1** (Section 4.1) | Illustrative example of a simulated panel of 20 series (single replication), colored by true latent cluster. |
| `figures/clusters_PAM_short_name.pdf` | **Figure 2** (Section 5.2) | Evolution of daily fund unit values colored by PRTree/PAM cluster (*K* = 7). |
| `figures/exogenas.pdf` | **Supplementary** (repository only) | Panel of the five simulated exogenous covariates *X*₁, ..., *X*₅ (Replication 1). |
| `figures/metrics_all_short_name.pdf` | **Supplementary** (repository only; referenced in Section 5.2) | Observed (standardized) vs. PRTree-fitted daily trajectories for all 25 Brazilian investment funds. |

---

## Data and Results

| Path | Description |
|---|---|
| `data/funds_metadata.csv` | Full legal name, short name, and CNPJ of the *N* = 25 Brazilian fund classes (Table 7 in the paper). |
| `data/funds_daily_quotas.csv` | Filtered daily unit values (`date`, `cnpj`, `quota`; 13,075 rows across 523 trading days, May 2024 – May 2026) extracted from CVM open data. |
| `data/exogenous/README.md` | Sources and download instructions for the *p* = 17 daily exogenous market predictors (**Investing.com**: USD/BRL, Ibovespa, IBrX 100, IMAT, IFNC, ICON, UTIL, S&P 500, MSCI Emerging Markets ETF `EEM`, TIPS Bond ETF `TIP`, US 10Y Treasury ETF `UTEN`, gold, iron ore, Brent crude, and soybean futures; **ANBIMA**: IMA-S and IMA-B 5+). Raw third-party CSVs are not redistributed. |
| `results/mc_results.{rds,csv}` | Pre-computed Monte Carlo evaluation table (7,200 rows: 200 replications × 4 dissimilarities × 9 clustering algorithms). |
| `results/mc_example_rep1.rds` | Replication 1 simulated series and exogenous covariates used to produce Figure 1 and supplementary figure `exogenas.pdf`. |
| `results/mc_diagnostics.rds` | Series-level PRTree/PAM diagnostics across all 200 Monte Carlo replications (4,000 rows), plus CSV/text summaries (`mc_diagnostics_errors.csv`, `mc_diagnostics_confusions.csv`, `mc_diagnostics_summary.txt`). |
| `results/application_fit.rds` | In-sample PRTree predictions, fit metrics (RMSE, MAE, R²), split features, and PRTree dissimilarity matrix for the 25 funds. |
| `results/application_clustering.rds` | All four dissimilarity matrices (`PRTree`, `Correlation`, `DTW`, `ACF`), silhouette profile (*K* = 2–24), PAM and Ward.D2 partitions (*K* = 7), medoids, and ARI comparisons against benchmarks. |
| `results/application_risk_stats.csv` | Realized daily-return financial risk and return statistics per fund (annualized return, annualized volatility, maximum drawdown, Sharpe ratio). |
| `results/application_numbers.txt` | Plain-text summary of all quantitative metrics reported in Section 5. |
| `tables/` | CSV and LaTeX (`.tex`) tables produced by scripts `02` and `06` (Tables 3–9 in the paper plus supplementary summaries). |
| `figures/` | PDF figures produced by scripts `03` and `07` (Figures 1–2 in the paper plus supplementary figures `exogenas.pdf` and `metrics_all_short_name.pdf`). |

---

## Requirements

- **R** (≥ 4.3)
- **PRTree** (≥ 1.1.0) — [GitHub](https://github.com/tsprass/PRTree) / [CRAN](https://CRAN.R-project.org/package=PRTree)
- **CRAN packages:** `dplyr`, `tidyr`, `purrr`, `readr`, `stringr`, `tibble`, `ggplot2`, `scales`, `cluster`, `mclust`, `dtw`, `rugarch`, `truncnorm`, `pbapply`

---

## Citation

If you use this code, please cite:

```bibtex
@misc{alonso2026crossprediction,
  title  = {Cross-Prediction Symmetry Distance: A Tree-Based Method for Time Series Clustering with Exogenous Variables},
  author = {Alonso, Caroline Oliveira and Prass, Taiane Schaedler},
  year   = {2026},
  note   = {Manuscript}
}
```
