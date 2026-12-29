# ==============================================================================
# 07 - Application - Figures.R
# Section 5: Generates the two empirical application figures from pre-computed
# outputs in results/ and data/.
#
# Run from the repository root:
#   Rscript "07 - Application - Figures.R"
#
# Outputs:
#   figures/metrics_all_short_name.pdf   (Supplementary figure, Sec. 5.2: observed vs fitted PRTree)
#   figures/clusters_PAM_short_name.pdf  (Figure 2 in paper: fund series colored by PAM cluster)
# ==============================================================================

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(scales)
})

dir.create("figures", showWarnings = FALSE, recursive = TRUE)

funds_meta <- readr::read_csv("data/funds_metadata.csv", show_col_types = FALSE)
funds_quotas <- readr::read_csv("data/funds_daily_quotas.csv", show_col_types = FALSE) %>%
  mutate(date = as.Date(date))
app_fit <- readRDS("results/application_fit.rds")
app_cl <- readRDS("results/application_clustering.rds")

# ------------------------------------------------------------------------------
# Supplementary Figure (Repository Only, Sec. 5.2): Standardized vs. Fitted Paths
# ------------------------------------------------------------------------------

plot_fit_long <- app_fit$fitted_df %>%
  pivot_longer(cols = c(y, yhat), names_to = "type", values_to = "value") %>%
  mutate(
    short_name = factor(short_name, levels = sort(unique(funds_meta$short_name))),
    type = factor(type, levels = c("y", "yhat"))
  )

p_metrics <- ggplot(plot_fit_long, aes(x = date, y = value, color = type)) +
  geom_line(linewidth = 0.7) +
  facet_wrap(~ short_name, ncol = 5, scales = "free_y") +
  theme_bw() +
  labs(x = "Date", y = "Normalized Series", color = "Series") +
  scale_color_manual(
    values = c("y" = "black", "yhat" = "red"),
    labels = c("y" = "Realized", "yhat" = "Adjusted")
  ) +
  theme(
    legend.position = "bottom",
    axis.text.x = element_text(angle = 30, hjust = 1)
  )

ggsave(
  filename = "figures/metrics_all_short_name.pdf",
  plot = p_metrics,
  width = 13,
  height = 6.5,
  device = "pdf"
)

# ------------------------------------------------------------------------------
# Figure 2 (Paper): Daily Fund Values Colored and Ordered by PRTree/PAM Cluster
# ------------------------------------------------------------------------------

pam_cl <- app_cl$partitions %>%
  filter(Dissimilarity == "PRTree", Algorithm == "PAM") %>%
  arrange(Cluster, short_name)  # panels ordered by cluster, then by short name

ordered_names <- pam_cl$short_name

df_cluster <- funds_quotas %>%
  inner_join(pam_cl %>% select(cnpj, short_name, Cluster), by = "cnpj") %>%
  mutate(
    short_name = factor(short_name, levels = ordered_names),
    Cluster = factor(Cluster, levels = as.character(seq_len(app_cl$k_clusters)))
  )

cluster_palette <- c(
  "1" = "blue",
  "2" = "red",
  "3" = "green",   # as in the manuscript figure
  "4" = "orange",
  "5" = "purple",
  "6" = "black",
  "7" = "yellow"   # as in the manuscript figure
)

p_clusters <- ggplot(df_cluster, aes(x = date, y = quota, color = Cluster, group = short_name)) +
  geom_line(linewidth = 0.8) +
  facet_wrap(~ short_name, ncol = 5, scales = "free_y") +
  scale_x_date(date_breaks = "1 year", date_labels = "%Y") +
  scale_y_continuous(breaks = scales::breaks_pretty(n = 3)) +
  scale_color_manual(values = cluster_palette, drop = FALSE) +
  guides(color = guide_legend(override.aes = list(linewidth = 1.5))) +
  labs(x = "Date", y = "Value", color = "Cluster") +
  theme_bw(base_size = 14) +
  theme(
    strip.text = element_text(size = 12),
    axis.text = element_text(size = 11),
    axis.title = element_text(size = 14),
    legend.text = element_text(size = 12),
    legend.title = element_text(size = 13)
  )

ggsave(
  filename = "figures/clusters_PAM_short_name.pdf",
  plot = p_clusters,
  width = 1005 / 72,
  height = 414 / 72,
  device = "pdf"
)

message("Saved figures/metrics_all_short_name.pdf and figures/clusters_PAM_short_name.pdf.")
