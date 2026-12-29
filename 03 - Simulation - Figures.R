# ==============================================================================
# 03 - Simulation - Figures.R
# Section 4: Generates the two Monte Carlo illustrative figures from
# Replication 1 (results/mc_example_rep1.rds).
#
# Run from the repository root:
#   Rscript "03 - Simulation - Figures.R"
#
# Outputs:
#   figures/exogenas.pdf           (Supplementary figure: five exogenous variables X1..X5)
#   figures/painel_simulacao.pdf   (Figure 1 in paper: 20 simulated series by cluster)
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

dir.create("figures", showWarnings = FALSE, recursive = TRUE)

rep1 <- readRDS("results/mc_example_rep1.rds")
Y_df <- rep1$series
X_df <- rep1$exogenous
map_df <- rep1$map_df

# ------------------------------------------------------------------------------
# Supplementary Figure (Repository Only): Simulated Exogenous Variables (X1..X5)
# ------------------------------------------------------------------------------

exo_long <- X_df %>%
  select(date, starts_with("X")) %>%
  pivot_longer(cols = -date, names_to = "Exogenous", values_to = "Value") %>%
  mutate(Exogenous = factor(Exogenous, levels = c("X1", "X2", "X3", "X4", "X5")))

p_exogenous <- ggplot(exo_long, aes(x = date, y = Value, color = Exogenous)) +
  geom_line(linewidth = 0.5, show.legend = FALSE) +
  facet_wrap(~ Exogenous, ncol = 2, scales = "free_y") +
  labs(x = "Date", y = "Value") +
  theme_minimal()

ggsave(
  filename = "figures/exogenas.pdf",
  plot = p_exogenous,
  width = 11,
  height = 5,
  device = "pdf"
)

# ------------------------------------------------------------------------------
# Figure 1 (Paper): Simulated Panel of 20 Series Colored by True Latent Cluster
# ------------------------------------------------------------------------------

series_long <- Y_df %>%
  pivot_longer(cols = -date, names_to = "Series", values_to = "Value") %>%
  left_join(map_df, by = c("Series" = "series")) %>%
  mutate(
    Series = factor(Series, levels = map_df$series),
    Cluster = factor(cluster, levels = c("A1", "A2", "B", "C", "D", "E"))
  )

p_series <- ggplot(series_long, aes(x = date, y = Value, color = Cluster)) +
  geom_line(linewidth = 0.5) +
  facet_wrap(~ Series, ncol = 4, scales = "free_y") +
  labs(x = "Date", y = "Value", color = "Cluster") +
  theme_minimal() +
  theme(legend.position = "bottom")

ggsave(
  filename = "figures/painel_simulacao.pdf",
  plot = p_series,
  width = 11,
  height = 5,
  device = "pdf"
)

message("Saved figures/exogenas.pdf and figures/painel_simulacao.pdf.")
