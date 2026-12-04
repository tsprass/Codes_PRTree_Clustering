# ==============================================================================
# 04 - Application - Prepare Data.R
# Optional data-preparation script for Section 5 (Real-World Data).
#
# Filters the N = 25 Brazilian investment fund classes from the monthly CVM
# open-data archives (inf_diario_fi_202405.zip through inf_diario_fi_202605.zip),
# originally downloaded from:
#   https://dados.cvm.gov.br/dados/FI/DOC/INF_DIARIO/DADOS/
#
# NOTE: The filtered dataset (data/funds_daily_quotas.csv) is already included
# in this repository (~300 KB), so running this script is OPTIONAL and only
# needed if you wish to regenerate data/funds_daily_quotas.csv from the raw
# monthly CVM zip files placed in data/raw_cvm/.
#
# Run from the repository root:
#   Rscript "04 - Application - Prepare Data.R"
# ==============================================================================

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(purrr)
  library(stringr)
})

raw_dir <- "data/raw_cvm"
meta_path <- "data/funds_metadata.csv"
out_path <- "data/funds_daily_quotas.csv"

funds_meta <- readr::read_csv(meta_path, show_col_types = FALSE)
selected_cnpjs <- funds_meta$cnpj

zip_files <- sort(list.files(
  path = raw_dir,
  pattern = "^inf_diario_fi_.*\\.zip$",
  full.names = TRUE
))

if (length(zip_files) == 0L) {
  stop(
    "No raw CVM zip files found in '", raw_dir, "'.\n",
    "Download monthly archives inf_diario_fi_202405.zip .. inf_diario_fi_202605.zip\n",
    "from https://dados.cvm.gov.br/dados/FI/DOC/INF_DIARIO/DADOS/ and place them in '",
    raw_dir, "', or use the pre-filtered file '", out_path, "' already provided."
  )
}

message("Reading and filtering ", length(zip_files), " CVM zip archives...")

df_filtered <- purrr::map_dfr(zip_files, function(zip_file) {
  internal_csv <- utils::unzip(zip_file, list = TRUE)$Name
  internal_csv <- internal_csv[stringr::str_detect(internal_csv, "\\.csv$")][1L]

  raw_month <- readr::read_delim(
    file = unz(zip_file, internal_csv),
    delim = ";",
    locale = readr::locale(decimal_mark = ",", encoding = "Latin1"),
    show_col_types = FALSE
  )

  # Harmonize CNPJ column name across CVM schema revisions
  cnpj_col <- if ("CNPJ_FUNDO_CLASSE" %in% names(raw_month)) {
    "CNPJ_FUNDO_CLASSE"
  } else {
    "CNPJ_FUNDO"
  }

  raw_month %>%
    filter(.data[[cnpj_col]] %in% selected_cnpjs) %>%
    transmute(
      date = as.Date(DT_COMPTC),
      cnpj = as.character(.data[[cnpj_col]]),
      quota = as.numeric(VL_QUOTA)
    )
}) %>%
  distinct(cnpj, date, .keep_all = TRUE) %>%
  arrange(cnpj, date)

stopifnot(length(unique(df_filtered$cnpj)) == nrow(funds_meta))

readr::write_csv(df_filtered, out_path)
message(sprintf(
  "Saved %d rows across %d funds (%s to %s) to %s.",
  nrow(df_filtered), length(unique(df_filtered$cnpj)),
  min(df_filtered$date), max(df_filtered$date), out_path
))
