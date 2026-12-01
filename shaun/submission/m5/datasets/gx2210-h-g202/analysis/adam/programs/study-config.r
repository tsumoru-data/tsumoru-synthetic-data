# SHAUN-H (GX2210-H-G202) synthetic study: shared settings.
# Everything in this study is fictional.

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(lubridate)
})

# UTF-8 text (bullets, Greek letters) even when the shell has no locale set
invisible(Sys.setlocale("LC_CTYPE", "C.UTF-8"))

SEED     <- 20261017
STUDYID  <- "GX2210-H-G202"
STUDY_NAME <- "SHAUN-H"   # Stem-cell editing in Hunter syndrome: an Autologous, Unblinded, Non-ERT trial
SPONSOR  <- "Dregish Therapeutics"   # fictional
DATA_CUT <- as.Date("2026-03-09")

# 8 sites in 6 countries, 2 to 7 patients per site, 36 in total
SITES <- tibble::tribble(
  ~SITEID, ~COUNTRY, ~n,
  "101",   "GBR",     7,
  "102",   "GBR",     6,
  "103",   "DEU",     5,
  "104",   "FRA",     5,
  "105",   "NLD",     4,
  "106",   "ESP",     4,
  "107",   "USA",     3,
  "108",   "USA",     2
)

ARMS <- tibble::tribble(
  ~ARMCD,   ~ARM,
  "GX2210", "GX2210-cel",
  "ERT",    "Continued ERT (idursulfase)"
)

# Study-level design constants
N_RESPONDERS      <- 15   # ERT-free at month 12 with uGAG <= 20% above baseline, GX2210-cel arm
N_NO_STOP         <- 5    # GX2210-cel patients whose plasma IDS was below threshold at day 90
N_RESTART         <- 3    # stopped ERT at day 90 but restarted after a uGAG rise
IDS_THRESHOLD     <- 10   # nmol/h/mL, plasma IDS needed to stop ERT at day 90
UGAG_STRATUM_CUT  <- "median"  # stratification: baseline uGAG above or below the median

out_dir <- function(...) file.path("data", ...)
# data/ is not committed, so a clean checkout has none of these folders
for (d in c("truth", "sdtm", "adam")) dir.create(out_dir(d), recursive = TRUE, showWarnings = FALSE)

# Study day as in SDTM: no day 0
study_day <- function(date, ref) {
  d <- as.integer(date - ref)
  ifelse(is.na(d), NA_integer_, ifelse(d >= 0, d + 1L, d))
}
iso <- function(x) ifelse(is.na(x), NA_character_, format(x, "%Y-%m-%d"))

# Shared helpers for findings domains ------------------------------------------

# Join the actual visit dates to the subject table, with study day relative to
# day 1 (or the planned infusion date for the patient who was never infused)
visit_frame <- function(subj, visits, keep) {
  visits |>
    filter(VISIT %in% keep) |>
    inner_join(subj, by = "USUBJID") |>
    mutate(anchor = coalesce(DAY1, apheresis_dt + 63),
           d = as.integer(date - anchor) + 1L)
}

# Baseline flag: last record on or before day 1 per subject and test; the
# untreated patient's baseline is his screening record
flag_baseline <- function(df, test_var, flag_var) {
  df |>
    mutate(.pre = (!is.na(DAY1) & date <= DAY1) | (is.na(DAY1) & VISIT == "SCREENING")) |>
    group_by(USUBJID, .data[[test_var]]) |>
    mutate("{flag_var}" := if_else(.pre & date == max(date[.pre]), "Y", NA_character_)) |>
    ungroup() |>
    select(-.pre)
}

# Shift draws within each arm so the arm mean hits a target exactly
pin_mean <- function(x, arm, targets) x - ave(x, arm) + unname(targets[arm])

save_domain <- function(df, name) {
  saveRDS(df, out_dir("sdtm", paste0(name, ".rds")))
  readr::write_csv(df, out_dir("sdtm", paste0(name, ".csv")), na = "")
  message(toupper(name), ": ", nrow(df), " rows")
}

# MedDRA hierarchy from meddra/meddra_lookup.csv (tools/build_meddra_lookup.R).
# The licence does not allow codes or the hierarchy in a public dataset or with
# AI tools, so the published build has no lookup: only text terms, codes empty.
# The lookup is for a private, local check only and is never committed.
MEDDRA_VERSION <- "29.1"   # version used for the lookup; goes into define.xml
meddra_lookup <- function() {
  f <- "meddra/meddra_lookup.csv"
  if (!file.exists(f)) return(NULL)
  readr::read_csv(f, show_col_types = FALSE, col_types = readr::cols(.default = "c")) |>
    mutate(across(ends_with("_CODE"), as.integer))
}

# Draw from a separate, fixed random stream and then put the main stream back,
# so values added later do not move any draw that was already in the study.
with_own_seed <- function(seed, expr) {
  old <- get(".Random.seed", envir = globalenv())
  on.exit(assign(".Random.seed", old, envir = globalenv()))
  set.seed(seed)
  expr
}

# Report every value of a test to the same number of decimals (as a lab would)
fmt_dp <- function(x, dp) ifelse(is.na(x), NA_character_, sprintf("%.*f", as.integer(dp), x))
