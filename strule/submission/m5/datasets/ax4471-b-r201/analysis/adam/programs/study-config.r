# STRULE-Glioma01 (AX4471-B-R201) synthetic study: shared settings.
# Everything in this study is fictional.

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(lubridate)
})

# UTF-8 text (bullets, Greek letters) even when the shell has no locale set
invisible(Sys.setlocale("LC_CTYPE", "C.UTF-8"))

SEED       <- 20261017
STUDYID    <- "AX4471-B-R201"
STUDY_NAME <- "STRULE-Glioma01"
SPONSOR    <- "Sperrin Biologics"      # fictional, Northern Ireland
DATA_CUT   <- as.Date("2026-04-22")
INTERIM_CUT <- as.Date("2025-08-15")   # interim OS analysis; efficacy boundary crossed
CROSSOVER_FROM <- as.Date("2025-09-01") # after the interim, lomustine patients may cross over at progression
COMPOUND   <- "Rivosumab entectin"     # AX4471, Rivo-Ect: anti-Fn14 vc-MMAE ADC
DAYS_PER_MONTH <- 30.4375

ARMS <- tibble::tribble(
  ~ARMCD,  ~ARM,                             ~n,
  "RIVO",  "Rivo-Ect 1.8 mg/kg Q3W",         214,
  "LOMU",  "Lomustine 110 mg/m2 Q6W",        211
)

# Pinned results (the study's "unreported results"); checked in R/90_checks.R
# and again from ADaM in R/39_adam_checks.R
PIN <- list(
  os_hr = 0.68, os_lcl = 0.54, os_ucl = 0.86, os_p = 0.0011,   # stratified Cox and log-rank
  os_med = c(RIVO = 11.4, LOMU = 8.3),                         # months
  n_resp = c(RIVO = 34L, LOMU = 9L)                            # confirmed CR or PR, RANO
)

# Treatment and assessment schedule
RIVO_DOSE  <- 1.8      # mg/kg Q3W, weight capped at 100 kg
RIVO_STEPS <- c(1.8, 1.4, 1.1)
LOMU_DOSE  <- 110      # mg/m2 Q6W
MRI_EVERY  <- 56       # days: RANO MRI every 8 weeks from randomisation, window +/- 7 days

# 60 sites in 12 countries; site sizes drawn once with a fixed seed
SITES <- local({
  set.seed(SEED)
  country <- c(USA = 10, GBR = 6, IRL = 2, DEU = 7, FRA = 6, ITA = 6, ESP = 5,
               NLD = 3, BEL = 3, POL = 4, CAN = 4, AUS = 4)
  s <- tibble::tibble(COUNTRY = rep(names(country), country),
                      SITEID = sprintf("%03d", seq_len(sum(country))))
  w <- rgamma(nrow(s), shape = 2)
  n <- as.integer(rmultinom(1, sum(ARMS$n) - nrow(s) * 2L, w)) + 2L   # at least 2 per site
  s$n <- n
  s
})
stopifnot(sum(SITES$n) == sum(ARMS$n))

out_dir <- function(...) file.path("data", ...)

# Study day as in SDTM: no day 0
study_day <- function(date, ref) {
  d <- as.integer(date - ref)
  ifelse(is.na(d), NA_integer_, ifelse(d >= 0, d + 1L, d))
}
iso <- function(x) ifelse(is.na(x), NA_character_, format(x, "%Y-%m-%d"))

save_domain <- function(df, name) {
  dir.create(out_dir("sdtm"), recursive = TRUE, showWarnings = FALSE)
  saveRDS(df, out_dir("sdtm", paste0(name, ".rds")))
  readr::write_csv(df, out_dir("sdtm", paste0(name, ".csv")), na = "")
  message(toupper(name), ": ", nrow(df), " rows")
}

# MedDRA: text terms only (PT and SOC). The licence does not allow codes or the
# hierarchy in a public dataset or with AI tools.
MEDDRA_VERSION <- "29.1"

# Visits ----------------------------------------------------------------------
# Dosing visits are per cycle (Rivo-Ect 21 days, lomustine 42 days with a day 29
# blood count); MRI every 8 weeks from randomisation, on its own schedule.
visit_cycle <- function(n, day = 1L) tibble::tibble(
  VISIT = paste("CYCLE", n, "DAY", day),
  VISITNUM = 100 + 10 * n + if_else(day == 1L, 0, 5))
visit_mri <- function(k) tibble::tibble(
  VISIT = if_else(k == 0L, "SCREENING", paste("TUMOR ASSESSMENT WEEK", 8L * k)),
  VISITNUM = if_else(k == 0L, 1, 2000 + k))
VISIT_EOT  <- tibble::tibble(VISIT = "END OF TREATMENT", VISITNUM = 8000)
VISIT_SFU  <- tibble::tibble(VISIT = "SAFETY FOLLOW-UP", VISITNUM = 8100)
visit_surv <- function(k) tibble::tibble(VISIT = paste("SURVIVAL FOLLOW-UP", k), VISITNUM = 9000 + k)

add_seq <- function(df, key) {   # --SEQ in a stable order within subject
  pre <- toupper(df$DOMAIN[1])
  df |> arrange(USUBJID, across(all_of(key))) |>
    group_by(USUBJID) |> mutate("{pre}SEQ" := row_number()) |> ungroup()
}
truth <- function() readRDS(out_dir("truth", "subjects_full.rds"))

# --LOBXFL: last non-missing result on or before the first dose (or before
# randomisation for the two patients never treated), per subject and test
add_lobxfl <- function(df, pre, by) {
  dm <- readRDS(out_dir("sdtm", "dm.rds"))
  ref <- coalesce(dm$RFXSTDTC, dm$RFSTDTC)[match(df$USUBJID, dm$USUBJID)]
  d <- substr(df[[paste0(pre, "DTC")]], 1, 10)
  ok <- !is.na(df[[paste0(pre, "ORRES")]]) & d <= ref
  key <- do.call(paste, c(list(df$USUBJID), unname(as.list(as.data.frame(df)[by])), sep = "|"))
  last <- ave(ifelse(ok, d, ""), key, FUN = max)
  hit <- ok & d == last
  first_hit <- hit & ave(as.integer(hit), key, FUN = cumsum) == 1
  df[[paste0(pre, "LOBXFL")]] <- ifelse(first_hit, "Y", NA_character_)
  df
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
