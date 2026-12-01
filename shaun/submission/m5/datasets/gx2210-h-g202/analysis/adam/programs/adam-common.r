# Shared settings and helpers for the ADaM programs (ADaMIG 1.3, built with admiral).
# ADaM is derived from the SDTM datasets only; data/truth is never read here.

source("study-config.r")
suppressPackageStartupMessages(library(admiral))

dir.create(out_dir("adam"), recursive = TRUE, showWarnings = FALSE)

# SDTM as published: the build's RDS copy, or the Dataset-JSON files when the
# programs are rerun from the submission package (set SHAUN_SDTM_JSON to that folder)
SDTM_JSON_DIR <- Sys.getenv("SHAUN_SDTM_JSON", out_dir("sdtm", "json"))
read_dsjson <- function(path) {
  j <- jsonlite::fromJSON(path, simplifyVector = FALSE)
  cols <- j$columns
  df <- lapply(seq_along(cols), function(k) {
    x <- vapply(j$rows, function(r) if (is.null(r[[k]])) NA_character_ else as.character(r[[k]]), "")
    switch(cols[[k]]$dataType, integer = as.integer(x), double = , float = , decimal = as.numeric(x), x)
  })
  tibble::as_tibble(setNames(df, vapply(cols, `[[`, "", "name")))
}
read_sdtm <- function(name) {
  rds <- out_dir("sdtm", "final", paste0(name, ".rds"))
  df <- if (file.exists(rds) && Sys.getenv("SHAUN_SDTM_JSON") == "") readRDS(rds)
        else read_dsjson(file.path(SDTM_JSON_DIR, paste0(name, ".json")))
  # admiral expects blanks as NA
  mutate(df, across(where(is.character), ~ na_if(.x, "")))
}

save_adam <- function(df, name) {
  saveRDS(df, out_dir("adam", paste0(name, ".rds")))
  readr::write_csv(df, out_dir("adam", paste0(name, ".csv")), na = "")
  message(toupper(name), ": ", nrow(df), " rows")
}

# Analysis visits are the scheduled visits; there are no unscheduled visits
visit_n <- function(visit) {
  c("SCREENING" = 0, "CONDITIONING" = 0.5, "DAY 1" = 1, "DAY 15" = 15, "DAY 29" = 29,
    "DAY 57" = 57, "MONTH 3" = 90, "MONTH 6" = 180, "MONTH 9" = 270, "MONTH 12" = 360,
    "MONTH 18" = 540)[visit]
}
visit_name <- function(visit) tools::toTitleCase(tolower(visit))

# Standard BDS build for a findings domain: parameters from the test code,
# AVAL from the standard result, baseline = last value on or before the
# reference date (TRTSDT, or RANDDT for the patient who was never treated)
build_bds <- function(sdtm, dom, adsl, params = NULL, keep_vars = NULL) {
  p <- toupper(dom)
  v <- function(x) paste0(p, x)
  df <- sdtm |>
    filter(if (is.null(params)) TRUE else .data[[v("TESTCD")]] %in% params, !is.na(.data[[v("STRESN")]])) |>
    transmute(STUDYID, USUBJID,
              PARAMCD = .data[[v("TESTCD")]],
              PARAM = paste0(.data[[v("TEST")]], if (v("STRESU") %in% names(sdtm)) ifelse(is.na(.data[[v("STRESU")]]), "", paste0(" (", .data[[v("STRESU")]], ")")) else ""),
              AVAL = .data[[v("STRESN")]],
              VISIT, VISITNUM,
              ADT = as.Date(substr(.data[[v("DTC")]], 1, 10)),
              SRCDOM = p, SRCVAR = v("STRESN"), SRCSEQ = .data[[v("SEQ")]],
              across(any_of(keep_vars))) |>
    derive_vars_merged(dataset_add = adsl,
                       new_vars = exprs(TRT01P, TRT01PN, TRT01A, TRT01AN, TRTSDT, RANDDT,
                                        FASFL, SAFFL, PPROTFL),
                       by_vars = exprs(STUDYID, USUBJID)) |>
    mutate(REFDT = coalesce(TRTSDT, RANDDT)) |>
    derive_vars_dy(reference_date = REFDT, source_vars = exprs(ADT)) |>
    mutate(AVISIT = visit_name(VISIT), AVISITN = unname(visit_n(VISIT))) |>
    restrict_derivation(
      derivation = derive_var_extreme_flag,
      args = params(by_vars = exprs(STUDYID, USUBJID, PARAMCD), order = exprs(ADT, AVISITN),
                    new_var = ABLFL, mode = "last"),
      filter = ADT <= REFDT
    ) |>
    mutate(AVISIT = if_else(ABLFL %in% "Y", "Baseline", AVISIT),
           AVISITN = if_else(ABLFL %in% "Y", 0, AVISITN)) |>
    derive_var_base(by_vars = exprs(STUDYID, USUBJID, PARAMCD), source_var = AVAL, new_var = BASE) |>
    mutate(post = ADT > REFDT,
           CHG = if_else(post, AVAL - BASE, NA_real_),
           PCHG = if_else(post & BASE != 0, 100 * (AVAL - BASE) / BASE, NA_real_)) |>
    # one record per visit for analysis: post-baseline scheduled visits
    mutate(ANL01FL = if_else(ABLFL %in% "Y" | post, "Y", NA_character_)) |>
    select(-post, -REFDT)
  df |> arrange(USUBJID, PARAMCD, ADT) |>
    group_by(USUBJID) |> mutate(ASEQ = row_number()) |> ungroup()
}
