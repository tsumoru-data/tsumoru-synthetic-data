# BDS datasets from the findings domains: ADLB, ADRE, AD6MWT, ADQS, ADXO.
# Baseline is the last value on or before TRTSDT (RANDDT for the patient who
# was never treated). CHG and PCHG are post-baseline only.

source("adam-common.r")
adsl <- readRDS(out_dir("adam", "adsl.rds"))

# ---- ADLB ----
# Plasma IDS below the LLOQ (2.0 nmol/h/mL) is set to 0 for summaries (BLQFL = "Y").
lb <- read_sdtm("lb") |>
  mutate(BLQFL = if_else(is.na(LBSTRESN) & startsWith(coalesce(LBSTRESC, ""), "<"), "Y", NA_character_),
         LBSTRESN = if_else(BLQFL %in% "Y", 0, LBSTRESN))

tox_terms <- tibble::tribble(
  ~PARAMCD, ~ATOXDSCL,                    ~ATOXDSCH,
  "NEUT",   "Neutrophil count decreased", NA,
  "PLAT",   "Platelet count decreased",   NA,
  "WBC",    "White blood cell decreased", NA,
  "HGB",    "Anemia",                     NA,
  "ALT",    NA,                           "Alanine aminotransferase increased",
  "AST",    NA,                           "Aspartate aminotransferase increased",
  "BILI",   NA,                           "Blood bilirubin increased"
)

adlb <- build_bds(lb, "LB", adsl, keep_vars = c("LBCAT", "LBSTRESC", "LBSTNRLO", "LBSTNRHI", "LBNRIND", "LBLLOQ", "BLQFL")) |>
  rename(PARCAT1 = LBCAT, AVALC = LBSTRESC, ANRLO = LBSTNRLO, ANRHI = LBSTNRHI, ANRIND = LBNRIND, LLOQ = LBLLOQ) |>
  mutate(AVALC = if_else(BLQFL %in% "Y", AVALC, NA_character_), AVALU = sub(".*\\((.*)\\)$", "\\1", PARAM)) |>
  derive_var_base(by_vars = exprs(STUDYID, USUBJID, PARAMCD), source_var = ANRIND, new_var = BNRIND) |>
  left_join(tox_terms, by = "PARAMCD") |>
  derive_var_atoxgr_dir(new_var = ATOXGRL, tox_description_var = ATOXDSCL, meta_criteria = atoxgr_criteria_ctcv5,
                        criteria_direction = "L", get_unit_expr = AVALU,
                        high_indicator = "HIGH", low_indicator = "LOW") |>
  derive_var_atoxgr_dir(new_var = ATOXGRH, tox_description_var = ATOXDSCH, meta_criteria = atoxgr_criteria_ctcv5,
                        criteria_direction = "H", get_unit_expr = AVALU,
                        high_indicator = "HIGH", low_indicator = "LOW") |>
  derive_var_atoxgr() |>
  derive_var_base(by_vars = exprs(STUDYID, USUBJID, PARAMCD), source_var = ATOXGR, new_var = BTOXGR) |>
  select(-AVALU)
save_adam(adlb, "adlb")

# ---- ADRE: FVC and percent predicted FVC ----
adre <- build_bds(read_sdtm("re"), "RE", adsl)
save_adam(adre, "adre")

# ---- AD6MWT: 6-minute walk (FT, SIXMW1); SIXMW106 is the total distance ----
ad6mwt <- build_bds(read_sdtm("ft"), "FT", adsl) |>
  mutate(PARAM = sub("^SIXMW1-", "6MWT ", PARAM))
save_adam(ad6mwt, "ad6mwt")

# ---- ADQS: Vineland-3 domain and composite standard scores ----
adqs <- build_bds(read_sdtm("qs"), "QS", adsl, keep_vars = "QSCAT") |> rename(PARCAT1 = QSCAT)
save_adam(adqs, "adqs")

# ---- ADXO: liver and spleen volume by MRI ----
adxo <- build_bds(read_sdtm("xo"), "XO", adsl)
save_adam(adxo, "adxo")
