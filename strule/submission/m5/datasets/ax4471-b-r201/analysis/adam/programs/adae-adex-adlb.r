# ADAE (OCCDS), ADEX, ADLB, ADVS.
#
# ADAE: treatment-emergent = starting on or after the first dose and no later
# than 30 days after the last dose. AESIFL/AESICAT from the adjudication
# committee (CE, linked by RELREC): confirmed events only.
# ADEX: one record per administration (PARAMCD DOSE) plus subject-level
# parameters: administrations, duration, cumulative dose, relative dose
# intensity and any dose reduction.
# ADLB: CTCAE v5 grades (admiral, atoxgr_criteria_ctcv5).

source("adam-common.r")
adsl <- readRDS(out_dir("adam", "adsl.rds"))
ae <- read_sdtm("ae"); ex <- read_sdtm("ex"); ce <- read_sdtm("ce"); relrec <- read_sdtm("relrec")

adsl_vars <- exprs(TRT01P, TRT01PN, TRT01A, TRT01AN, TRTSDT, TRTEDT, RANDDT, AGE, AGEGR1, SEX, REGION1,
                   STRAT1R, STRAT2R, SAFFL, FASFL)

# ---- ADAE ----
aesi <- relrec |> filter(RDOMAIN == "CE") |> transmute(USUBJID, RELID, CESEQ = as.numeric(IDVARVAL)) |>
  inner_join(relrec |> filter(RDOMAIN == "AE") |> transmute(USUBJID, RELID, AESEQ = as.numeric(IDVARVAL)),
             by = c("USUBJID", "RELID")) |>
  inner_join(ce |> select(USUBJID, CESEQ, CEDECOD, CEOCCUR), by = c("USUBJID", "CESEQ")) |>
  transmute(USUBJID, AESEQ, AESIADJ = CEOCCUR, AESICAT = if_else(CEOCCUR == "Y", CEDECOD, NA_character_))

adae <- ae |>
  derive_vars_merged(dataset_add = adsl, new_vars = adsl_vars, by_vars = exprs(STUDYID, USUBJID)) |>
  derive_vars_dt(new_vars_prefix = "AST", dtc = AESTDTC) |>
  derive_vars_dt(new_vars_prefix = "AEN", dtc = AEENDTC) |>
  derive_vars_dy(reference_date = TRTSDT, source_vars = exprs(ASTDT, AENDT)) |>
  derive_var_trtemfl(start_date = ASTDT, end_date = AENDT, trt_start_date = TRTSDT, trt_end_date = TRTEDT,
                     end_window = 30) |>
  left_join(aesi, by = c("USUBJID", "AESEQ")) |>
  mutate(AESIFL = if_else(AESIADJ %in% "Y", "Y", "N"),
         ATOXGR = AETOXGR, ATOXGRN = as.numeric(AETOXGR),
         AREL = AEREL) |>
  restrict_derivation(derivation = derive_var_extreme_flag,
                      args = params(by_vars = exprs(USUBJID), order = exprs(ASTDT, AESEQ), new_var = AOCCFL, mode = "first"),
                      filter = TRTEMFL == "Y") |>
  restrict_derivation(derivation = derive_var_extreme_flag,
                      args = params(by_vars = exprs(USUBJID, AEBODSYS), order = exprs(ASTDT, AESEQ), new_var = AOCCSFL, mode = "first"),
                      filter = TRTEMFL == "Y") |>
  restrict_derivation(derivation = derive_var_extreme_flag,
                      args = params(by_vars = exprs(USUBJID, AEBODSYS, AEDECOD), order = exprs(ASTDT, AESEQ), new_var = AOCCPFL, mode = "first"),
                      filter = TRTEMFL == "Y") |>
  select(STUDYID, USUBJID, AESEQ, AETERM, AEDECOD, AEBODSYS, AESOC, AELLT, AESER, AESHOSP, AESLIFE, AEREL, AREL,
         AEACN, AEOUT, AETOXGR, ATOXGR, ATOXGRN, AESTDTC, AEENDTC, ASTDT, AENDT, ASTDY, AENDY,
         TRTEMFL, AESIFL, AESICAT, AESIADJ, AOCCFL, AOCCSFL, AOCCPFL, !!!adsl_vars)
save_adam(adae, "adae")

# ---- ADEX ----
exd <- ex |> mutate(ADT = as.Date(EXSTDTC)) |>
  inner_join(select(adsl, USUBJID, TRTSDT, TRTEDT, TRT01A), by = "USUBJID")
dose_rec <- exd |>
  transmute(STUDYID, USUBJID, PARAMCD = if_else(EXTRT == "LOMUSTINE", "LOMUDOSE", "RIVODOSE"),
            PARAM = if_else(EXTRT == "LOMUSTINE", "Lomustine dose administered (mg/m2)", "Rivo-Ect dose administered (mg/kg)"),
            AVAL = EXDOSE, ADT, AVISIT = visit_name(VISIT), AVISITN = VISITNUM,
            SRCDOM = "EX", SRCVAR = "EXDOSE", SRCSEQ = EXSEQ)
# planned dose intensity per 21 or 42 days; RDI = actual over planned for the
# time from first dose to the end of the last cycle
summ <- exd |>
  group_by(STUDYID, USUBJID, EXTRT) |>
  summarise(NADMIN = n(), CUMDOSE = sum(EXDOSE), DOSRED = as.numeric(any(EXDOSE < max(EXDOSE))),
            TRTSDT = first(TRTSDT), TRTEDT = first(TRTEDT), .groups = "drop") |>
  mutate(cyc = if_else(EXTRT == "LOMUSTINE", 42, 21),
         plan = if_else(EXTRT == "LOMUSTINE", LOMU_DOSE, RIVO_DOSE),
         DURD = as.numeric(TRTEDT - TRTSDT) + cyc,          # treatment duration including the last cycle
         RDI = round(100 * CUMDOSE / (plan * DURD / cyc), 1))
xparams <- tibble::tribble(
  ~PARAMCD,  ~PARAM,                                                     ~PARAMN,
  "NADMIN",  "Number of administrations",                                 1,
  "DURD",    "Duration of treatment including the last cycle (days)",    2,
  "CUMDOSE", "Cumulative dose",                                           3,
  "RDI",     "Relative dose intensity (%)",                               4,
  "DOSRED",  "Any dose reduction (1 = yes)",                              5
)
adex <- bind_rows(
  summ |> select(STUDYID, USUBJID, EXTRT, NADMIN, DURD, CUMDOSE, RDI, DOSRED) |>
    pivot_longer(-c(STUDYID, USUBJID, EXTRT), names_to = "PARAMCD", values_to = "AVAL") |>
    left_join(xparams, by = "PARAMCD") |>
    # cumulative dose has different units by drug, so one parameter per drug
    mutate(PARAMCD = if_else(PARAMCD == "CUMDOSE", if_else(EXTRT == "LOMUSTINE", "LOMUCUMD", "RIVOCUMD"), PARAMCD),
           PARAM = if_else(PARAMCD == "LOMUCUMD", "Cumulative lomustine dose (mg/m2)",
                           if_else(PARAMCD == "RIVOCUMD", "Cumulative Rivo-Ect dose (mg/kg)", PARAM))) |>
    select(-EXTRT),
  dose_rec |> mutate(PARAMN = 6)) |>
  derive_vars_merged(dataset_add = adsl, by_vars = exprs(STUDYID, USUBJID),
                     new_vars = exprs(TRT01P, TRT01PN, TRT01A, TRT01AN, TRTSDT, TRTEDT, SAFFL)) |>
  mutate(AVALC = if_else(PARAMCD == "DOSRED", if_else(AVAL == 1, "Y", "N"), NA_character_)) |>
  arrange(USUBJID, PARAMN, ADT) |>
  group_by(USUBJID) |> mutate(ASEQ = row_number()) |> ungroup() |>
  select(STUDYID, USUBJID, ASEQ, TRT01P, TRT01PN, TRT01A, TRT01AN, SAFFL, TRTSDT, TRTEDT,
         PARAMCD, PARAM, PARAMN, AVAL, AVALC, ADT, AVISIT, AVISITN, SRCDOM, SRCVAR, SRCSEQ)
save_adam(adex, "adex")

# ---- ADLB ----
tox_terms <- tibble::tribble(
  ~PARAMCD, ~ATOXDSCL,                    ~ATOXDSCH,
  "NEUT",   "Neutrophil count decreased", NA,
  "PLAT",   "Platelet count decreased",   NA,
  "WBC",    "White blood cell decreased", NA,
  "LYM",    "Lymphocyte count decreased", NA,
  "HGB",    "Anemia",                     NA,
  "ALT",    NA,                           "Alanine aminotransferase increased",
  "AST",    NA,                           "Aspartate aminotransferase increased",
  "BILI",   NA,                           "Blood bilirubin increased"
)
adlb <- build_bds(read_sdtm("lb"), "LB", adsl, keep_vars = c("LBCAT", "LBSTNRLO", "LBSTNRHI", "LBNRIND")) |>
  rename(PARCAT1 = LBCAT, ANRLO = LBSTNRLO, ANRHI = LBSTNRHI, ANRIND = LBNRIND) |>
  mutate(AVALU = sub(".*\\((.*)\\)$", "\\1", PARAM)) |>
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
  # potentially clinically significant liver values, SAP Table 3.2 (post-baseline only)
  mutate(PCSFL = case_when(
    !PARAMCD %in% c("ALT", "AST", "BILI") | ABLFL %in% "Y" | is.na(AVAL) | ADT <= TRTSDT ~ NA_character_,
    PARAMCD == "BILI" ~ if_else(AVAL > 2 * ANRHI, "Y", "N"),
    BNRIND %in% "HIGH" ~ if_else(AVAL > 2 * BASE, "Y", "N"),
    TRUE ~ if_else(AVAL > 3 * ANRHI, "Y", "N"))) |>
  select(-AVALU)
save_adam(adlb, "adlb")
