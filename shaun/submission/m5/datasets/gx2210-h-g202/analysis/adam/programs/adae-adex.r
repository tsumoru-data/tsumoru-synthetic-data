# ADAE (OCCDS) and ADEX (BDS, one record per subject per exposure parameter).
#
# ADAE: treatment-emergent = starting on or after TRTSDT (the GX2210-cel infusion,
# or the first on-study ERT dose). APHASE separates conditioning (busulfan to the
# day before infusion) from the period after the start of randomised treatment.
# ADEX parameters: GX2210-cel CD34+ dose, idursulfase infusions and cumulative
# dose from randomisation to month 12, and cumulative busulfan dose.

source("adam-common.r")
adsl <- readRDS(out_dir("adam", "adsl.rds"))
ae <- read_sdtm("ae"); ex <- read_sdtm("ex"); ag <- read_sdtm("ag")

adsl_vars <- exprs(TRT01P, TRT01PN, TRT01A, TRT01AN, TRTSDT, TRTEDT, CONDSDT, RANDDT, M12DT,
                   STRAT1R, AGE, AGEGR1, SAFFL, FASFL)

# ---- ADAE ----
adae <- ae |>
  derive_vars_merged(dataset_add = adsl, new_vars = adsl_vars, by_vars = exprs(STUDYID, USUBJID)) |>
  derive_vars_dt(new_vars_prefix = "AST", dtc = AESTDTC) |>
  derive_vars_dt(new_vars_prefix = "AEN", dtc = AEENDTC) |>
  derive_vars_dy(reference_date = TRTSDT, source_vars = exprs(ASTDT, AENDT)) |>
  derive_var_trtemfl(start_date = ASTDT, end_date = AENDT, trt_start_date = TRTSDT, trt_end_date = NULL) |>
  mutate(APHASE = case_when(!is.na(CONDSDT) & ASTDT >= CONDSDT & ASTDT < TRTSDT ~ "CONDITIONING",
                            ASTDT >= TRTSDT ~ "ON TREATMENT",
                            TRUE ~ "PRE-TREATMENT"),
         ATOXGR = AETOXGR, ATOXGRN = as.numeric(AETOXGR),
         ASEV = NA_character_) |>
  # first occurrence flags among TEAEs: any, by SOC, by PT
  restrict_derivation(derivation = derive_var_extreme_flag,
                      args = params(by_vars = exprs(USUBJID), order = exprs(ASTDT, AESEQ), new_var = AOCCFL, mode = "first"),
                      filter = TRTEMFL == "Y") |>
  restrict_derivation(derivation = derive_var_extreme_flag,
                      args = params(by_vars = exprs(USUBJID, AEBODSYS), order = exprs(ASTDT, AESEQ), new_var = AOCCSFL, mode = "first"),
                      filter = TRTEMFL == "Y") |>
  restrict_derivation(derivation = derive_var_extreme_flag,
                      args = params(by_vars = exprs(USUBJID, AEBODSYS, AEDECOD), order = exprs(ASTDT, AESEQ), new_var = AOCCPFL, mode = "first"),
                      filter = TRTEMFL == "Y") |>
  select(STUDYID, USUBJID, AESEQ, AETERM, AEDECOD, AEBODSYS, AESOC, AELLT, AESER, AESHOSP, AEREL, AEACN, AEOUT,
         AETOXGR, ATOXGR, ATOXGRN, AESTDTC, AEENDTC, ASTDT, AENDT, ASTDY, AENDY,
         TRTEMFL, APHASE, AOCCFL, AOCCSFL, AOCCPFL, EPOCH, !!!adsl_vars)
save_adam(adae, "adae")

# ---- ADEX ----
ex_d <- ex |> mutate(d = as.Date(EXSTDTC)) |>
  inner_join(select(adsl, USUBJID, RANDDT, M12DT), by = "USUBJID")

ert <- ex_d |> filter(EXTRT == "IDURSULFASE", d >= RANDDT, d <= M12DT) |>
  group_by(STUDYID, USUBJID) |>
  summarise(ERTNINF = n(), ERTCUMD = sum(EXDOSE), .groups = "drop")
cel <- ex_d |> filter(EXTRT == "GX2210-CEL") |> transmute(STUDYID, USUBJID, CELLDOSE = EXDOSE)
bu  <- ag |> filter(AGTRT == "BUSULFAN") |> group_by(STUDYID, USUBJID) |>
  summarise(BUCUMD = sum(AGDOSE), .groups = "drop")

xparams <- tibble::tribble(
  ~PARAMCD,   ~PARAM,                                                           ~PARAMN,
  "CELLDOSE", "GX2210-cel CD34+ cell dose (10^6 cells/kg)",                      1,
  "ERTNINF",  "Number of idursulfase infusions, randomisation to month 12",      2,
  "ERTCUMD",  "Cumulative idursulfase dose, randomisation to month 12 (mg/kg)",  3,
  "BUCUMD",   "Cumulative busulfan dose (mg/kg)",                                4
)

adex <- adsl |> filter(SAFFL == "Y") |>
  select(STUDYID, USUBJID, TRT01P, TRT01PN, TRT01A, TRT01AN, TRTSDT, TRTEDT, SAFFL) |>
  left_join(cel, by = c("STUDYID", "USUBJID")) |>
  left_join(ert, by = c("STUDYID", "USUBJID")) |>
  left_join(bu, by = c("STUDYID", "USUBJID")) |>
  mutate(ERTNINF = coalesce(as.numeric(ERTNINF), 0), ERTCUMD = coalesce(ERTCUMD, 0)) |>
  pivot_longer(c(CELLDOSE, ERTNINF, ERTCUMD, BUCUMD), names_to = "PARAMCD", values_to = "AVAL") |>
  filter(!is.na(AVAL)) |>
  left_join(xparams, by = "PARAMCD") |>
  arrange(USUBJID, PARAMN) |>
  group_by(USUBJID) |> mutate(ASEQ = row_number()) |> ungroup()
save_adam(adex, "adex")
