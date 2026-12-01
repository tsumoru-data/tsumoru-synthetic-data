# ADSL: one record per randomised subject.
#
# Populations
#   FASFL   all randomised (36)
#   SAFFL   received any study treatment (35; the patient whose product failed
#           release had no study treatment)
#   PPROTFL FAS without important protocol deviations: excludes the untreated
#           patient and the patient enrolled with a 6MWT below the entry limit
# Stratum: urinary GAG above or below the median.
#   STRAT1R as randomised (IRT, SUPPDM.RANDSTR): used in all stratified analyses
#   STRAT1V from the verification source (screening central lab); 4 patients differ

source("adam-common.r")

dm <- read_sdtm("dm"); ds <- read_sdtm("ds"); ex <- read_sdtm("ex"); ag <- read_sdtm("ag")
ie <- read_sdtm("ie"); lb <- read_sdtm("lb"); vs <- read_sdtm("vs"); cm <- read_sdtm("cm")
sv <- read_sdtm("sv")

trt_n <- c("GX2210-cel" = 1, "Continued ERT (idursulfase)" = 2)

adsl <- dm |>
  select(STUDYID, USUBJID, SUBJID, SITEID, COUNTRY, AGE, AGEU, SEX, RACE, ETHNIC,
         ARM, ARMCD, ACTARM, ACTARMCD, ARMNRS, BRTHDTC, RFICDTC) |>
  mutate(TRT01P = ARM, TRT01PN = unname(trt_n[ARM]),
         TRT01A = if_else(is.na(ARMNRS), ACTARM, NA_character_), TRT01AN = unname(trt_n[TRT01A]),
         AGEGR1 = if_else(AGE <= 8, "5-8", "9-12"), AGEGR1N = if_else(AGE <= 8, 1, 2),
         RFICDT = as.Date(RFICDTC)) |>
  # randomisation date
  derive_vars_merged(dataset_add = ds, filter_add = DSDECOD == "RANDOMIZED",
                     new_vars = exprs(RANDDT = as.Date(DSSTDTC)), by_vars = exprs(STUDYID, USUBJID)) |>
  # start of randomised treatment: GX2210-cel infusion, or first on-study ERT dose in the ERT arm
  derive_vars_merged(dataset_add = mutate(dm, TRTSDT = as.Date(RFSTDTC)),
                     new_vars = exprs(TRTSDT), by_vars = exprs(STUDYID, USUBJID)) |>
  derive_vars_merged(dataset_add = ex |> filter(EXTRT == "IDURSULFASE") |> mutate(d = as.Date(EXSTDTC)),
                     new_vars = exprs(ERTLDT = d), order = exprs(d), mode = "last",
                     by_vars = exprs(STUDYID, USUBJID)) |>
  mutate(TRTEDT = case_when(ARMCD == "GX2210" ~ TRTSDT, ARMCD == "ERT" ~ ERTLDT)) |>
  # conditioning
  derive_vars_merged(dataset_add = ag |> filter(AGTRT == "BUSULFAN") |> mutate(d = as.Date(substr(AGSTDTC, 1, 10))),
                     new_vars = exprs(CONDSDT = d), order = exprs(AGSTDTC), mode = "first",
                     by_vars = exprs(STUDYID, USUBJID)) |>
  # month 12 visit
  derive_vars_merged(dataset_add = sv |> filter(VISIT == "MONTH 12"),
                     new_vars = exprs(M12DT = as.Date(SVSTDTC)), by_vars = exprs(STUDYID, USUBJID)) |>
  # ERT history before the study, from CM
  derive_vars_merged(dataset_add = cm |> filter(CMDECOD == "IDURSULFASE", CMCAT %in% "PRIOR MEDICATION" | as.Date(CMSTDTC) < as.Date("2024-01-01")),
                     new_vars = exprs(ERTHSDT = as.Date(CMSTDTC)), order = exprs(CMSTDTC), mode = "first",
                     by_vars = exprs(STUDYID, USUBJID)) |>
  mutate(ERTDURY = round(as.numeric(RANDDT - ERTHSDT) / 365.25, 1)) |>
  # baseline weight and height (screening)
  derive_vars_merged(dataset_add = vs |> filter(VSTESTCD == "WEIGHT", VISIT == "SCREENING"),
                     new_vars = exprs(WEIGHTBL = VSSTRESN), by_vars = exprs(STUDYID, USUBJID)) |>
  derive_vars_merged(dataset_add = vs |> filter(VSTESTCD == "HEIGHT", VISIT == "SCREENING"),
                     new_vars = exprs(HEIGHTBL = VSSTRESN), by_vars = exprs(STUDYID, USUBJID)) |>
  mutate(BMIBL = round(WEIGHTBL / (HEIGHTBL / 100)^2, 1)) |>
  # stratum: screening urinary GAG against the median of all randomised patients
  derive_vars_merged(dataset_add = lb |> filter(LBTESTCD == "GAG", VISIT == "SCREENING"),
                     new_vars = exprs(GAGSCR = LBSTRESN), by_vars = exprs(STUDYID, USUBJID)) |>
  derive_vars_merged(dataset_add = read_sdtm("suppdm") |> filter(QNAM == "RANDSTR"),
                     new_vars = exprs(STRAT1R = QVAL), by_vars = exprs(STUDYID, USUBJID)) |>
  mutate(STRAT1RN = if_else(STRAT1R == "UGAG > MEDIAN", 1, 2),
         STRAT1V = if_else(GAGSCR > median(GAGSCR), "UGAG > MEDIAN", "UGAG <= MEDIAN"),
         STRAT1VN = if_else(STRAT1V == "UGAG > MEDIAN", 1, 2)) |>
  # populations
  derive_var_merged_exist_flag(dataset_add = ex, by_vars = exprs(STUDYID, USUBJID),
                               new_var = SAFFL, condition = !is.na(EXSTDTC), false_value = "N", missing_value = "N") |>
  mutate(FASFL = "Y",
         PPROTFL = if_else(SAFFL == "Y" & !USUBJID %in% ie$USUBJID, "Y", "N"),
         EOSSTT = "ONGOING", DCUTDT = DATA_CUT,
         TRTDURD = as.integer(TRTEDT - TRTSDT) + 1L) |>
  select(STUDYID, USUBJID, SUBJID, SITEID, COUNTRY, AGE, AGEU, AGEGR1, AGEGR1N, SEX, RACE, ETHNIC,
         ARM, ARMCD, ACTARM, ACTARMCD, ARMNRS, TRT01P, TRT01PN, TRT01A, TRT01AN,
         STRAT1R, STRAT1RN, STRAT1V, STRAT1VN, GAGSCR, WEIGHTBL, HEIGHTBL, BMIBL, ERTHSDT, ERTDURY,
         RFICDT, RANDDT, CONDSDT, TRTSDT, TRTEDT, TRTDURD, ERTLDT, M12DT, DCUTDT,
         FASFL, SAFFL, PPROTFL, EOSSTT)

save_adam(adsl, "adsl")
