# ADSL (ADaMIG 1.3). One record per randomised patient.
# Populations: FAS (all randomised, by randomised arm), SAF (at least one dose,
# by treatment received), PK (Rivo-Ect patients with at least one measurable
# concentration). Strata: STRATxR as entered in the IRT (SUPPDM), STRATxV as
# verified (central MGMT result in GF, baseline KPS in RS).

source("adam-common.r")

dm <- read_sdtm("dm"); ex <- read_sdtm("ex"); ds <- read_sdtm("ds"); suppdm <- read_sdtm("suppdm")
gf <- read_sdtm("gf"); mi <- read_sdtm("mi"); rs <- read_sdtm("rs"); vs <- read_sdtm("vs")
cm <- read_sdtm("cm"); dd <- read_sdtm("dd"); pc <- read_sdtm("pc"); sv <- read_sdtm("sv")

adsl <- dm |>
  select(STUDYID, USUBJID, SUBJID, SITEID, COUNTRY, AGE, AGEU, SEX, RACE, ETHNIC,
         ARM, ARMCD, ACTARM, ACTARMCD, ARMNRS, DTHFL) |>
  mutate(TRT01P = ARM, TRT01PN = if_else(ARMCD == "RIVO", 1, 2),
         TRT01A = ACTARM, TRT01AN = if_else(is.na(ACTARMCD), NA_real_, if_else(ACTARMCD == "RIVO", 1, 2)),
         REGION1 = case_when(COUNTRY %in% c("USA", "CAN") ~ "North America",
                             COUNTRY == "AUS" ~ "Asia-Pacific", TRUE ~ "Europe"),
         AGEGR1 = if_else(AGE < 65, "<65", ">=65"), AGEGR1N = if_else(AGE < 65, 1, 2)) |>
  derive_vars_merged(dataset_add = dm, by_vars = exprs(STUDYID, USUBJID),
                     new_vars = exprs(RFICDT = as.Date(RFICDTC), RANDDT = as.Date(RFSTDTC),
                                      DTHDT = as.Date(DTHDTC), LSTALVDT = as.Date(RFPENDTC)))

# Treatment dates from EX
adsl <- adsl |>
  derive_vars_merged(dataset_add = ex |> mutate(EXSTDT = as.Date(EXSTDTC)),
                     by_vars = exprs(STUDYID, USUBJID), order = exprs(EXSTDT),
                     new_vars = exprs(TRTSDT = EXSTDT), mode = "first") |>
  derive_vars_merged(dataset_add = ex |> mutate(EXENDT = as.Date(EXENDTC)),
                     by_vars = exprs(STUDYID, USUBJID), order = exprs(EXENDT),
                     new_vars = exprs(TRTEDT = EXENDT), mode = "last") |>
  mutate(TRTDURD = as.integer(TRTEDT - TRTSDT) + 1L)

# Disposition: end of treatment and end of study
eot <- ds |> filter(DSSCAT == "STUDY TREATMENT") |> transmute(USUBJID, EOTDT = as.Date(DSSTDTC), DCTREAS = DSDECOD)
eos <- ds |> filter(DSSCAT == "STUDY PARTICIPATION") |> transmute(USUBJID, EOSDT = as.Date(DSSTDTC), DCSREAS = DSDECOD)
adsl <- adsl |>
  left_join(eot, by = "USUBJID") |> left_join(eos, by = "USUBJID") |>
  mutate(EOTSTT = case_when(is.na(TRTSDT) ~ "NOT STARTED", is.na(DCTREAS) ~ "ONGOING", TRUE ~ "DISCONTINUED"),
         EOSSTT = if_else(is.na(DCSREAS), "ONGOING", "DISCONTINUED"),
         DCUTDT = DATA_CUT)

# Death cause
adsl <- adsl |> left_join(dd |> transmute(USUBJID, DTHCAUS = DDSTRESC), by = "USUBJID")

# Populations
pkpos <- pc |> filter(!is.na(PCSTRESN)) |> distinct(USUBJID)
adsl <- adsl |>
  mutate(ITTFL = "Y", FASFL = "Y",
         SAFFL = if_else(!is.na(TRTSDT), "Y", "N"),
         PKFL = if_else(ACTARMCD %in% "RIVO" & USUBJID %in% pkpos$USUBJID, "Y", "N"))

# Strata: IRT (SUPPDM) and verified
irt <- suppdm |> select(USUBJID, QNAM, QVAL) |> pivot_wider(names_from = QNAM, values_from = QVAL)
mgmt <- gf |> filter(GFTESTCD == "METHYL") |> transmute(USUBJID, MGMT = coalesce(GFSTRESC, "UNKNOWN"))
kps <- rs |> filter(RSTESTCD == "KPSS0101", RSDY <= 1) |> group_by(USUBJID) |> slice_max(RSDTC, n = 1) |>
  ungroup() |> transmute(USUBJID, KPSBL = RSSTRESN)
strat_n <- function(x) unname(c(METHYLATED = 1, UNMETHYLATED = 2, UNKNOWN = 3, `90-100` = 1, `70-80` = 2)[x])
adsl <- adsl |>
  left_join(irt, by = "USUBJID") |> left_join(mgmt, by = "USUBJID") |> left_join(kps, by = "USUBJID") |>
  mutate(STRAT1R = STRMGMT, STRAT1RN = strat_n(STRAT1R), STRAT2R = STRKPS, STRAT2RN = strat_n(STRAT2R),
         STRAT1V = MGMT, STRAT1VN = strat_n(STRAT1V),
         STRAT2V = if_else(KPSBL >= 90, "90-100", "70-80"), STRAT2VN = strat_n(STRAT2V)) |>
  select(-STRMGMT, -STRKPS, -MGMT)

# Crossover to Rivo-Ect after progression (lomustine arm, after the interim)
xo <- cm |> filter(CMCAT == "SUBSEQUENT ANTI-CANCER THERAPY", CMTRT == "RIVOSUMAB ENTECTIN") |>
  group_by(USUBJID) |> summarise(CRSOVDT = min(as.Date(CMSTDTC)))
adsl <- adsl |> left_join(xo, by = "USUBJID") |>
  mutate(CRSOVRFL = if_else(!is.na(CRSOVDT), "Y", "N"))

# Baseline characteristics
fn14 <- mi |> filter(MITESTCD == "TNFR12A") |>
  transmute(USUBJID, MITSTDTL, val = MISTRESC) |>
  pivot_wider(names_from = MITSTDTL, values_from = val) |>
  transmute(USUBJID, FN14INT = `STAINING INTENSITY`, FN14PCT = as.numeric(`PERCENT POSITIVE CELL`),
            FN14HIFL = if_else(FN14INT == "3+", "Y", "N"))
vsbl <- vs |> filter(VSLOBXFL %in% "Y", VSTESTCD %in% c("WEIGHT", "HEIGHT")) |>
  select(USUBJID, VSTESTCD, VSSTRESN) |> pivot_wider(names_from = VSTESTCD, values_from = VSSTRESN)
steroid <- cm |> filter(CMTRT == "DEXAMETHASONE", CMSTDTC <= coalesce(dm$RFXSTDTC, dm$RFSTDTC)[match(USUBJID, dm$USUBJID)]) |>
  distinct(USUBJID)
adsl <- adsl |>
  left_join(fn14, by = "USUBJID") |>
  left_join(vsbl |> transmute(USUBJID, WEIGHTBL = WEIGHT, HEIGHTBL = HEIGHT), by = "USUBJID") |>
  mutate(BSABL = round(sqrt(HEIGHTBL * WEIGHTBL / 3600), 2),
         STERBLFL = if_else(USUBJID %in% steroid$USUBJID, "Y", "N"))

adsl <- adsl |>
  select(STUDYID, USUBJID, SUBJID, SITEID, COUNTRY, REGION1, AGE, AGEU, AGEGR1, AGEGR1N, SEX, RACE, ETHNIC,
         ARM, ARMCD, ACTARM, ACTARMCD, ARMNRS, TRT01P, TRT01PN, TRT01A, TRT01AN,
         ITTFL, FASFL, SAFFL, PKFL,
         STRAT1R, STRAT1RN, STRAT2R, STRAT2RN, STRAT1V, STRAT1VN, STRAT2V, STRAT2VN,
         KPSBL, FN14INT, FN14PCT, FN14HIFL, STERBLFL, CRSOVRFL, CRSOVDT, WEIGHTBL, HEIGHTBL, BSABL,
         RFICDT, RANDDT, TRTSDT, TRTEDT, TRTDURD, EOTSTT, EOTDT, DCTREAS, EOSSTT, EOSDT, DCSREAS,
         DTHFL, DTHDT, DTHCAUS, LSTALVDT, DCUTDT) |>
  arrange(USUBJID)
save_adam(adsl, "adsl")
