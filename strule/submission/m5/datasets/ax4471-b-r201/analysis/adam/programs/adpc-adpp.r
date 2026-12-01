# ADPC and ADPP (ADaMIG 1.3 BDS; ADaM PK conventions for nominal and actual
# times). PK population only. BLQ results are set to 0 for summaries
# (BLQFL = "Y"). Times in hours: NFRLT/AFRLT from the first dose, NRRLT/ARRLT
# from the start of the reference (current cycle) infusion.

source("adam-common.r")
adsl <- readRDS(out_dir("adam", "adsl.rds")) |> filter(PKFL == "Y")
pc <- read_sdtm("pc"); pp <- read_sdtm("pp")

ANALYTE <- c(AX4471 = "Rivo-Ect conjugated antibody", AX4471TA = "Rivo-Ect total antibody", MMAE = "Unconjugated MMAE")
tpt_h <- function(x) as.numeric(sub("^PT(-?[0-9.]+)H$", "\\1", x))
dtm <- function(x) as.POSIXct(x, format = "%Y-%m-%dT%H:%M", tz = "UTC")

first_dose <- pc |> group_by(USUBJID) |> summarise(FDOSEDTM = min(dtm(PCRFTDTC)))
adpc <- pc |>
  inner_join(select(adsl, STUDYID, USUBJID, TRT01A, TRT01AN, PKFL), by = c("STUDYID", "USUBJID")) |>
  left_join(first_dose, by = "USUBJID") |>
  mutate(PARAMCD = PCTESTCD, PARAM = paste0(ANALYTE[PCTESTCD], " concentration (", PCSTRESU, ")"),
         PARCAT1 = PCSPEC,
         BLQFL = if_else(PCSTRESC == "BLQ", "Y", NA_character_),
         AVAL = if_else(BLQFL %in% "Y", 0, PCSTRESN), AVALU = PCSTRESU, LLOQ = PCLLOQ,
         ADTM = dtm(PCDTC), ADT = as.Date(ADTM), REFDTM = dtm(PCRFTDTC),
         NRRLT = tpt_h(PCELTM),
         ARRLT = round(as.numeric(difftime(ADTM, REFDTM, units = "hours")), 2),
         AFRLT = round(as.numeric(difftime(ADTM, FDOSEDTM, units = "hours")), 2),
         cyc = as.integer(sub("^CYCLE ([0-9]+) DAY 1$", "\\1", VISIT)),
         NFRLT = (cyc - 1) * 21 * 24 + NRRLT,
         RRLTU = "h", FRLTU = "h",
         AVISIT = visit_name(VISIT), AVISITN = VISITNUM, ATPT = PCTPT, ATPTN = PCTPTNUM,
         ANL01FL = "Y", SRCDOM = "PC", SRCVAR = "PCSTRESN", SRCSEQ = PCSEQ) |>
  arrange(USUBJID, PARAMCD, ADTM) |>
  group_by(USUBJID) |> mutate(ASEQ = row_number()) |> ungroup() |>
  select(STUDYID, USUBJID, ASEQ, TRT01A, TRT01AN, PKFL, PARAMCD, PARAM, PARCAT1, AVAL, AVALU, BLQFL, LLOQ,
         ADT, ADTM, AVISIT, AVISITN, ATPT, ATPTN, NFRLT, AFRLT, FRLTU, NRRLT, ARRLT, RRLTU,
         ANL01FL, SRCDOM, SRCVAR, SRCSEQ)
save_adam(adpc, "adpc")

adpp <- pp |>
  inner_join(select(adsl, STUDYID, USUBJID, TRT01A, TRT01AN, PKFL), by = c("STUDYID", "USUBJID")) |>
  # PARAMCD must identify one parameter: analyte prefix A (ADC), T (total antibody), M (MMAE)
  mutate(PARAMCD = paste0(c(AX4471 = "A", AX4471TA = "T", MMAE = "M")[PPCAT], PPTESTCD), PARCAT1 = PPCAT,
         PARAM = paste0(ANALYTE[PPCAT], ": ", PPTEST, " (", PPSTRESU, ")"),
         AVAL = PPSTRESN, AVALU = PPSTRESU, AVISIT = visit_name(VISIT), AVISITN = VISITNUM,
         ANL01FL = "Y", SRCDOM = "PP", SRCVAR = "PPSTRESN", SRCSEQ = PPSEQ) |>
  arrange(USUBJID, AVISITN, PARCAT1, PARAMCD) |>
  group_by(USUBJID) |> mutate(ASEQ = row_number()) |> ungroup() |>
  select(STUDYID, USUBJID, ASEQ, TRT01A, TRT01AN, PKFL, PARAMCD, PARAM, PARCAT1, AVAL, AVALU,
         AVISIT, AVISITN, ANL01FL, SRCDOM, SRCVAR, SRCSEQ)
save_adam(adpp, "adpp")
