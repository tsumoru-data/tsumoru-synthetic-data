# ADRS (RANO responses and confirmed best overall response) and ADTTE (OS,
# PFS by BICR, PFS by investigator, duration of response).
#
# Confirmed BOR (RANO): CR or PR confirmed by a scan at least 28 days later with
# the same or better response; SD needs a scan at least 42 days after
# randomisation; otherwise PD, or NE when no post-baseline scan was evaluable.
# PFS events: first PD, or death within 119 days (two scan intervals plus the
# window) of the last adequate assessment; otherwise censored at the last
# adequate assessment. New anticancer therapy before PD censors at the last
# adequate assessment before it. AVAL in days.

source("adam-common.r")

adsl <- readRDS(out_dir("adam", "adsl.rds"))
rs <- read_sdtm("rs"); cm <- read_sdtm("cm"); pr <- read_sdtm("pr")

RESPN <- c(CR = 1, PR = 2, SD = 3, PD = 4, NE = 5)
base <- adsl |> select(STUDYID, USUBJID, TRT01P, TRT01PN, TRT01A, TRT01AN, RANDDT, TRTSDT, FASFL, SAFFL,
                       STRAT1R, STRAT2R)

# ---- ADRS: per-scan overall response ---------------------------------------------
ovr <- rs |> filter(RSTESTCD == "OVRLRESP") |>
  transmute(STUDYID, USUBJID, src = if_else(RSEVAL == "INVESTIGATOR", "INV", "BICR"),
            AVALC = RSSTRESC, ADT = as.Date(RSDTC), VISIT, VISITNUM,
            SRCDOM = "RS", SRCVAR = "RSSTRESC", SRCSEQ = RSSEQ) |>
  left_join(base, by = c("STUDYID", "USUBJID"))

bor <- function(df) {
  df |> arrange(USUBJID, ADT) |> group_by(USUBJID) |>
    mutate(nxt_better = map2_lgl(ADT, AVALC, function(d, r) {
      later <- AVALC[ADT >= d + 28]
      if (!length(later)) return(FALSE)
      later <- later[seq_len(match(TRUE, later %in% c("PD", "NE", "SD"), nomatch = length(later) + 1) - 1)]
      length(later) > 0 && (r == "PR" && any(later %in% c("PR", "CR")) || r == "CR" && any(later == "CR"))
    })) |>
    summarise(STUDYID = first(STUDYID),
              AVALC = case_when(any(AVALC == "CR" & nxt_better) ~ "CR",
                                any(AVALC %in% c("CR", "PR") & nxt_better) ~ "PR",
                                any(AVALC %in% c("SD", "PR", "CR") & ADT >= first(RANDDT) + 42) ~ "SD",
                                any(AVALC == "PD") ~ "PD",
                                TRUE ~ "NE"),
              ADT = { r <- AVALC; d <- ADT
                      hit <- if (any(r %in% c("CR", "PR"))) which(r %in% c("CR", "PR"))[1]
                             else if (any(r == "PD")) which(r == "PD")[1] else length(d)
                      d[hit] },
              .groups = "drop")
}
cbor <- ovr |> filter(src == "BICR") |> bor() |>
  full_join(select(base, STUDYID, USUBJID), by = c("STUDYID", "USUBJID")) |>
  mutate(AVALC = coalesce(AVALC, "NE"))

adrs <- bind_rows(
  ovr |> mutate(PARAMCD = if_else(src == "BICR", "OVRLRESP", "OVRINV"),
                PARAM = if_else(src == "BICR", "Overall Response by BICR (RANO 2.0)",
                                "Overall Response by Investigator (RANO 2.0)")),
  cbor |> mutate(PARAMCD = "CBOR", PARAM = "Confirmed Best Overall Response by BICR (RANO 2.0)"),
  cbor |> transmute(STUDYID, USUBJID, ADT, PARAMCD = "CRSP",
                    PARAM = "Confirmed Objective Response by BICR (RANO 2.0)",
                    AVALC = if_else(AVALC %in% c("CR", "PR"), "Y", "N"))) |>
  select(-any_of(names(base)[-(1:2)])) |>
  left_join(base, by = c("STUDYID", "USUBJID")) |>
  mutate(AVAL = if_else(PARAMCD == "CRSP", if_else(AVALC == "Y", 1, 0), unname(RESPN[AVALC])),
         AVISIT = if_else(is.na(VISIT), NA_character_, visit_name(VISIT)), AVISITN = VISITNUM,
         ANL01FL = if_else(PARAMCD %in% c("CBOR", "CRSP") | !is.na(ADT), "Y", NA_character_)) |>
  derive_vars_dy(reference_date = RANDDT, source_vars = exprs(ADT)) |>
  arrange(USUBJID, PARAMCD, ADT) |>
  group_by(USUBJID) |> mutate(ASEQ = row_number()) |> ungroup() |>
  select(STUDYID, USUBJID, ASEQ, TRT01P, TRT01PN, TRT01A, TRT01AN, FASFL, SAFFL, STRAT1R, STRAT2R, RANDDT,
         PARAMCD, PARAM, AVALC, AVAL, ADT, ADY, AVISIT, AVISITN, ANL01FL, SRCDOM, SRCVAR, SRCSEQ)
save_adam(adrs, "adrs")

# ---- ADTTE -------------------------------------------------------------------------
# new anticancer therapy: subsequent therapy in CM, re-irradiation in PR
nact <- bind_rows(cm |> filter(CMCAT == "SUBSEQUENT ANTI-CANCER THERAPY") |> transmute(USUBJID, d = as.Date(CMSTDTC)),
                  pr |> filter(PRCAT == "SUBSEQUENT ANTI-CANCER THERAPY") |> transmute(USUBJID, d = as.Date(PRSTDTC))) |>
  group_by(USUBJID) |> summarise(NACTDT = min(d))

pfs <- function(src_lbl, paramcd, param) {
  sc <- ovr |> filter(src == src_lbl) |> left_join(nact, by = "USUBJID") |>
    filter(is.na(NACTDT) | ADT <= NACTDT)                    # assessments after new therapy are not used
  pd <- sc |> filter(AVALC == "PD") |> group_by(USUBJID) |> slice_min(ADT, n = 1, with_ties = FALSE) |>
    ungroup() |> select(USUBJID, PDDT = ADT, PDSEQ = SRCSEQ)
  laa <- sc |> filter(AVALC %in% c("CR", "PR", "SD")) |> group_by(USUBJID) |>
    slice_max(ADT, n = 1, with_ties = FALSE) |> ungroup() |> select(USUBJID, LAADT = ADT, LAASEQ = SRCSEQ)
  adsl |> select(STUDYID, USUBJID, RANDDT, DTHDT) |>
    left_join(pd, by = "USUBJID") |> left_join(laa, by = "USUBJID") |>
    mutate(LAA = coalesce(LAADT, RANDDT),
           pd_ok = !is.na(PDDT) & PDDT <= LAA + 119,
           dth_ok = is.na(PDDT) & !is.na(DTHDT) & DTHDT <= LAA + 119,
           ADT = case_when(pd_ok ~ PDDT, dth_ok ~ DTHDT, TRUE ~ LAA),
           CNSR = case_when(pd_ok | dth_ok ~ 0L, is.na(LAADT) ~ 2L, TRUE ~ 1L),
           EVNTDESC = case_when(pd_ok ~ "PROGRESSIVE DISEASE", dth_ok ~ "DEATH",
                                is.na(LAADT) ~ "NO ADEQUATE POST-BASELINE ASSESSMENT",
                                !is.na(PDDT) | !is.na(DTHDT) ~ "PD OR DEATH AFTER TWO OR MORE MISSED ASSESSMENTS",
                                TRUE ~ "ALIVE WITHOUT PROGRESSION"),
           CNSDTDSC = case_when(CNSR == 0 ~ NA_character_, CNSR == 2 ~ "RANDOMIZATION DATE",
                                TRUE ~ "LAST ADEQUATE TUMOR ASSESSMENT"),
           SRCDOM = case_when(pd_ok ~ "RS", dth_ok ~ "ADSL", CNSR == 2 ~ "ADSL", TRUE ~ "RS"),
           SRCVAR = case_when(pd_ok ~ "RSDTC", dth_ok ~ "DTHDT", CNSR == 2 ~ "RANDDT", TRUE ~ "RSDTC"),
           SRCSEQ = case_when(pd_ok ~ PDSEQ, CNSR == 1 ~ LAASEQ, TRUE ~ NA_real_),
           PARAMCD = paramcd, PARAM = param, STARTDT = RANDDT) |>
    select(STUDYID, USUBJID, PARAMCD, PARAM, STARTDT, ADT, CNSR, EVNTDESC, CNSDTDSC, SRCDOM, SRCVAR, SRCSEQ)
}

os <- adsl |>
  transmute(STUDYID, USUBJID, PARAMCD = "OS", PARAM = "Overall Survival", STARTDT = RANDDT,
            ADT = coalesce(DTHDT, LSTALVDT), CNSR = if_else(is.na(DTHDT), 1L, 0L),
            EVNTDESC = if_else(is.na(DTHDT), "ALIVE", "DEATH"),
            CNSDTDSC = if_else(is.na(DTHDT), "LAST KNOWN ALIVE DATE", NA_character_),
            SRCDOM = "ADSL", SRCVAR = if_else(is.na(DTHDT), "LSTALVDT", "DTHDT"), SRCSEQ = NA_real_)

# Duration of response: confirmed responders, from first response to PD or death
pfs_b <- pfs("BICR", "PFS", "Progression-free Survival by BICR (RANO 2.0)")
dor <- cbor |> filter(AVALC %in% c("CR", "PR")) |> select(USUBJID, RESPDT = ADT) |>
  inner_join(pfs_b |> mutate(PARAMCD = "DOR", PARAM = "Duration of Response by BICR (RANO 2.0)"), by = "USUBJID") |>
  mutate(STARTDT = RESPDT) |> select(-RESPDT)

# Time to treatment discontinuation (SAP 5.1.3), safety set: discontinuation for
# any reason is the event; when the reason is progression, the event date is the
# first documented PD by the investigator rather than the date treatment stopped.
# Patients still on treatment are censored at the last dose.
inv_pd <- ovr |> filter(src == "INV", AVALC == "PD") |> group_by(USUBJID) |>
  slice_min(ADT, n = 1, with_ties = FALSE) |> ungroup() |> select(USUBJID, INVPDDT = ADT, PDSEQ = SRCSEQ)
ttd <- adsl |> filter(SAFFL == "Y") |>
  left_join(inv_pd, by = "USUBJID") |>
  transmute(STUDYID, USUBJID, PARAMCD = "TTDOS", PARAM = "Time to Treatment Discontinuation", STARTDT = TRTSDT,
            ADT = case_when(EOTSTT == "ONGOING" ~ TRTEDT,
                            DCTREAS == "PROGRESSIVE DISEASE" & !is.na(INVPDDT) ~ INVPDDT,
                            TRUE ~ EOTDT),
            CNSR = if_else(EOTSTT == "ONGOING", 1L, 0L),
            EVNTDESC = if_else(EOTSTT == "ONGOING", "ON TREATMENT AT DATA CUT-OFF", paste("DISCONTINUED:", DCTREAS)),
            CNSDTDSC = if_else(EOTSTT == "ONGOING", "LAST DOSE", NA_character_),
            SRCDOM = case_when(EOTSTT == "ONGOING" ~ "ADSL", DCTREAS == "PROGRESSIVE DISEASE" & !is.na(INVPDDT) ~ "RS", TRUE ~ "ADSL"),
            SRCVAR = case_when(EOTSTT == "ONGOING" ~ "TRTEDT", DCTREAS == "PROGRESSIVE DISEASE" & !is.na(INVPDDT) ~ "RSDTC", TRUE ~ "EOTDT"),
            SRCSEQ = if_else(SRCDOM == "RS", PDSEQ, NA_real_)) |>
  # lomustine patients who crossed over: Rivo-Ect after crossover is not study
  # treatment for TTD, so anything still open at the crossover date is censored there
  left_join(select(adsl, USUBJID, CRSOVDT), by = "USUBJID") |>
  mutate(xo = !is.na(CRSOVDT) & ADT > CRSOVDT,
         CNSR = if_else(xo, 1L, CNSR), ADT = if_else(xo, CRSOVDT, ADT),
         EVNTDESC = if_else(xo, "CROSSED OVER TO RIVO-ECT", EVNTDESC),
         CNSDTDSC = if_else(xo, "CROSSOVER DATE", CNSDTDSC),
         SRCDOM = if_else(xo, "ADSL", SRCDOM), SRCVAR = if_else(xo, "CRSOVDT", SRCVAR),
         SRCSEQ = if_else(xo, NA_real_, SRCSEQ)) |>
  select(-xo, -CRSOVDT)

adtte <- bind_rows(os, pfs_b, pfs("INV", "PFSINV", "Progression-free Survival by Investigator (RANO 2.0)"), dor, ttd) |>
  left_join(select(base, STUDYID, USUBJID, TRT01P, TRT01PN, TRT01A, TRT01AN, RANDDT, FASFL, SAFFL, STRAT1R, STRAT2R),
            by = c("STUDYID", "USUBJID")) |>
  left_join(select(adsl, USUBJID, CRSOVRFL, CRSOVDT), by = "USUBJID") |>
  mutate(AVAL = as.numeric(ADT - STARTDT) + 1, AVALU = "DAYS",
         PARAMN = unname(c(OS = 1, PFS = 2, PFSINV = 3, DOR = 4, TTDOS = 5)[PARAMCD])) |>
  arrange(USUBJID, PARAMN) |>
  group_by(USUBJID) |> mutate(ASEQ = row_number()) |> ungroup() |>
  select(STUDYID, USUBJID, ASEQ, TRT01P, TRT01PN, TRT01A, TRT01AN, FASFL, SAFFL, STRAT1R, STRAT2R, CRSOVRFL, CRSOVDT, RANDDT,
         PARAMCD, PARAM, PARAMN, STARTDT, ADT, AVAL, AVALU, CNSR, EVNTDESC, CNSDTDSC, SRCDOM, SRCVAR, SRCSEQ)
save_adam(adtte, "adtte")
