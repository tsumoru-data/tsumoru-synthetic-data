# Re-prove the pinned results from ADaM alone. The build stops if any fails.

source("adam-common.r")
suppressPackageStartupMessages(library(survival))
rd <- function(x) readRDS(out_dir("adam", paste0(x, ".rds")))
adsl <- rd("adsl"); adtte <- rd("adtte"); adrs <- rd("adrs"); adae <- rd("adae"); adex <- rd("adex")

ok <- 0L
check <- function(cond, what) {
  if (!isTRUE(cond)) stop("ADaM CHECK FAILED: ", what, call. = FALSE)
  ok <<- ok + 1L
}
tte <- function(p) adtte |> filter(PARAMCD == p) |> mutate(rivo = TRT01PN == 1, evt = 1 - CNSR)
cox <- function(d) {
  f <- coxph(Surv(AVAL, evt) ~ rivo + strata(STRAT1R, STRAT2R), data = d)
  lr <- survdiff(Surv(AVAL, evt) ~ rivo + strata(STRAT1R, STRAT2R), data = d)
  c(hr = unname(exp(coef(f))), exp(confint(f))[1, ], p = pchisq(lr$chisq, 1, lower.tail = FALSE))
}
med <- function(d) {
  m <- summary(survfit(Surv(AVAL / DAYS_PER_MONTH, evt) ~ TRT01PN, data = d))$table[, "median"]
  round(unname(m), 1)                                # TRT01PN 1 = Rivo-Ect, 2 = lomustine
}

check(nrow(adsl) == 425 && sum(adsl$TRT01PN == 1) == 214, "FAS 214 vs 211")
check(sum(adsl$SAFFL == "Y") == 423, "SAF 423")

os <- tte("OS"); s <- cox(os)
check(round(s[["hr"]], 2) == PIN$os_hr, "OS HR 0.68")
check(round(s[[2]], 2) == PIN$os_lcl && round(s[[3]], 2) == PIN$os_ucl, "OS CI 0.54 to 0.86")
check(round(s[["p"]], 4) == PIN$os_p, "OS p 0.0011")
check(identical(med(os), unname(PIN$os_med[c("RIVO", "LOMU")])), "median OS 11.4 vs 8.3")
check(sum(os$evt) == 306, "306 deaths")

pfs <- tte("PFS"); sp <- cox(pfs)
check(identical(med(pfs), c(3.9, 2.0)), "median PFS (BICR) 3.9 vs 2.0 months")
check(round(sp[["hr"]], 2) == 0.41, "PFS HR 0.41")

resp <- adrs |> filter(PARAMCD == "CRSP") |> count(TRT01PN, AVALC)
check(resp$n[resp$TRT01PN == 1 & resp$AVALC == "Y"] == PIN$n_resp[["RIVO"]] &&
      resp$n[resp$TRT01PN == 2 & resp$AVALC == "Y"] == PIN$n_resp[["LOMU"]], "confirmed responders 34 vs 9")

te <- adae |> filter(TRTEMFL == "Y", SAFFL == "Y")
n_saf <- table(adsl$TRT01AN[adsl$SAFFL == "Y"])
g3 <- te |> filter(ATOXGRN >= 3) |> distinct(USUBJID, TRT01AN) |> count(TRT01AN)
check(all(round(100 * g3$n / n_saf[as.character(g3$TRT01AN)]) == c(53, 40)), "grade 3+ TEAE 53% vs 40%")
pn <- te |> filter(AEDECOD == "Peripheral sensory neuropathy") |> distinct(USUBJID, TRT01AN) |> count(TRT01AN)
check(all(round(100 * pn$n / n_saf[as.character(pn$TRT01AN)]) == c(39, 3)), "peripheral sensory neuropathy 39% vs 3%")
check(all(adae$AESIFL[adae$AESICAT %in% "PERIPHERAL NEUROPATHY"] == "Y"), "adjudicated AESIs flagged")

red <- adex |> filter(PARAMCD == "DOSRED", AVAL == 1) |> distinct(USUBJID)
check(nrow(red) == sum(te$AEDECOD == "Peripheral sensory neuropathy" & te$AEACN == "DOSE REDUCED"),
      "dose reductions match grade 2 neuropathy")

# SAP 5.1.3: TTD on the safety set; discontinuation for PD uses the investigator PD date
ttd <- tte("TTDOS") |> left_join(select(adsl, USUBJID, DCTREAS, EOTSTT, TRTSDT), by = "USUBJID")
check(nrow(ttd) == sum(adsl$SAFFL == "Y") && all(ttd$STARTDT == ttd$TRTSDT), "TTDOS one record per treated patient from first dose")
check(all((ttd$CNSR == 1) == (ttd$EOTSTT == "ONGOING")), "TTDOS censored only while on treatment")
pdi <- adrs |> filter(PARAMCD == "OVRINV", AVALC == "PD") |> group_by(USUBJID) |> summarise(pd = min(ADT))
x <- ttd |> filter(DCTREAS == "PROGRESSIVE DISEASE") |> inner_join(pdi, by = "USUBJID")
check(all(x$ADT == x$pd), "TTDOS event at the investigator PD date when stopped for progression")

message("ADaM checks passed: ", ok)
