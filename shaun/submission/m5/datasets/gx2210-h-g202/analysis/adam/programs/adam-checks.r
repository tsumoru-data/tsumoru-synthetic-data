# ADaM checks: the unreported results must come out of the analysis datasets
# exactly as they do from SDTM (R/90_checks.R). Stops on the first failure.

source("adam-common.r")
check <- function(ok, what) {
  if (!isTRUE(ok)) stop("FAILED: ", what, call. = FALSE)
  message("ok  ", what)
}
rd <- function(n) readRDS(out_dir("adam", paste0(n, ".rds")))
adsl <- rd("adsl"); adlb <- rd("adlb"); ad6 <- rd("ad6mwt"); adxo <- rd("adxo")
adresp <- rd("adresp"); adcompos <- rd("adcompos"); adae <- rd("adae"); adex <- rd("adex")
GX <- "GX2210-cel"; ERT <- "Continued ERT (idursulfase)"

check(sum(adsl$FASFL == "Y") == 36 && sum(adsl$SAFFL == "Y") == 35 && sum(adsl$PPROTFL == "Y") == 34,
      "populations: FAS 36, SAF 35, PPS 34")
check(all(table(adsl$STRAT1R, adsl$TRT01P) == c(6, 6, 12, 12)), "randomised strata balanced: 12 GX2210-cel and 6 ERT per stratum")
check(sum(adsl$STRAT1R != adsl$STRAT1V) == 4, "4 patients with stratum as randomised differing from the verification source")
check(!anyDuplicated(adsl$USUBJID) && all(adsl$USUBJID %in% unique(adlb$USUBJID)), "ADSL one row per subject; all have lab data")

resp <- adresp |> filter(PARAMCD == "RESP", AVALC == "Y") |> count(TRT01P)
check(identical(setNames(resp$n, resp$TRT01P)[GX], c("GX2210-cel" = 15L)) && !ERT %in% resp$TRT01P,
      "primary endpoint responders: 15 GX2210-cel, 0 ERT")

m <- function(df, p, v, f = mean) {
  x <- df |> filter(PARAMCD == p, AVISIT == "Month 12", ANL01FL == "Y")
  tapply(x[[v]], x$TRT01P, f)
}
g <- m(adlb, "GAG", "PCHG")
check(abs(g[[GX]] + 38) < 0.5 && abs(g[[ERT]] - 4) < 0.5, sprintf("uGAG %% change: %.1f%% vs %.1f%%", g[[GX]], g[[ERT]]))
i <- m(adlb, "IDS", "AVAL", median)
check(abs(i[[GX]] - 41) < 0.11 && i[[ERT]] == 0, sprintf("plasma IDS median at month 12: %.1f vs below LLOQ", i[[GX]]))
w <- m(ad6, "SIXMW106", "CHG")
check(abs(w[[GX]] - 34) < 0.5 && abs(w[[ERT]] - 9) < 0.5, sprintf("6MWT change: %+.1f m vs %+.1f m", w[[GX]], w[[ERT]]))
l <- m(adxo, "LIVVOL", "PCHG")
check(abs(l[[GX]] + 11) < 0.5 && abs(l[[ERT]] + 2) < 0.5, sprintf("liver volume %% change: %.1f%% vs %.1f%%", l[[GX]], l[[ERT]]))

g3 <- adae |> filter(TRTEMFL == "Y", ATOXGRN >= 3) |> distinct(USUBJID, TRT01A) |> count(TRT01A)
check(identical(setNames(g3$n, g3$TRT01A)[c(GX, ERT)], setNames(c(21L, 2L), c(GX, ERT))),
      "patients with a grade 3+ TEAE: 21 vs 2")
sae <- adae |> filter(TRTEMFL == "Y", AESER == "Y")
check(setequal(sae$AEDECOD, c("Venoocclusive liver disease", "Delayed engraftment", "Infusion related reaction")),
      "SAEs: VOD, delayed engraftment, infusion-related reaction")
n15 <- adlb |> filter(PARAMCD == "NEUT", AVISIT == "Day 15", abs(as.integer(ATOXGR)) >= 3)
check(n_distinct(n15$USUBJID) == 21 && all(n15$TRT01A == GX), "grade 3+ neutropenia at day 15 in 21 infused patients (ADLB CTCAE v5)")
check(all(adlb |> filter(ABLFL == "Y") |> count(USUBJID, PARAMCD) |> pull(n) == 1), "one baseline per subject and parameter")

sc <- adcompos |> filter(PARAMCD == "COMPSC")
check(sum(sc$AVAL) == 0 && mean(sc$AVAL[sc$TRT01P == GX]) > mean(sc$AVAL[sc$TRT01P == ERT]),
      "composite: scores sum to zero and favour GX2210-cel")
check(sum(adex$PARAMCD == "CELLDOSE") == 23 && all(adex$AVAL[adex$PARAMCD == "CELLDOSE"] >= 2),
      "23 cell doses, all at or above the 2.0 release minimum")
