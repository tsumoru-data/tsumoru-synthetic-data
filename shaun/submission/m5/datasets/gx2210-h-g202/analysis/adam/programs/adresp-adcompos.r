# Endpoint datasets: ADRESP (primary endpoint) and ADCOMPOS (ranked composite).
#
# ADRESP, one record per FAS subject per parameter, at month 12:
#   ERTFREE  no idursulfase dose after study day 98 (the day 90 ERT decision plus
#            one week) up to and including the month 12 visit. Patients in the
#            ERT arm and patients not infused with GX2210-cel are not ERT-free.
#   GAGCRIT  urinary GAG at month 12 no more than 20% above baseline
#   RESP     responder: ERTFREE and GAGCRIT both met (primary endpoint)
# Missing month 12 data count as not met.
#
# ADCOMPOS: ranked composite of 6MWT and percent predicted FVC change at month 12
# (CDISC Rare Diseases TAUG v1.0, section 10.1), pairwise comparison in the
# Finkelstein-Schoenfeld manner. Each FAS subject is compared with every other:
# first on 6MWT change (a difference of more than 10 m decides), and if that
# ties, on FVC % predicted change (more than 2 percentage points decides).
# COMPSC = wins minus losses; COMPRK = rank of COMPSC (1 = best).

source("adam-common.r")
adsl  <- readRDS(out_dir("adam", "adsl.rds"))
adlb  <- readRDS(out_dir("adam", "adlb.rds"))
ad6   <- readRDS(out_dir("adam", "ad6mwt.rds"))
adre  <- readRDS(out_dir("adam", "adre.rds"))
ex    <- read_sdtm("ex")

ERT_DECISION_DY <- 98
GAG_LIMIT_PCHG  <- 20
WALK_MARGIN     <- 10   # m
FVC_MARGIN      <- 2    # percentage points

base <- adsl |> filter(FASFL == "Y") |>
  select(STUDYID, USUBJID, TRT01P, TRT01PN, TRT01A, TRT01AN, STRAT1R, STRAT1RN,
         TRTSDT, M12DT, FASFL, SAFFL, PPROTFL)

# ---- ADRESP ----
late_ert <- ex |>
  filter(EXTRT == "IDURSULFASE") |>
  inner_join(select(base, USUBJID, TRTSDT, M12DT), by = "USUBJID") |>
  mutate(d = as.Date(EXSTDTC), dy = as.integer(d - TRTSDT) + 1L) |>
  filter(dy > ERT_DECISION_DY, d <= M12DT) |>
  distinct(USUBJID)

gag12 <- adlb |> filter(PARAMCD == "GAG", AVISIT == "Month 12") |> select(USUBJID, PCHG)

flags <- base |>
  left_join(gag12, by = "USUBJID") |>
  mutate(ERTFREE = TRT01P == "GX2210-cel" & !is.na(TRTSDT) & !is.na(M12DT) & !USUBJID %in% late_ert$USUBJID,
         GAGCRIT = !is.na(PCHG) & PCHG <= GAG_LIMIT_PCHG,
         RESP    = ERTFREE & GAGCRIT)

params <- tibble::tribble(
  ~PARAMCD,  ~PARAM,                                                        ~PARAMN,
  "ERTFREE", "ERT-free from day 98 to month 12",                             1,
  "GAGCRIT", "Urinary GAG at month 12 no more than 20% above baseline",      2,
  "RESP",    "Responder: ERT-free and uGAG criterion met at month 12",       3
)

adresp <- flags |>
  pivot_longer(c(ERTFREE, GAGCRIT, RESP), names_to = "PARAMCD", values_to = "met") |>
  left_join(params, by = "PARAMCD") |>
  mutate(AVALC = if_else(met, "Y", "N"), AVAL = as.numeric(met),
         ADT = M12DT, AVISIT = "Month 12", AVISITN = 360,
         ADY = as.integer(ADT - TRTSDT) + 1L,
         ANL01FL = "Y") |>
  select(STUDYID, USUBJID, TRT01P, TRT01PN, TRT01A, TRT01AN, STRAT1R, STRAT1RN,
         FASFL, SAFFL, PPROTFL, PARAMCD, PARAM, PARAMN, AVAL, AVALC, ADT, ADY, AVISIT, AVISITN, ANL01FL) |>
  arrange(USUBJID, PARAMN) |>
  group_by(USUBJID) |> mutate(ASEQ = row_number()) |> ungroup()
save_adam(adresp, "adresp")

# ---- ADCOMPOS ----
comp <- base |>
  left_join(ad6 |> filter(PARAMCD == "SIXMW106", AVISIT == "Month 12") |> select(USUBJID, W = CHG), by = "USUBJID") |>
  left_join(adre |> filter(PARAMCD == "FVCPP", AVISIT == "Month 12") |> select(USUBJID, F = CHG), by = "USUBJID")

pair <- function(i, j) {
  if (anyNA(c(comp$W[i], comp$W[j]))) return(0)
  dw <- comp$W[i] - comp$W[j]
  if (abs(dw) > WALK_MARGIN) return(sign(dw))
  if (anyNA(c(comp$F[i], comp$F[j]))) return(0)
  df <- comp$F[i] - comp$F[j]
  if (abs(df) > FVC_MARGIN) return(sign(df))
  0
}
n <- nrow(comp)
res <- outer(seq_len(n), seq_len(n), Vectorize(function(i, j) if (i == j) 0 else pair(i, j)))
comp <- comp |>
  mutate(WINS = rowSums(res == 1), LOSSES = rowSums(res == -1), TIES = (n - 1) - WINS - LOSSES,
         COMPSC = WINS - LOSSES,
         COMPRK = rank(-COMPSC, ties.method = "average"))

cparams <- tibble::tribble(
  ~PARAMCD,  ~PARAM,                                                  ~PARAMN,
  "CHG6MWT", "Change from baseline in 6MWT distance at month 12 (m)",   1,
  "CHGFVCPP","Change from baseline in FVC % predicted at month 12",     2,
  "WINS",    "Composite: number of pairwise wins",                       3,
  "LOSSES",  "Composite: number of pairwise losses",                     4,
  "TIES",    "Composite: number of pairwise ties",                       5,
  "COMPSC",  "Composite score (wins minus losses)",                      6,
  "COMPRK",  "Composite rank (1 = best)",                                7
)

adcompos <- comp |>
  rename(CHG6MWT = W, CHGFVCPP = F) |>
  mutate(across(c(WINS, LOSSES, TIES, COMPSC), as.numeric)) |>
  pivot_longer(c(CHG6MWT, CHGFVCPP, WINS, LOSSES, TIES, COMPSC, COMPRK), names_to = "PARAMCD", values_to = "AVAL") |>
  left_join(cparams, by = "PARAMCD") |>
  mutate(ADT = M12DT, AVISIT = "Month 12", AVISITN = 360, ANL01FL = "Y") |>
  select(STUDYID, USUBJID, TRT01P, TRT01PN, TRT01A, TRT01AN, STRAT1R, STRAT1RN,
         FASFL, SAFFL, PPROTFL, PARAMCD, PARAM, PARAMN, AVAL, ADT, AVISIT, AVISITN, ANL01FL) |>
  arrange(USUBJID, PARAMN) |>
  group_by(USUBJID) |> mutate(ASEQ = row_number()) |> ungroup()
save_adam(adcompos, "adcompos")
