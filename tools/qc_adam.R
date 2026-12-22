# Quality checks for the ADaM datasets of both studies.
#
# Part 1, formats: reads every ADaM dataset in each format (RDS, XPT,
# Parquet, CSV, Dataset-JSON) and compares every value with the RDS copy.
# CSV and JSON hold dates as ISO 8601 text; these are parsed before comparing.
#
# Part 2, data: cross-dataset consistency checks on the RDS copies, such as
# subjects missing from ADSL, dates in the wrong order, derived values that
# do not add up (AVAL, CHG, PCHG, BASE, study days), flags that disagree with
# the values they describe, and records after the data cutoff. Checks that
# need a variable a dataset does not have are skipped for that dataset.
#
# Prints a table per study and exits with status 1 if any check has a finding.
#
# Usage (from the repository root):
#   install.packages(c("haven", "jsonlite", "arrow"))   # or duckdb instead of arrow
#   Rscript tools/qc_adam.R                # both studies
#   Rscript tools/qc_adam.R strule         # one study
#   Rscript tools/qc_adam.R --data-only    # skip the format comparison

args    <- commandArgs(trailingOnly = TRUE)
studies <- setdiff(args, "--data-only")
if (!length(studies)) studies <- c("strule", "shaun")
check_formats <- !"--data-only" %in% args

`%||%` <- function(x, y) if (is.null(x)) y else x

# ---------------------------------------------------------------------------
# Readers
# ---------------------------------------------------------------------------

read_djson <- function(f) {
  j <- jsonlite::fromJSON(f, simplifyVector = FALSE)
  cols <- vapply(j$columns, `[[`, "", "name")
  out <- lapply(seq_along(cols), function(k)
    sapply(j$rows, function(r) { v <- r[[k]]; if (is.null(v)) NA else v }))
  names(out) <- cols
  as.data.frame(out, stringsAsFactors = FALSE)
}

read_pq <- local({
  con <- NULL
  function(f) {
    if (requireNamespace("arrow", quietly = TRUE))
      return(as.data.frame(arrow::read_parquet(f)))
    if (requireNamespace("duckdb", quietly = TRUE)) {
      if (is.null(con)) con <<- DBI::dbConnect(duckdb::duckdb())
      return(DBI::dbGetQuery(con, sprintf("SELECT * FROM read_parquet('%s')", gsub("'", "''", f))))
    }
    NULL
  }
})

readers <- list(
  xpt     = function(f) haven::read_xpt(f),
  parquet = read_pq,
  csv     = function(f) read.csv(f, stringsAsFactors = FALSE, na.strings = "",
                                 colClasses = "character"),
  json    = read_djson)

# ---------------------------------------------------------------------------
# Part 1: formats
# ---------------------------------------------------------------------------

norm <- function(x) {
  if (inherits(x, c("Date", "POSIXt"))) x <- as.numeric(x)
  x <- unclass(x); attributes(x) <- NULL
  if (is.character(x)) { x <- trimws(x); x[x == ""] <- NA }
  x
}

# Bring a value read from another format to the class of the RDS column.
as_ref <- function(ref, b) {
  if (inherits(ref, "Date") && !inherits(b, "Date")) {
    b <- as.Date(substr(as.character(b), 1, 10))
  } else if (inherits(ref, "POSIXct") && !inherits(b, "POSIXct")) {
    b <- as.POSIXct(sub("Z$", "", as.character(b)), tz = attr(ref, "tzone") %||% "UTC",
                    tryFormats = c("%Y-%m-%dT%H:%M:%OS", "%Y-%m-%d %H:%M:%OS",
                                   "%Y-%m-%dT%H:%M", "%Y-%m-%d %H:%M"), optional = TRUE)
  } else if (is.numeric(ref) && !is.numeric(b)) {
    b <- suppressWarnings(as.numeric(b))
  } else if (is.character(ref) && !is.character(b)) {
    b <- as.character(b)
  }
  b
}

compare_formats <- function(study, ds) {
  rows <- list()
  add <- function(...) rows[[length(rows) + 1]] <<- data.frame(..., stringsAsFactors = FALSE)
  for (d in ds) {
    ref <- readRDS(file.path(study, "adam/rds", paste0(d, ".rds")))
    for (fmt in names(readers)) {
      f <- file.path(study, "adam", fmt, paste0(d, ".", fmt))
      if (!file.exists(f)) { add(dataset = d, format = fmt, column = "<file missing>", differences = NA); next }
      x <- readers[[fmt]](f)
      if (is.null(x)) { add(dataset = d, format = fmt, column = "<skipped: no arrow or duckdb>", differences = NA); next }
      if (nrow(x) != nrow(ref)) add(dataset = d, format = fmt, column = "<rows>", differences = abs(nrow(x) - nrow(ref)))
      if (!identical(names(x), names(ref))) add(dataset = d, format = fmt, column = "<column names>", differences = NA)
      if (nrow(x) != nrow(ref)) next
      for (v in intersect(names(ref), names(x))) {
        a <- norm(ref[[v]]); b <- norm(as_ref(ref[[v]], x[[v]]))
        both <- !is.na(a) & !is.na(b)
        n <- sum(is.na(a) != is.na(b)) +
          if (is.numeric(a)) sum(abs(a[both] - b[both]) > 1e-9 * pmax(1, abs(a[both]))) else sum(a[both] != b[both])
        if (n > 0) add(dataset = d, format = fmt, column = v, differences = n)
      }
    }
  }
  do.call(rbind, rows)
}

# ---------------------------------------------------------------------------
# Part 2: data checks
# ---------------------------------------------------------------------------

has <- function(x, ...) all(c(...) %in% names(x))
study_day <- function(dt, ref) as.numeric(dt - ref) + (dt >= ref)

run_checks <- function(study, A) {
  res <- list()
  chk <- function(id, desc, bad) {
    res[[length(res) + 1]] <<- data.frame(check = id, description = desc,
      evaluated = sum(!is.na(bad)), findings = sum(bad, na.rm = TRUE), stringsAsFactors = FALSE)
    invisible(which(bad %in% TRUE))
  }
  sl <- A$adsl
  dc <- unique(sl$DCUTDT)

  # ADSL
  chk("SL-DUP", "ADSL: duplicate USUBJID", duplicated(sl$USUBJID))
  if (has(sl, "RFICDT", "RANDDT")) chk("SL-RAND", "ADSL: RANDDT before RFICDT", sl$RANDDT < sl$RFICDT)
  if (has(sl, "RANDDT", "TRTSDT")) chk("SL-TRTS", "ADSL: TRTSDT before RANDDT", sl$TRTSDT < sl$RANDDT)
  if (has(sl, "TRTSDT", "TRTEDT", "TRTDURD"))
    chk("SL-DUR", "ADSL: TRTDURD != TRTEDT - TRTSDT + 1", sl$TRTDURD != as.numeric(sl$TRTEDT - sl$TRTSDT) + 1)
  if (has(sl, "SAFFL", "TRTSDT")) chk("SL-SAF", "ADSL: SAFFL = 'Y' but no TRTSDT, or the reverse", (sl$SAFFL == "Y") != !is.na(sl$TRTSDT))
  chk("SL-ARM", "ADSL: ARM != TRT01P", sl$ARM != sl$TRT01P)
  if (has(sl, "DTHFL", "DTHDT")) chk("SL-DTH", "ADSL: DTHFL = 'Y' but no DTHDT, or the reverse", (sl$DTHFL %in% "Y") != !is.na(sl$DTHDT))
  if (has(sl, "LSTALVDT"))
    chk("SL-LSTALV", "ADSL: LSTALVDT before last treatment or death date",
        sl$LSTALVDT < pmax(sl$TRTEDT, sl$DTHDT %||% sl$TRTEDT, na.rm = TRUE))
  dates <- names(sl)[vapply(sl, inherits, TRUE, "Date") & names(sl) != "DCUTDT"]
  chk("SL-CUT", "ADSL: a date after DCUTDT", apply(sapply(sl[dates], function(x) x > sl$DCUTDT), 1, any, na.rm = TRUE))

  # Every dataset: subjects, treatment, cutoff
  for (d in setdiff(names(A), "adsl")) {
    x <- A[[d]]; D <- toupper(d)
    chk(paste0(D, "-SUBJ"), sprintf("%s: USUBJID not in ADSL", D), !x$USUBJID %in% sl$USUBJID)
    for (v in intersect(c("TRT01P", "TRT01A"), names(x))) {
      m <- merge(x[, c("USUBJID", v)], sl[, c("USUBJID", v)], by = "USUBJID")
      chk(paste0(D, "-", v), sprintf("%s: %s differs from ADSL", D, v), m[[2]] != m[[3]])
    }
    if (has(x, "ADT")) chk(paste0(D, "-CUT"), sprintf("%s: ADT after DCUTDT", D), x$ADT > dc)
  }

  # BDS datasets with baseline and change from baseline
  for (d in names(A)) {
    x <- A[[d]]; D <- toupper(d)
    if (!has(x, "AVAL", "BASE", "CHG", "ABLFL", "PARAMCD")) next
    chk(paste0(D, "-CHG"), sprintf("%s: CHG != AVAL - BASE", D), abs(x$CHG - (x$AVAL - x$BASE)) > 1e-6)
    if (has(x, "PCHG"))
      chk(paste0(D, "-PCHG"), sprintf("%s: PCHG != 100 * CHG / BASE", D), x$BASE != 0 & abs(x$PCHG - 100 * x$CHG / x$BASE) > 0.1)
    bl <- x[x$ABLFL %in% "Y", ]
    chk(paste0(D, "-BL1"), sprintf("%s: more than one baseline per USUBJID x PARAMCD", D), duplicated(bl[, c("USUBJID", "PARAMCD")]))
    mb <- merge(x[, c("USUBJID", "PARAMCD", "BASE")], bl[, c("USUBJID", "PARAMCD", "AVAL")], by = c("USUBJID", "PARAMCD"))
    chk(paste0(D, "-BL2"), sprintf("%s: BASE != AVAL of the baseline record", D), abs(mb$BASE - mb$AVAL) > 1e-6)
    if (has(bl, "ADT", "TRTSDT")) chk(paste0(D, "-BL3"), sprintf("%s: baseline record after TRTSDT", D), bl$ADT > bl$TRTSDT)
  }

  # Study days and duplicate analysis records
  for (d in names(A)) {
    x <- A[[d]]; D <- toupper(d)
    if (has(x, "ADT", "TRTSDT", "ADY"))
      chk(paste0(D, "-ADY"), sprintf("%s: ADY != study day of ADT", D), !is.na(x$ADY) & x$ADY != study_day(x$ADT, x$TRTSDT))
    if (has(x, "ANL01FL", "PARAMCD", "AVISITN")) {
      # Unscheduled visits can repeat; timepoints (ATPTN) split a visit.
      key <- intersect(c("USUBJID", "PARAMCD", "AVISITN", "ATPTN"), names(x))
      anl <- x[x$ANL01FL %in% "Y" & !grepl("unscheduled", x$AVISIT %||% "", ignore.case = TRUE), key]
      chk(paste0(D, "-ANL"), sprintf("%s: duplicate %s with ANL01FL = 'Y' (scheduled visits)", D, paste(key, collapse = " x ")),
          duplicated(anl))
    }
  }

  # ADLB
  if (!is.null(lb <- A$adlb)) {
    chk("ADLB-RANGE", "ADLB: ANRLO > ANRHI", lb$ANRLO > lb$ANRHI)
    ind <- with(lb, ifelse(AVAL < ANRLO, "LOW", ifelse(AVAL > ANRHI, "HIGH", "NORMAL")))
    chk("ADLB-ANRIND", "ADLB: ANRIND disagrees with AVAL and the normal range",
        !is.na(ind) & !lb$ANRIND %in% c("", NA) & ind != lb$ANRIND)
    if (has(lb, "BLQFL", "LLOQ")) chk("ADLB-BLQ", "ADLB: BLQFL = 'Y' but AVAL >= LLOQ", lb$BLQFL %in% "Y" & lb$AVAL >= lb$LLOQ)
  }

  # ADAE
  if (!is.null(ae <- A$adae)) {
    chk("ADAE-DUP", "ADAE: duplicate USUBJID x AESEQ", duplicated(ae[, c("USUBJID", "AESEQ")]))
    chk("ADAE-END", "ADAE: AENDT before ASTDT", ae$AENDT < ae$ASTDT)
    chk("ADAE-CUT", "ADAE: ASTDT after DCUTDT", ae$ASTDT > dc)
    chk("ADAE-TRTEM", "ADAE: TRTEMFL = 'Y' but ASTDT before TRTSDT", ae$TRTEMFL %in% "Y" & ae$ASTDT < ae$TRTSDT)
    chk("ADAE-ASTDY", "ADAE: ASTDY != study day of ASTDT", !is.na(ae$ASTDY) & ae$ASTDY != study_day(ae$ASTDT, ae$TRTSDT))
    chk("ADAE-GRADE", "ADAE: ATOXGR and ATOXGRN disagree", suppressWarnings(as.numeric(ae$ATOXGR)) != ae$ATOXGRN)
  }

  # ADEX
  if (!is.null(ex <- A$adex) && has(ex, "ADT", "TRTSDT", "TRTEDT"))
    chk("ADEX-DATE", "ADEX: ADT outside TRTSDT to TRTEDT", ex$ADT < ex$TRTSDT | ex$ADT > ex$TRTEDT)

  # ADTTE (STRULE)
  if (!is.null(tte <- A$adtte)) {
    chk("ADTTE-DUP", "ADTTE: duplicate USUBJID x PARAMCD", duplicated(tte[, c("USUBJID", "PARAMCD")]))
    chk("ADTTE-AVAL", "ADTTE: AVAL != ADT - STARTDT + 1", tte$AVAL != as.numeric(tte$ADT - tte$STARTDT) + 1)
    chk("ADTTE-CNSR", "ADTTE: AVAL <= 0 or CNSR not 0/1", tte$AVAL <= 0 | !tte$CNSR %in% 0:1)
    chk("ADTTE-DESC", "ADTTE: event without EVNTDESC, or censoring without CNSDTDSC",
        (tte$CNSR == 0 & tte$EVNTDESC %in% c("", NA)) | (tte$CNSR == 1 & tte$CNSDTDSC %in% c("", NA)))
    os <- merge(tte[tte$PARAMCD == "OS", ], sl[, c("USUBJID", "DTHFL", "DTHDT", "LSTALVDT")], by = "USUBJID")
    chk("OS-DTHFL", "OS: event status disagrees with ADSL DTHFL", (os$CNSR == 0) != (os$DTHFL %in% "Y"))
    chk("OS-DTHDT", "OS: event date != ADSL DTHDT", os$CNSR == 0 & os$ADT != os$DTHDT)
    chk("OS-CNSR", "OS: censoring date != ADSL LSTALVDT", os$CNSR == 1 & os$ADT != os$LSTALVDT)
    w <- reshape(tte[tte$PARAMCD %in% c("OS", "PFS"), c("USUBJID", "PARAMCD", "ADT", "CNSR")],
                 idvar = "USUBJID", timevar = "PARAMCD", direction = "wide")
    chk("PFS-OS", "PFS: ADT after OS ADT", w$ADT.PFS > w$ADT.OS)
    chk("PFS-DTH", "PFS: censored on or after the date of death",
        w$CNSR.PFS == 1 & w$CNSR.OS == 0 & w$ADT.OS <= w$ADT.PFS)
  }

  # SHAUN-H: paediatric, X-linked disease, conditioning before cell therapy
  if (study == "shaun") {
    chk("SL-AGE", "ADSL: AGE outside 0 to 17 (paediatric study)", sl$AGE < 0 | sl$AGE > 17)
    chk("SL-SEX", "ADSL: SEX not 'M' (MPS II is X-linked)", sl$SEX != "M")
    chk("SL-COND", "ADSL: CONDSDT before RANDDT or after TRTSDT", sl$CONDSDT < sl$RANDDT | sl$CONDSDT > sl$TRTSDT)
    chk("SL-BMI", "ADSL: BMIBL != WEIGHTBL / (HEIGHTBL / 100)^2", abs(sl$BMIBL - sl$WEIGHTBL / (sl$HEIGHTBL / 100)^2) > 0.15)
    chk("SL-ERT", "ADSL: ERTHSDT after RANDDT, or ERTLDT before ERTHSDT", sl$ERTHSDT > sl$RANDDT | sl$ERTLDT < sl$ERTHSDT)
  } else {
    chk("SL-AGE", "ADSL: AGE outside 18 to 90", sl$AGE < 18 | sl$AGE > 90)
  }

  do.call(rbind, res)
}

# ---------------------------------------------------------------------------
# Run
# ---------------------------------------------------------------------------

total <- 0
for (study in studies) {
  ds <- sub("\\.rds$", "", list.files(file.path(study, "adam/rds"), pattern = "\\.rds$"))
  if (!length(ds)) stop("no RDS files in ", file.path(study, "adam/rds"), "; run from the repository root")
  A <- lapply(setNames(ds, ds), function(d) as.data.frame(readRDS(file.path(study, "adam/rds", paste0(d, ".rds")))))
  cat(sprintf("\n=== %s: %d ADaM datasets\n", toupper(study), length(ds)))

  if (check_formats) {
    fd <- compare_formats(study, ds)
    if (is.null(fd)) {
      cat(sprintf("Formats: all values in %s match the RDS copies.\n", paste(names(readers), collapse = ", ")))
    } else {
      cat("Formats: differences from the RDS copies\n")
      print(fd, row.names = FALSE, right = FALSE)
      total <- total + sum(!grepl("^<skipped", fd$column))
    }
  }

  r <- run_checks(study, A)
  r <- r[order(-r$findings, r$check), ]
  cat(sprintf("Data: %d checks, %d with findings\n\n", nrow(r), sum(r$findings > 0)))
  cat(sprintf("  %-15s %8s %9s  %s\n", "check", "findings", "evaluated", "description"))
  cat(sprintf("  %-15s %8d %9d  %s\n", r$check, r$findings, r$evaluated, r$description), sep = "")
  total <- total + sum(r$findings > 0)
}

cat(if (total) sprintf("\n%d problem(s) found.\n", total) else "\nNo problems found.\n")
quit(status = as.integer(total > 0))
