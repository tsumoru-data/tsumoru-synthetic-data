# Code the released AE and MH verbatim terms with your own MedDRA licence.
#
# The public release has every MedDRA-derived variable empty (the MedDRA licence
# does not allow the terminology to be redistributed). If your organisation
# subscribes to MedDRA, this script fills them back in from your own copy of the
# MedDRA ASCII files and rebuilds the ADAE first-occurrence flags.
#
# Usage, from the package root:
#   Rscript tools/code_meddra.R <MedAscii folder> [release folder] [worksheet.csv]
#
#   <MedAscii folder>  folder holding llt.asc and mdhier.asc from your MedDRA release
#   [release folder]   default "release"
#   [worksheet.csv]    verbatim-to-LLT choices, columns DOMAIN, VERBATIM, LLT_NAME
#                      (or LLT_CODE). Written for you on the first run.
#
# How terms are coded:
#   1. a choice in the worksheet, if there is one;
#   2. otherwise an exact match of the verbatim term to a current LLT name,
#      ignoring case.
# Anything left is listed in coding_worksheet.csv for you to complete, and the
# script stops so no dataset is written half coded. Rerun with the worksheet.
#
# Output goes to <release folder>/coded/ (Dataset-JSON and CSV for AE, MH and
# ADAE). The released files are not changed. The script was written from the
# published MedDRA ASCII file layout (MSSO distribution file format document);
# check it against the release you use.

suppressPackageStartupMessages({ library(dplyr); library(jsonlite) })

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("Usage: Rscript tools/code_meddra.R <MedAscii folder> [release folder] [worksheet.csv]")
med_dir <- args[1]
rel     <- if (length(args) >= 2) args[2] else "release"
ws_file <- if (length(args) >= 3) args[3] else NA_character_

# ---- MedDRA ASCII files: "$"-delimited, no header, trailing "$" -------------
read_asc <- function(file, cols) {
  path <- file.path(med_dir, file)
  if (!file.exists(path)) stop("Not found: ", path)
  x <- readr::read_delim(path, delim = "$", col_names = FALSE, col_types = readr::cols(.default = "c"),
                         quote = "", trim_ws = FALSE, progress = FALSE)
  x <- x[seq_along(cols)]
  names(x) <- cols
  x
}
llt <- read_asc("llt.asc", c("llt_code", "llt_name", "pt_code", "llt_whoart_code", "llt_harts_code",
                             "llt_costart_sym", "llt_icd9_code", "llt_icd9cm_code", "llt_icd10_code",
                             "llt_currency", "llt_jart_code")) |>
  filter(llt_currency == "Y") |>
  select(llt_code, llt_name, pt_code)
hier <- read_asc("mdhier.asc", c("pt_code", "hlt_code", "hlgt_code", "soc_code", "pt_name", "hlt_name",
                                 "hlgt_name", "soc_name", "soc_abbrev", "null_field", "pt_soc_code",
                                 "primary_soc_fg")) |>
  filter(primary_soc_fg == "Y") |>
  select(pt_code, pt_name, hlt_code, hlt_name, hlgt_code, hlgt_name, soc_code, soc_name)
dict <- inner_join(llt, hier, by = "pt_code")
message("MedDRA: ", nrow(dict), " current LLTs with a primary SOC path")

# ---- Released datasets (Dataset-JSON) ----------------------------------------
json_path <- function(lvl, name) file.path(rel, lvl, "json", paste0(name, ".json"))
read_dsj <- function(path) {
  d <- fromJSON(path, simplifyVector = FALSE)
  cols <- vapply(d$columns, `[[`, "", "name")
  df <- as_tibble(setNames(lapply(seq_along(cols), function(i)
    vapply(d$rows, function(r) if (is.null(r[[i]])) NA_character_ else as.character(r[[i]]), "")), cols))
  list(meta = d, df = df)
}
write_dsj <- function(x, df, path) {
  d <- x$meta
  for (i in seq_along(d$columns)) {
    v <- d$columns[[i]]$name
    if (d$columns[[i]]$dataType == "string") d$columns[[i]]$length <- max(1L, suppressWarnings(max(nchar(df[[v]]), na.rm = TRUE)))
  }
  types <- vapply(d$columns, `[[`, "", "dataType")
  d$rows <- lapply(seq_len(nrow(df)), function(j) lapply(seq_along(types), function(i) {
    val <- df[[i]][j]
    if (is.na(val)) NULL else if (types[i] %in% c("integer")) as.integer(val)
    else if (types[i] %in% c("double", "float", "decimal")) as.numeric(val) else val
  }))
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  writeLines(toJSON(d, auto_unbox = TRUE, null = "null", na = "null", digits = NA), path, useBytes = TRUE)
  csv <- sub("\\.json$", ".csv", sub("/json/", "/csv/", path))
  dir.create(dirname(csv), recursive = TRUE, showWarnings = FALSE)
  readr::write_csv(df, csv, na = "")
}

ae <- read_dsj(json_path("sdtm", "ae"))
mh <- read_dsj(json_path("sdtm", "mh"))
adae <- if (file.exists(json_path("adam", "adae"))) read_dsj(json_path("adam", "adae")) else NULL

# ---- Choose an LLT for each verbatim term ------------------------------------
terms <- bind_rows(tibble(DOMAIN = "AE", VERBATIM = ae$df$AETERM),
                   tibble(DOMAIN = "MH", VERBATIM = mh$df$MHTERM)) |>
  filter(!is.na(VERBATIM)) |> distinct()

ws <- if (!is.na(ws_file) && file.exists(ws_file))
  readr::read_csv(ws_file, show_col_types = FALSE, col_types = readr::cols(.default = "c")) else
  tibble(DOMAIN = character(), VERBATIM = character(), LLT_NAME = character(), LLT_CODE = character())
for (v in c("LLT_NAME", "LLT_CODE")) if (!v %in% names(ws)) ws[[v]] <- NA_character_
ws <- filter(ws, !is.na(LLT_NAME) | !is.na(LLT_CODE))

by_code <- ws |> filter(!is.na(LLT_CODE)) |> select(DOMAIN, VERBATIM, llt_code = LLT_CODE)
by_name <- ws |> filter(is.na(LLT_CODE)) |> mutate(key = toupper(LLT_NAME)) |>
  inner_join(dict |> mutate(key = toupper(llt_name)) |> select(key, llt_code), by = "key") |>
  select(DOMAIN, VERBATIM, llt_code)
auto <- terms |> mutate(key = toupper(VERBATIM)) |>
  inner_join(dict |> mutate(key = toupper(llt_name)) |> select(key, llt_code) |> distinct(key, .keep_all = TRUE), by = "key") |>
  select(DOMAIN, VERBATIM, llt_code)

chosen <- bind_rows(by_code, by_name, auto) |> distinct(DOMAIN, VERBATIM, .keep_all = TRUE) |>
  inner_join(dict, by = "llt_code")
todo <- anti_join(terms, chosen, by = c("DOMAIN", "VERBATIM"))

if (nrow(todo) > 0) {
  out <- bind_rows(ws |> select(DOMAIN, VERBATIM, LLT_NAME, LLT_CODE),
                   todo |> mutate(LLT_NAME = NA_character_, LLT_CODE = NA_character_)) |>
    arrange(DOMAIN, VERBATIM)
  readr::write_csv(out, "coding_worksheet.csv", na = "")
  stop(nrow(todo), " verbatim terms have no LLT yet. Fill LLT_NAME or LLT_CODE in ",
       "coding_worksheet.csv and rerun with it as the third argument.", call. = FALSE)
}
message("Coded ", nrow(chosen), " verbatim terms (", nrow(auto), " by exact LLT match)")

# ---- Fill the SDTM hierarchy -------------------------------------------------
fill <- function(df, prefix, term_var, domain) {
  m <- chosen |> filter(DOMAIN == domain) |> select(-DOMAIN)
  df <- left_join(df, m, by = setNames("VERBATIM", term_var))
  set <- c(LLT = "llt_name", LLTCD = "llt_code", DECOD = "pt_name", PTCD = "pt_code",
           HLT = "hlt_name", HLTCD = "hlt_code", HLGT = "hlgt_name", HLGTCD = "hlgt_code",
           BODSYS = "soc_name", BDSYCD = "soc_code", SOC = "soc_name", SOCCD = "soc_code")
  for (k in names(set)) { v <- paste0(prefix, k); if (v %in% names(df)) df[[v]] <- df[[set[[k]]]] }
  select(df, -any_of(names(dict)))
}
ae$df <- fill(ae$df, "AE", "AETERM", "AE")
mh$df <- fill(mh$df, "MH", "MHTERM", "MH")
write_dsj(ae, ae$df, file.path(rel, "coded", "sdtm", "json", "ae.json"))
write_dsj(mh, mh$df, file.path(rel, "coded", "sdtm", "json", "mh.json"))

# ---- ADAE: copy the coding from AE, rebuild the SOC and PT first-occurrence flags
if (!is.null(adae)) {
  codes <- ae$df |> select(USUBJID, AESEQ, any_of(c("AEDECOD", "AEBODSYS", "AESOC", "AELLT")))
  df <- adae$df |> select(-any_of(c("AEDECOD", "AEBODSYS", "AESOC", "AELLT"))) |>
    mutate(.row = row_number()) |>
    left_join(codes, by = c("USUBJID", "AESEQ"))
  first_flag <- function(df, by) {
    te <- df |> filter(TRTEMFL %in% "Y") |> arrange(ASTDT, as.integer(AESEQ)) |>
      group_by(across(all_of(by))) |> slice(1) |> ungroup() |> pull(.row)
    if_else(df$.row %in% te, "Y", NA_character_)
  }
  df$AOCCSFL <- first_flag(df, c("USUBJID", "AEBODSYS"))
  df$AOCCPFL <- first_flag(df, c("USUBJID", "AEBODSYS", "AEDECOD"))
  df <- df |> arrange(.row) |> select(all_of(names(adae$df)))
  write_dsj(adae, df, file.path(rel, "coded", "adam", "json", "adae.json"))
}
message("Coded AE, MH and ADAE written to ", file.path(rel, "coded"), "/. Record your MedDRA version in define.xml.")
