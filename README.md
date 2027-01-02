# tsumoru-synthetic-data

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24777497.svg)](https://doi.org/10.5281/zenodo.24777497)

Two complete, fictional clinical studies in CDISC format, with linked synthetic
real-world data. Built as an alternative to the CDISC pilot study for demos,
proofs of concept, teaching and tool testing.

Everything here is invented. No real patients, products, sponsors or results.

## What is in it

| | STRULE-Glioma01 | SHAUN-H |
|---|---|---|
| Area | Oncology: recurrent glioblastoma, antibody-drug conjugate vs lomustine | Rare disease: Hunter syndrome (MPS II), gene-edited cell therapy vs enzyme replacement |
| Phase and size | Phase 3, 425 patients | Phase 1/2, 36 children |
| SDTM (SDTMIG 3.4) | 27 datasets | 31 datasets |
| ADaM (ADaMIG 1.3) | ADSL, ADTTE, ADRS, ADAE, ADEX, ADLB, ADPC, ADPP | ADSL, ADAE, ADEX, ADLB, ADQS, ADRE, ADRESP, ADXO, AD6MWT, ADCOMPOS |
| Documents | Protocol synopsis, SAP, define.xml (SDTM and ADaM), cSDRG, ADRG, ADaM specs, USDM | Same |

Real-world data (OMOP CDM 5.4), linked to the studies:

- `nord_rw`: glioblastoma registry cohort, used as an external control arm
- `linked_hes`: linked hospital records with small-cell suppression examples
- `mps_track`: MPS II natural history registry

Formats: SAS transport (XPT v5), Dataset-JSON v1.1, CSV, Parquet and RDS, so
the data open directly in SAS, R and Python. Parquet and RDS are made from the
XPT files and hold the same values, with variable and dataset labels kept
(see `tools/convert_parquet.py` and `tools/convert_rds.R`). To make SAS
datasets (.sas7bdat), run `tools/xpt_to_sas7bdat.sas` on an `xpt/` folder.
An R data package (`tsumorudata`) with every dataset as a ready-made object is
planned.

Layout: `strule/` and `shaun/` each hold `sdtm/`, `adam/` (with `xpt/`, `json/`,
`csv/`, `parquet/`, `rds/` and `define.xml`), `usdm/` (the protocol design as
CDISC USDM 4.0 JSON), `submission/` (eCTD-style package with the documents) and `docs/`. `rwd/` holds
the OMOP databases as CSV.

## Why use it instead of the CDISC pilot

- Current standards: SDTMIG 3.4, ADaMIG 1.3, Define-XML 2.1, Dataset-JSON.
- Two therapeutic areas, including time-to-event oncology endpoints and a small
  rare disease study.
- A full study, not just datasets: protocol, SAP, define, reviewer's guides
  and specs that agree with each other.
- Trial data and real-world data that link.
- Quality is documented: CDISC CORE results and the fidelity fixes are in each
  study's `docs/` folder.
- Checked against each new CORE release: a monthly GitHub Action
  (`.github/workflows/core-check.yml`) runs the latest CORE on both studies and
  opens an issue if any rule's results change. The current counts are in
  `docs/core_baseline.json`.

## Things you can do with it

- Double programming demos in R and SAS on the same ADaM
- Table, listing and figure generation
- Testing CORE rules and define.xml tools
- AI agent and assistant proofs of concept, without touching real study data
- External control arm and registry analyses on OMOP data

## Scenarios

`scenarios/` holds variants of the data built for a specific purpose, kept
separate from the clean reference packages. The first is
[`scenarios/double-programming/`](scenarios/double-programming/): SDTM with
partial dates, retests, repeat readings, unscheduled visits and similar
patterns, plus an answer key of every change. See
[`scenarios/README.md`](scenarios/README.md).

## Viewing the data

The Dataset-JSON files are version 1.1, one dataset per file.

| Tool | Format | How |
|---|---|---|
| R, `haven` | XPT | `haven::read_xpt("strule/sdtm/xpt/dm.xpt")` |
| R | RDS | `readRDS("strule/sdtm/rds/dm.rds")` (a tibble with labels) |
| R, `arrow` | Parquet | `arrow::read_parquet("strule/sdtm/parquet/dm.parquet")` |
| R, `datasetjson` | Dataset-JSON | `datasetjson::read_dataset_json("strule/sdtm/json/dm.json")` |
| R, `dataviewR` | any data frame | `dataviewR::dataviewer(dm)` opens an interactive viewer with filters |
| Python, `pandas` | CSV | `pandas.read_csv("strule/sdtm/csv/dm.csv")` |
| Python, `pyreadstat` | XPT | `pyreadstat.read_xport("strule/sdtm/xpt/dm.xpt")` |
| Python, `pandas` or `polars` | Parquet | `pandas.read_parquet("strule/sdtm/parquet/dm.parquet")` |
| DuckDB | Parquet | `SELECT * FROM 'strule/sdtm/parquet/dm.parquet'` |
| [Cliniva Dataset Viewer](https://cdv.cliniva.ie/) | Dataset-JSON | open a folder of Dataset-JSON files |
| SAS | XPT | `libname x xport "dm.xpt";`, or `tools/xpt_to_sas7bdat.sas` for a whole folder |

In a folder-based viewer, open one domain folder at a time (for example
`strule/sdtm/json`), not the top of the repository. Each study has its own
SDTM and ADaM folders, and dataset names such as `dm` and `ae` repeat across
them.

## MedDRA

MedDRA terminology cannot be redistributed, so every MedDRA-derived variable
(`--DECOD`, `--LLT`, `--HLT`, `--HLGT`, `--BODSYS`, `--SOC` and their codes) is
empty in AE, MH and ADAE. Verbatim terms, grades, seriousness and dates are all
there. The SOC and PT first-occurrence flags in ADAE are empty too, as they
depend on the coding.

If your organisation has a MedDRA subscription, code the terms yourself:

```
Rscript tools/code_meddra.R <your MedAscii folder> strule
Rscript tools/code_meddra.R <your MedAscii folder> shaun
```

The first run writes `coding_worksheet.csv` listing verbatim terms that do not
match a lowest-level term exactly. Fill in your choice and rerun. Coded AE, MH
and ADAE are written to `strule/coded/` and `shaun/coded/` as Dataset-JSON and CSV.

The reviewer's guides and SAP were written for the coded data, so where they say
AE variables hold MedDRA terms, `MEDDRA_NOTE.txt` in each study folder applies
instead.

CORE reports empty `--DECOD` and related variables as issues. That is expected.

## Checking the data

`tools/qc_adam.R` checks the ADaM datasets of both studies:

```
install.packages(c("haven", "jsonlite", "arrow"))
Rscript tools/qc_adam.R                # both studies
Rscript tools/qc_adam.R strule         # one study
Rscript tools/qc_adam.R --data-only    # skip the format comparison
```

It first compares every dataset across the five formats, value by value,
against the RDS copy. It then runs cross-dataset checks: every subject is in
ADSL with the same treatment, dates are in order and before the data cutoff,
derived values add up (AVAL, CHG, PCHG, BASE, study days), and flags agree with
the values they describe. It also checks things specific to each study, such as
OS against ADSL deaths in STRULE and conditioning dates in SHAUN-H. It prints a
table of checks and exits with status 1 if any check has a finding.

When you read the CSV files, read columns as text if you need codes exactly as
stored: R's `read.csv` turns a `SITEID` of `001` into the number `1`.

## Limits

- Internally consistent and CORE-checked, but not validated against real trial
  distributions. Do not use it to draw clinical conclusions.
- Values come from simple statistical models. Relationships between domains
  exist only where they were built in.
- Fidelity fixes and what is left are in each study's
  `docs/changes_2026-11-04_fidelity.md`.
- The fidelity scorer used is a draft vendor method, not a validated standard.

## The name and the icon

<img src="docs/assets/tsumoru-icon.png" alt="The tsumoru icon: the kanji for piling up above stone steps rising to a mountain temple" width="140" align="right">

*Tsumoru* (積もる) is Japanese for "to pile up". It comes from the proverb
塵も積もれば山となる, *chiri mo tsumoreba yama to naru*: even dust, piled up,
becomes a mountain. Small things that mean little alone add up to something
large.

The icon shows the kanji 積 above the stone steps of Yamadera, a mountain
temple in northern Japan reached by about a thousand steps. Each step is
small. Together they reach the top.

## Versions, citing and licence

- Version: 1.2.0 (adds Parquet and RDS copies of every XPT dataset and a
  SAS program to make .sas7bdat files; no changes to the data). 1.1.0 added
  `scenarios/double-programming/`, an altered copy of the data for
  practising double programming, with an answer key. 1.0.2 added a monthly
  CDISC CORE check and Zenodo metadata. 1.0.1 added the USDM 4.0 protocol files in
  `strule/usdm/` and `shaun/usdm/`.
- Repository: https://github.com/tsumoru-data/tsumoru-synthetic-data
- Cite as: Mc Cawille, S. (2026). tsumoru-synthetic-data, version 1.2.0.
  Zenodo. https://doi.org/10.5281/zenodo.24777497. See `CITATION.cff`.
- Licence: code is under Apache 2.0 (`LICENSE`). Data, documents and images
  are under CC BY 4.0 (`LICENSE-DATA`). See `NOTICE`.
- Planned: an SDTMIG 4.0 version of both studies, with the same patients, after
  CDISC publishes SDTMIG 4.0

Built as part of an MSc dissertation at the University of Bath.
