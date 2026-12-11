# Double programming scenario

SDTM for STRULE-Glioma01 and SHAUN-H with patterns that two programmers often
handle differently when deriving ADaM. Use it for double programming practice,
training, or testing derivation code against messier data than the reference
packages.

Built from the reference SDTM by `build.py` (fixed seed). The reference data in
`strule/` and `shaun/` is not changed.

## What is here

| Folder | Domains |
|---|---|
| `strule/sdtm/csv`, `xpt`, `parquet`, `rds` | AE, CM, LB, VS, SV |
| `shaun/sdtm/csv`, `xpt`, `parquet`, `rds` | AE, CM, LB, VS, SV |
| `answer_key.csv` | Every change made |

Only these five domains are changed. Take every other domain (DM, EX, DS and
so on) from the reference package. Variable names, order and labels match the
reference.

## Patterns

| Pattern | What was done | Typical question it raises | STRULE | SHAUN-H |
|---|---|---|---|---|
| Partial AE start date | Day, or day and month, removed from `AESTDTC`; `AESTDY` set to missing | How to impute, and is the AE treatment emergent? | 70 | 8 |
| Partial AE end date | Day removed from `AEENDTC`; `AEENDY` set to missing | Duration, and was it ongoing at a given date? | 65 | 8 |
| Partial CM start date | Day, or day and month, removed from `CMSTDTC`; `CMSTDY` set to missing | Prior or concomitant? | 120 | 9 |
| Retest at scheduled visit | Extra lab record 1 to 3 days after a scheduled post-baseline result, same `VISIT`, different value | Which value counts for that visit: first, last, worst or mean? | 291 | 21 |
| Repeat on baseline date | Extra lab record on the same date as the baseline record, no time, different value; `LBLOBXFL` left on the original | Which value is baseline? | 21 | 1 |
| Repeat reading at same visit | Second systolic and diastolic blood pressure reading on the same date, with no `VSREPNUM` or `VSTPT` | First reading or mean? | 140 | 8 |
| Lab date outside visit window | All lab results for one scheduled visit moved 8 to 15 days later; `VISIT` unchanged | Nominal visit or analysis window? | 49 | 5 |
| Decimal unscheduled visit number | Unscheduled visits renumbered from 9999 to the previous scheduled visit plus .01, .02; SV records added for the 5 unscheduled lab dates that had none | How are unscheduled visits ordered and windowed? | 109 | |
| New unscheduled visit | Unscheduled lab visit added between two scheduled visits, with an SV record | Does it fall into an analysis window? | | 6 |
| Result below limit of quantification | Bilirubin below 3 reported as `<3`, with `LBSTRESN` missing | Exclude, impute or treat as 0? | 9 | |

Counts are changes in the answer key, after removing the study day lines that
go with partial dates. For repeat blood pressure readings, each reading pair
is two records.

## Answer key

`answer_key.csv` has one row per change:

| Column | Meaning |
|---|---|
| `study`, `domain`, `usubjid`, `seq` | Where the change is (`seq` is the `--SEQ` value, blank for SV and whole-visit changes) |
| `variable` | Variable changed, or `(new record)` |
| `original`, `new` | Value before and after |
| `pattern` | Pattern name, as in the table above |
| `note` | Context, such as which reference record a retest repeats |

There is no single correct ADaM answer for most of these patterns. The point is
to agree a rule, write it in the specification, and check that both programs
apply it the same way. The answer key tells you where the differences should
show up.

## CDISC CORE

The scenario was checked with CDISC CORE 1.0.0 (SDTMIG 3.4), using the
reference define.xml, with every unchanged domain taken from the reference
package. Compared with the reference data in the same run, only two rules
change:

| Rule | STRULE | SHAUN-H | Why |
|---|---|---|---|
| CORE-000544 (SVSEQ unique per subject) | 5,848 to 5,853 | 423 to 429 | SVSEQ is not part of SV in SDTMIG 3.4, so CORE reports every SV record (a known engine artefact, see each study's `docs/core_rounds.csv`); the new unscheduled visits add to the count |
| CORE-000717 (AESTDTC after last DSSTDTC) | 67 to 64 | 149 to 147 | Partial AE start dates can no longer be compared with the disposition date |

The patterns are valid SDTM, so they raise no new CORE findings of their own.
Every other rule gives the same count as the reference data (most reference
findings come from the empty MedDRA variables).

## Rebuilding

From the repository root:

```
pip install pandas pyreadstat
python scenarios/double-programming/build.py
```

The data is the same every time. The XPT files hold a creation timestamp, so
their bytes change with each build; the CSV files and answer key do not.
`build.py` writes CSV and XPT only. To refresh the Parquet and RDS copies,
run `python tools/convert_parquet.py` and `Rscript tools/convert_rds.R` from
the repository root afterwards.

## Limits

- Patterns are applied one after another, so a few records carry more than
  one (for example a retest at a visit whose lab dates were then moved, in
  which case the retest date moves too).
- Study days are recalculated for moved and new records only.
- No define.xml or Dataset-JSON for this scenario.
