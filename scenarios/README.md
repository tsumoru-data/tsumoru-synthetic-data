# Scenarios

The study packages in `strule/` and `shaun/` are the clean reference data.
They are never changed.

Each folder here is a scenario: a copy of some reference domains with
deliberate changes for one purpose, built by a script from the reference data,
with an answer key listing every change.

| Scenario | Purpose | Status |
|---|---|---|
| [`double-programming/`](double-programming/) | Data patterns that two programmers often handle differently: partial dates, retests, repeat readings, unscheduled visits, out-of-window dates, results below the limit of quantification | Available |
| `conformance/` | Deliberate CDISC issues for testing validators such as CORE | Planned |
| `edge-cases/` | Rare but real situations, such as early death, no post-baseline data or withdrawn consent | Planned |

Each scenario folder has:

- `README.md`: what it is for and what was changed
- `build.py`: the script that makes it from the reference data, with a fixed seed
- `answer_key.csv`: every change (study, domain, subject, sequence number,
  variable, original value, new value, pattern, note)
- `strule/` and `shaun/`: the changed domains, as CSV, XPT, Parquet and RDS

Scenario data has no define.xml or Dataset-JSON of its own. Use the reference
define.xml for variable definitions. Each scenario README says how its CORE
results differ from the reference data.

Ideas for new patterns or scenarios are welcome as GitHub issues.
