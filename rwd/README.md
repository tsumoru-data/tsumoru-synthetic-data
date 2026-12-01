# Synthetic real-world data: tables and cohort definitions

## Tables delivered (rows)

| Source | Clinical and health system tables |
|---|---|
| `linked_hes` | condition_occurrence 4,280, death 1,815, drug_exposure 4,237, location 5, measurement 2,873, observation_period 2,140, person 2,140, procedure_occurrence 2,170, visit_occurrence 2,170 |
| `mps_track` | care_site 34, condition_occurrence 72, death 1, drug_exposure 248, location 12, measurement 643, observation 144, observation_period 72, person 72 |
| `nord_rw` | care_site 8, condition_occurrence 1,580, death 509, drug_exposure 3,208, measurement 2,350, note 120, note_nlp 120, observation_period 600, person 600, procedure_occurrence 1,200 |

Each source also has CDM_SOURCE, CONCEPT (46 local concepts), VOCABULARY, DOMAIN and CONCEPT_CLASS.

## Cohort definitions

These are the cohorts the databases were built to support. Counts and results
are left for you to derive.

- **NORD-RW external control arm**: first lomustine exposure on or after 2021-01-01; IDH1 R132H IHC negative; a recurrence condition record; age 18 or over at the first lomustine dose.
  Covariates: age at index, latest KPS, MGMT status from the pathology record (missing = UNKNOWN), extent of original resection, maximum dexamethasone dose (none = 0).
  Outcome: days from index to death, censored at the end of the observation period.
  Analysis: logistic propensity score for trial membership; odds weights for the ECA, trimmed at the 1st and 99th percentiles; weighted Cox with robust variance against the STRULE Rivo-Ect FAS arm (OS from ADTTE, covariates from ADSL, PR and CM).
- **NORD-RW abstraction set**: the 120 NOTE rows; LLM output in NOTE_NLP; adjudicated status in MEASUREMENT with the abstraction type concept. 119 letters are de-identified ("NORD-RW ref NRW-nnnnn"); one letter is deliberately left with a fictional name and a test-range NHS number, as an example of a missed de-identification.
- **Linked HES attrition**: glioblastoma or glioma condition record; IDH-wildtype from the registry IDH record; any lomustine exposure among them. Small-cell examples within that group: age at first lomustine 75 or over, MGMT unmethylated, location Region C; female with a re-resection procedure. KM from first lomustine for those aged 75 or over.
- **MPS-Track pool**: attenuated phenotype observation and no idursulfase exposure. Country from the centre code; IDS variant class from OBSERVATION; age at the first uGAG measurement.
