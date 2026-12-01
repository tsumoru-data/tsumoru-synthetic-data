# Changes, 4 November 2026: fidelity fixes

Prompted by the Clinventive Fidelity Scorer (method 0.2.0-draft, scorer 0.3.0)
run on the 1 November submission. All changes are in the R generators. New
random values come from separate seeds (`with_own_seed()`, SEED + 141 and
SEED + 151), so no existing draw moved. Pinned results, ARDs and all checks
(22 SDTM, 17 ADaM, 7 ARD, 15 SAP) are unchanged.
TTDOS uses the progression date for these patients, so the DS date change does not move it.

| Issue | Script | Change | Records changed |
|---|---|---|---|
| Vital signs generated independently at each visit (ICC about 0) | 14_sdtm_lb_vs.R | Patient effect on SYSBP, DIABP, PULSE, TEMP; visit noise scaled so the total spread is unchanged. ICC now SYSBP 0.60, DIABP 0.53, PULSE 0.47, TEMP 0.30 | VS values |
| Glucose too high (scorer: 85% outside reference) | 14_sdtm_lb_vs.R | Mean 6.1 to 5.5 mmol/L; dexamethasone effect +1.2 to +1.0. Mean now 5.9; above 7.8: 11% to 1% | LB GLUC |
| Results reported with varying decimals | 14_sdtm_lb_vs.R | LBORRES, VSORRES padded to the test's decimals (4.5 becomes 4.50) | LB, VS character results |
| PK Cmax and AUC not consistent within a patient | 15_sdtm_pc_pp.R | Patient effect on volume. Cmax ICC by analyte: AX4471 -0.04 to 0.87, total antibody -0.22 to 0.84 | PC, PP values |
| CM indication "PERITUMOURAL OEDEMA" had no MH record | 13_sdtm_mh_pr_cm.R | MH record "PERITUMOURAL OEDEMA" for each patient on dexamethasone before randomisation, dated to the day the steroid started (a month-only date in the month of the first dose could not be told apart from on-study, CORE-000236). Dexamethasone started after progression keeps the indication without an MH record: that oedema comes from the progression | MH rows added |
| Treatment discontinuation dated before the last dose (CORE 1.0.0, CORE-002079) | 10_sdtm_ex_dm_ds.R | DS treatment disposition dated on or after the last dose (6 patients, all progressive disease: a dose given while the scan was being read) | DS 6 dates |
| Pre-dose PCELTM "PT-0.25H" not a valid ISO 8601 duration (CORE 1.0.0, CORE-002113) | 15_sdtm_pc_pp.R | "-PT15M" | PC pre-dose records |
| CD-03: AX4471-052-1004 dosed after the DRUG WITHDRAWN AE ended | 12_sdtm_ae_ce_dd.R | A withdrawn event that ended before the last dose now ends 7 days after it. Only this patient was affected | AE 1 end date; linked filgrastim CM end date |

Not changed:
- ALT ICC is about 0 because AE-graded values (up to 1000 U/L) sit beside
  normal ones; within the normal range the ICC is 0.56, as for AST.
- PC and PP use 3 significant figures, which is how bioanalytical results are
  reported, so they keep varying decimals.
- CORE 1.0.0 rule CORE-002034 (AETRTEM missing): accepted. SDTMIG 3.4 has no
  AETRTEM in AE; treatment emergence is derived in ADaM (ADAE.TRTEMFL).
