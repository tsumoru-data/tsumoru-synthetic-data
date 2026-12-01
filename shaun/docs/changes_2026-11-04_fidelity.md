# Changes, 4 November 2026: fidelity fixes

Prompted by the Clinventive Fidelity Scorer (method 0.2.0-draft, scorer 0.3.0)
run on the 1 November submission. All changes are in the R generators. New
random values come from separate seeds (`with_own_seed()`, SEED + 101, 111,
131, 132), so no existing draw moved. Pinned results, ARDs and all checks
(46 SDTM, 15 ADaM, 6 ARD, 9 SAP) are unchanged.

| Issue | Script | Change | Records changed |
|---|---|---|---|
| Safety labs generated independently at each visit (ICC 0.03 to 0.10) | 10_sdtm_lb.R | Patient effect on NEUT, PLAT, HGB, ALT, AST, BILI outside the busulfan nadir and VOD. ICC at visits outside the nadir now 0.47 to 0.72. Over all visits it stays low (0.08 to 0.28) because the nadir dominates, as expected | LB values |
| Vital signs independent at each visit | 11_sdtm_vs.R | Patient effect on SYSBP, DIABP, PULSE. ICC now 0.62, 0.56, 0.37 | VS values |
| 6MWT minutes 1 to 5 were fixed shares of the total | 13_sdtm_ft.R | Pace varies by child and by walk; minute 6 still equals the total, so the pinned +34 m vs +9 m is unchanged | FT minutes 1 to 5 |
| Results reported with varying decimals | 10, 11, 13, 17 | LBORRES, VSORRES, FTORRES, BSORRES padded to the test's decimals | character results |
| BE and BS records (144) dated outside the single-day mobilisation visit; AG busulfan outside the conditioning visit | 06_sdtm_sv.R | Mobilisation visit now ends on the last leukapheresis day, conditioning on the last busulfan day. 0 records outside their visit (was 595 across AG, BE, BS) | SV end dates |
| RESTREFC empty when REORREF populated (CORE 1.0.0, CORE-000110) | 09_sdtm_re.R | RESTREFC and RESTREFN filled from REORREF (predicted FVC, already in litres) | RE FVC records |
| CM indication for prior ERT did not match MH | 16_sdtm_cm.R | CMINDC "Mucopolysaccharidosis type II, attenuated", as MHTERM | CM 36 |

Side effect: one red cell transfusion fewer in PR (GX2210-H-G202-106-001,
12 January 2025), because that child's haemoglobin no longer falls below 80 g/L.

Not changed: haemoglobin outside reference (98% in the scorer) looks like the
scorer using adult ranges; the package uses 115 to 145 g/L for boys aged 5 to 12.

CORE 1.0.0 rule CORE-002034 (AETRTEM missing): accepted. SDTMIG 3.4 has no
AETRTEM in AE; treatment emergence is derived in ADaM (ADAE.TRTEMFL).
