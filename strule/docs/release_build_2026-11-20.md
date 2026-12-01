# Public release build (20 November 2026)

`R/94_release.R` copies the finished SDTM, ADaM, define.xml and submission
package to `release/` with every MedDRA-derived variable empty in AE, MH and
ADAE (and the ADAE SOC and PT first-occurrence flags). It reads finished outputs
only, so the internal build is unchanged (checked by md5). Run it after
`run_all.R`, or set TSUMORU_RELEASE=1.

`tools/code_meddra.R` lets a MedDRA subscriber fill the variables back in from
their own MedDRA ASCII files. Tested with invented MedDRA-format files built from
the package's own terms: the coded release matches the internal build on every
AE, MH and ADAE variable.

CORE 0.17.1 release (2a90a38), `-ps 2`: 6,670 issues on both the internal and the
release SDTM. CORE-000024 (AEBODSYS filled, AEBDSYCD empty, 1,405) is replaced by
CORE-000356 (Required AEDECOD empty, 1,405). Accepted by design. In STRULE, CORE-000767 (116) also becomes CORE-000766 (116) on the AE to FA link.
