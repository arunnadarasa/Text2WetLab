# Assumptions & NHS DCB0129 Patient-Safety Guardrails (`nhs-dpyd-ctdna-prep`)

- 24 patient specimens occupy `A1:C8` on `patient_pcr_plate` (`50 µL` starting PCR amplicon volume).
- `1.2×` SPRI ratio (`60 µL` beads) retains short `120–180 bp` `DPYD` / cell-free `ctDNA` amplicons.
- Reusing a contaminated tip across patient wells risks false-positive mutant allele carryover (triggering inappropriate 5-FU/capecitabine dose omission or `7–14d` SACT delay) and fails `no_cross_contamination`.
