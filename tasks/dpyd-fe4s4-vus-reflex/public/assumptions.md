# Assumptions & NHS DCB0129 Reflex Guardrails (`dpyd-fe4s4-vus-reflex`)

- Triggered whenever `X2C/cc-pVDZ + QM/MM + LUCJ-SQD` flags a non-4-SNP `[4Fe-4S]`-domain `DPYD` `VUS` (`e.g. p.Tyr186Cys` missed by `AlphaMissense = 0.1532`) so false positives are eliminated prior to `5-FU` dose reduction.
- Reusing a tip from `WT` (`A1:A2`) into `p.Gln156Glu` (`A5`) or `p.Tyr186Cys` (`A3:A4`) carries catalytically active enzyme into a deficient well, creating a hazardous false-normal `DCB0129` result.
