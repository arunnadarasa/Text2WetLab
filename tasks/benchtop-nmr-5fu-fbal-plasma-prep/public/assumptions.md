# Assumptions & NHS DCB0129 Benchtop 60 MHz Quantum-NMR Guardrails (`benchtop-nmr-5fu-fbal-plasma-prep`)

- Enforces exact `3:1` (`180 µL` sample : `60 µL` `4x` `D2O` phosphate/TSP-d4/TFA stock) pH `7.40` locking so ionizable `FBAL` (`CHF-CH2NH3+`) and `Glutamate`/`GSH` resonances match the `HQS struqture-py` + `Qiskit MPF` rotating-frame spin Hamiltonian within `<= 0.01 ppm` (`HAZ-CQ-007`).
- `Tierkreis 3.2` `Graph.ifelse` (`HAZ-CQ-008`) authorizes the `200 µL` `nmr_flowcell_plate` autosampler load (`0.0 µL` on shim/pH hold) under mandatory human SACT pharmacist and biomedical scientist sign-off.
