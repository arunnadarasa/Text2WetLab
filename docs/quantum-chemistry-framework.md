# Quantum-to-Wet-Lab & NHS Diagnostic Safety Architecture (`Text2WetLab` v2.0)

**Extension Author:** Arun Nadarasa (*Innovation Fellow (Cohort 5), Mid and South Essex NHS Foundation Trust · NHS Clinical Entrepreneur (Cohort 8) · QuESP Cohort 1 · International Social Prescribing Pharmacy Association (ISPPA) & Global Social Prescribing Alliance, London, UK*)  
**Upstream Benchmark Foundation (`MIT`):** E. O'Leary, M. Alshehri & L. Legon (`PhysicalAIBenchmarks/Text2WetLab` 11-task core)

---

## 1. Referee-Calibrated Scope & Epistemic Guardrails

`Text2WetLab` connects **scalar-relativistic *ab initio* quantum chemistry** and **quantum-centric sample-based diagonalization (`SQD`)** directly to **verified physical Opentrons OT-2 liquid-handling protocols** and **single-Trust NHS clinical diagnostic safety (`NHS DCB0129`)**:

1. **Full *Ab Initio* `X2C/cc-pVDZ + QM/MM` Active Spaces vs. Spin-Adapted `DMRG`:**
   - Rather than toy 4-qubit JSON stubs, [`paper2protocol/quantum/cisd1_qmmm_dmrg.py`](../paper2protocol/quantum/cisd1_qmmm_dmrg.py) computes scalar-relativistic `sfx2c1e` (`X2C`) `cc-pVDZ` (`65` AOs) electrostatic `QM/MM` integrals (`FCIDUMP`) on the `1.65 Å` human `CISD1` (`MitoNEET`, `[2Fe-2S]`) crystal structure [`sources/cisd1-7p0o/7p0o_chainA.pdb`](../sources/cisd1-7p0o/7p0o_chainA.pdb) (`RCSB 7P0O`, Marjault et al., *Commun. Biol.* 2022, `DOI: 10.1038/s42003-022-03393-x`).
   - Exact `PySCF 2.15` `CASCI` (`12q` `CAS(6e,6o)` diff vs. `pyblock2` `SU(2) DMRG` = `7.7 × 10^{-11} Ha`) and spin-adapted `Block2 SU(2) DMRG` (`M = 16..256`) solve `24q` `CAS(12e,12o)` Holo (`-853.078888 Ha`) vs. Apo (`-853.071858 Ha`, `-7.03 mHa` pocket shift) and the `48q` `CAS(24e,24o)` coupled homodimer (`7.31 × 10^{12}` FCI determinants = `106.4 TiB`, `E_DMRG = -1706.153485 Ha`).
2. **Zero-Confounding Identical Recovery on Live `156-Qubit` `IBM Heron r2` & `Quantinuum Nexus`:**
   - Sealed in [`results/quantum/quantum_hardware_receipt.json`](../results/quantum/quantum_hardware_receipt.json), live hardware job **`dc9hj306hquc73a62itg`** (`ibm_marrakesh`, `6,144` shots, `XY4` dynamical decoupling + Pauli twirling, `\$0.00` Open Plan) passes physical QPU bitstrings, `Uniform-Random`, and `Simulated Annealing` bitstrings through the **exact same** zero-oracle particle-number projection & Slater–Condon subspace solver.
   - At `48q`, `ibm_marrakesh` achieves **`+156.78 mHa` (`+98.4 kcal/mol`) pure QPU lift over `Uniform-Random`**, while `Block2 SU(2) DMRG (M = 256)` remains `2,447.41 mHa` lower (`unconditional_bqp_advantage = False`).
   - Logical fault-tolerant compilation is verified on **Quantinuum Nexus (`Helios-1E-lite`, `0.00 HQC`)** via `Guppy 1.1 -> HUGR` `[[8,3,2]]` transversal `CCZ_L` postselection (`job 2e45fbcd-bb81-4830-8fdb-188ac5e3ffb5`, `4,745` HUGR bytes, `50.35%` dual-syndrome survival).
3. **15 Full 6-Layer Harbor Tasks (`9` Easy + `6` Paper-Only Hard) & 3D `MuJoCo` Verification:**
   - [`tasks/quantum-chemistry-assay`](../tasks/quantum-chemistry-assay) & [`tasks/quantum-chemistry-assay-hard`](../tasks/quantum-chemistry-assay-hard): 8-condition (`100 µL/well`) `CISD1` `[2Fe-2S]` + `49I` + `Erastin` synergy and monotherapy titration matrix (`429` `MuJoCo` frames, `0` collisions).
   - [`tasks/nhs-dpyd-ctdna-prep`](../tasks/nhs-dpyd-ctdna-prep) & [`tasks/nhs-dpyd-ctdna-prep-hard`](../tasks/nhs-dpyd-ctdna-prep-hard): 24-patient (`A1:C8`) NHS Genomic Medicine Service (`M215`) pre-treatment `DPYD` & `ctDNA` `1.2×` paramagnetic SPRI cleanup (`225` `MuJoCo` frames, `0` collisions) with **`NHS DCB0129` cross-patient tip-carryover vetoes**.
4. **Strict Two-Ledger Health Economics (`paper2protocol/economics/`):**
   - **Ledger A ([`paper2protocol/economics/rd_enpv.py`](../paper2protocol/economics/rd_enpv.py)):** Upstream biotech R&D `eNPV` (`10.5%` WACC, `ΔeNPV = +£0.145M` zero-PTRS floor / `+£0.659M` base case, `£36,763/yr` `OT-2` plate waste avoided; `never_mixed_with_nhs_inmb = True`).
   - **Ledger B ([`paper2protocol/economics/nhs_mse_hta_bia.py`](../paper2protocol/economics/nhs_mse_hta_bia.py)):** Single-Trust **Mid and South Essex NHS Foundation Trust (`ODS: QH8`, `N = 1,800` SACT/ADC starts/yr)** `NICE DSU TSD 14/18/22` half-cycle-corrected Cohort Markov model (`ΔCost = -£153.72`, `ΔQALY = +0.01423`, `DOMINANT`, `+£438.38/patient` `@ £20k/QALY`, `+£367.21/patient` `@ £15k/QALY` Claxton), `ISPOR` 5-Year Cash `BIA` (honest **Year-1 `-£70,042` net cash investment**, **Year-3 break-even**, **Year-5 `+£176,472`**), `10,000`-draw `PSA`/`CEAC`/`EVPPI`/`EVSI`, and York CHE `DCEA` (`Atkinson ε = 10.95` `EDE NHB = +50.07 QALYs`).

---

## 2. Reproducing All Quantum, Robotics, Modal GPU & HTA Artifacts

```bash
# 1. Provision Opentrons 7.5.0 Python 3.10 simulator environment
uv venv --python 3.10 .venv-ot
uv pip install --python .venv-ot/bin/python opentrons==7.5.0 opentrons-shared-data==7.5.0 pydantic==1.10.27

# 2. Rebuild Harbor tasks, sources table, master CSV & verify 6-point quantum robotics check
uv run python scripts/build_quantum_and_nhs_harbor_tasks.py
uv run python scripts/make_harbor.py --check
uv run python scripts/task_sources.py --check
uv run python scripts/verify_quantum_chemistry_assay.py

# 3. Render headless 3D MuJoCo animations & run adversarial + AdViSHE/quantum test suites
uv run --group eval python eval/ir_mujoco.py tasks/quantum-chemistry-assay/public/ir.json -o assets/examples3d/quantum-chemistry-assay.mp4
uv run --group eval python eval/ir_mujoco.py tasks/nhs-dpyd-ctdna-prep/public/ir.json -o assets/examples3d/nhs-dpyd-ctdna-prep.mp4
OT_VENV="$PWD/.venv-ot" uv run --group dev --group eval pytest -q

# 4. Run n=3 repeat open-weight evaluations on serverless Modal NVIDIA L4 GPUs (0 MB local RAM)
OT_VENV="$PWD/.venv-ot" uv run --no-project --python 3.11 --with modal --with certifi --with pydantic python scripts/run_modal_quantum_nhs_eval.py
```
