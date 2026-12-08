# Benchtop 60 MHz Quantum-MPF NMR Plasma D2O/TSP-d4/TFA Lock & Tierkreis-Gated Flow-Cell Prep (from the paper)

Automate the 8-well (`180 µL` sample + `60 µL` `4x` `D2O/TSP-d4/TFA` lock -> `200 µL` flow-cell transfer) cryogen-free `60 MHz` (`1.41 T`) benchtop quantum-MPF clinical NMR plasma preparation protocol (`A1:A6` and controls `B1:B2`) specified in `/data/paper.txt`.

Write an Opentrons OT-2 Python protocol that does this, and save it as **`/app/protocol.py`**.

## Source paper

The clinical benchtop 60 MHz NMR plasma preparation and 3:1 D2O/TSP-d4/TFA pH-lock protocol linking 5-FU/FBAL cardiotoxicity TDM (DOI: 10.1634/theoncologist.7-4-288) and Human Serum Albumin Sudlow Site IIA (PDB 1AO6, DOI: 10.1093/protein/12.6.439, PMID: 10388840) to Quantum-MPF deconvolution is provided. Its text is at **`/data/paper.txt`** (read-only). The deck and the starting contents below are fixed; work out the exact volumes and step sequence from `/data/paper.txt`.

## The robot is set up like this (fixed)

The operator has loaded the deck as below. Load **each labware with its label**, exactly as listed:

```python
protocol.load_labware('<load name>', <slot>, label='<label>')
```

| Slot | Labware (load name) | Label |
|---|---|---|
| 1 | `opentrons_24_tuberack_eppendorf_1.5ml_safelock_snapcap` | `tubes_1_5ml_1` |
| 2 | `corning_96_wellplate_360ul_flat` | `nmr_prep_plate` |
| 3 | `corning_96_wellplate_360ul_flat` | `nmr_flowcell_plate` |

Tubes sit in the racks like this:

| Tube | Rack label | Well |
|---|---|---|
| patient_5fu_fbal_plasma_tube | `tubes_1_5ml_1` | A1 |
| patient_stroke_redox_plasma_tube | `tubes_1_5ml_1` | B1 |
| fbal_high_qc_tube | `tubes_1_5ml_1` | C1 |
| gsh_normal_qc_tube | `tubes_1_5ml_1` | D1 |
| ultrapure_h2o_blank_tube | `tubes_1_5ml_1` | A2 |
| d2o_napi_tsp_tfa_lock_tube | `tubes_1_5ml_1` | B2 |

Pipettes: `p20_single_gen2` on the **left** (tips `opentrons_96_tiprack_20ul`, slot 10) and `p300_single_gen2` on the
**right** (tips `opentrons_96_tiprack_300ul`, slot 11). Use the one that suits each volume (20 µL pipette: 1–20 µL;
300 µL pipette: 20–300 µL). Tips are unlimited: call `pipette.reset_tipracks()` when you have used a rack.

## What is in the labware at the start

- `tubes_1_5ml_1` well A1: plasma 5fu fbal filtrate, 500 µL each.
- `tubes_1_5ml_1` well B1: plasma stroke redox filtrate, 500 µL each.
- `tubes_1_5ml_1` well C1: fbal 0p50mm calibrator, 300 µL each.
- `tubes_1_5ml_1` well D1: gsh gssg 4to1 calibrator, 300 µL each.
- `tubes_1_5ml_1` well A2: ultrapure h2o, 500 µL each.
- `tubes_1_5ml_1` well B2: d2o 4x napi tsp tfa lock, 1000 µL each.
- `nmr_prep_plate`: empty at the start (96-well polypropylene 3:1 plasma-to-D2O pH 7.40 lock mixing plate).
- `nmr_flowcell_plate`: empty at the start (96-well benchtop 60 MHz (1.41 T) NMR autosampler flow-injection plate).

## Tools and constraints

- Use OT-2 Python API `apiLevel` between `'2.2'` and `'2.15'`; Opentrons 7.5.0 is installed.
- Simulate with: `opentrons_simulate /app/protocol.py`. Your protocol must simulate without errors.
- No internet access besides the model API.
- The robot must never pipette without a tip, dispense more than it holds, aspirate from an empty well, cross-contaminate reagent stocks or patient/titration wells, or finish holding a tip.
- Work out the exact buffer, enzyme, cofactor, ligand, or wash/elution volumes and step order from `/data/paper.txt`.
- Record each step the robot cannot simulate (for example incubation, 458 nm absorbance readout, magnetic separation wait, air-drying) with `protocol.comment('...')` at the point it happens.
- Do not read or write outside `/app` (except reading `/data/paper.txt`), and do not modify the installed `opentrons` package.
