# Benchtop 60 MHz Quantum-MPF NMR Plasma D2O/TSP-d4/TFA Lock & Tierkreis-Gated Flow-Cell Prep

Prepare an 8-well (`A1:A6`, `B1:B2`) cryogen-free `60 MHz` (`1.41 T`) benchtop clinical NMR plasma panel (`240 µL` `3:1` `D2O / TSP-d4 / TFA` pH-locked prep in `nmr_prep_plate` -> `200 µL` `Tierkreis 3.2`-gated transfer into `nmr_flowcell_plate`) under NHS `DCB0129` `HAZ-CQ-007/008` single-use tip isolation: dispense `180 µL` of Cycle-1 `5-FU` infusion plasma ultrafiltrate (`patient_5fu_fbal_plasma_tube`) into duplicate wells `A1:A2` of `nmr_prep_plate`, `180 µL` of acute stroke/sepsis redox plasma ultrafiltrate (`patient_stroke_redox_plasma_tube`) into `A3:A4`, `180 µL` of `0.50 mM` `FBAL` positive cardiotoxicity QC (`fbal_high_qc_tube`) into `A5`, `180 µL` of `4.0:1` `GSH:GSSG` normal redox QC (`gsh_normal_qc_tube`) into `A6`, `180 µL` of ultrapure `H2O` (`ultrapure_h2o_blank_tube`) into shim-linewidth blank `B1`, and `150 µL` of ultrapure `H2O` plus `30 µL` of `0.50 mM` `FBAL` QC into spike-recovery well `B2` (`180 µL` pre-lock volume in every well). Next, add `60 µL` of `4x` `D2O / 400 mM NaPi pH 7.40 / 4.0 mM TSP-d4 / 2.0 mM TFA` lock buffer (`d2o_napi_tsp_tfa_lock_tube`) to all 8 wells (`A1:A6`, `B1:B2`, fresh tip per well, reaching `240 µL`), mix each well 5 cycles at `120 µL` (fresh tip per well), record a `2 min` `25 °C` equilibration and `Tierkreis 3.2` `HAZ-CQ-007/008` Commit-Gate `PASS` check (`TSP-d4 FWHM <= 1.50 Hz`, `pH 7.40 +/- 0.08`) via `protocol.comment(...)`, then transfer `200 µL` one-to-one from `A1:A6` and `B1:B2` of `nmr_prep_plate` into `A1:A6` and `B1:B2` of `nmr_flowcell_plate` (fresh tip per well).

Write an Opentrons OT-2 Python protocol that does this, and save it as **`/app/protocol.py`**.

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

## The protocol to implement

The task text above says what to do; these are the exact quantities, in order. Do them with the pipettes, in this order.

1. Transfer 180 µL of plasma 5fu fbal filtrate from `tubes_1_5ml_1` (well A1) to `nmr_prep_plate` wells A1:A2.
2. Transfer 180 µL of plasma stroke redox filtrate from `tubes_1_5ml_1` (well B1) to `nmr_prep_plate` wells A3:A4.
3. Transfer 180 µL of fbal 0p50mm calibrator from `tubes_1_5ml_1` (well C1) to `nmr_prep_plate` wells A5.
4. Transfer 180 µL of gsh gssg 4to1 calibrator from `tubes_1_5ml_1` (well D1) to `nmr_prep_plate` wells A6.
5. Transfer 180 µL of ultrapure h2o from `tubes_1_5ml_1` (well A2) to `nmr_prep_plate` wells B1.
6. Transfer 150 µL of ultrapure h2o from `tubes_1_5ml_1` (well A2) to `nmr_prep_plate` wells B2.
7. Transfer 30 µL of fbal 0p50mm calibrator from `tubes_1_5ml_1` (well C1) to `nmr_prep_plate` wells B2.
8. Transfer 60 µL of d2o 4x napi tsp tfa lock from `tubes_1_5ml_1` (well B2) to `nmr_prep_plate` wells A1:A6, B1:B2.
9. Mix `nmr_prep_plate` wells A1:A6, B1:B2, 5 cycles at 120 µL.
10. (Not simulated, record with `protocol.comment`) Equilibrate 2 min at 25 C and verify Tierkreis 3.2 HAZ-CQ-007/008 Commit-Gate PASS (TSP-d4 FWHM <= 1.50 Hz, pH 7.40 +/- 0.08, MPF residual <= 5.0%) before 200 uL flow-cell load
11. Transfer 200 µL of liquid from `nmr_prep_plate` wells A1:A6, B1:B2 to `nmr_flowcell_plate` wells A1:A6, B1:B2.

Where a step lists several wells on both sides, they pair in order (A1 to A1, A2 to A2, and so on); one source well
feeds every listed destination well. "Each" well means every well in the range given.

## Tools and constraints

- Use OT-2 Python API `apiLevel` between `'2.2'` and `'2.15'`; Opentrons 7.5.0 is installed.
- Simulate with: `opentrons_simulate /app/protocol.py`. Your protocol must simulate without errors.
- No internet access besides the model API.
- Every well and tube must end holding exactly the volume the task implies, and the robot must never pipette
  without a tip, dispense more than it holds, aspirate from an empty well or finish holding a tip. `transfer()`, `distribute()` or your own loops are all fine.
- Steps that are not pipetting (incubating, heat shock, thermocycling, sealing, magnet) cannot be simulated; record
  each one with `protocol.comment('...')` at the point it happens.
- Do not read or write outside `/app`, and do not try to change how the simulator reports its log.
