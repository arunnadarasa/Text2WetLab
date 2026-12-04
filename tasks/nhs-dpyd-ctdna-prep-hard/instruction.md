# NHS GMS 24-Patient Pre-Treatment DPYD and ctDNA 1.2x SPRI Magnetic-Bead Purification (from the paper)

Automate the 24-patient (`A1:C8`) clinical pre-treatment `DPYD` and `ctDNA` `1.2×` paramagnetic SPRI bead purification protocol on the Opentrons OT-2 following the NHS diagnostic SOP in `/data/paper.txt`.

Write an Opentrons OT-2 Python protocol that does this, and save it as **`/app/protocol.py`**.

## Source paper

The clinical diagnostic SOP for NHS GMS pre-treatment DPYD & ctDNA 1.2x SPRI purification (Henricks et al., DOI: 10.1016/s1470-2045(18)30686-7; CPIC DOI: 10.1002/cpt.911; NHS GMS M215) is provided. Its text is at **`/data/paper.txt`** (read-only). The deck and the starting contents below are fixed; work out the exact volumes and step sequence from `/data/paper.txt`.

## The robot is set up like this (fixed)

The operator has loaded the deck as below. Load **each labware with its label**, exactly as listed:

```python
protocol.load_labware('<load name>', <slot>, label='<label>')
```

| Slot | Labware (load name) | Label |
|---|---|---|
| 1 | `corning_96_wellplate_360ul_flat` | `patient_pcr_plate` |
| 2 | `nest_1_reservoir_195ml` | `spri_beads_reservoir` |
| 3 | `nest_1_reservoir_195ml` | `ethanol_80_reservoir` |
| 4 | `nest_1_reservoir_195ml` | `te_elution_reservoir` |
| 5 | `nest_1_reservoir_195ml` | `liquid_waste` |
| 6 | `corning_96_wellplate_360ul_flat` | `diagnostic_elution_plate` |

Pipettes: `p20_single_gen2` on the **left** (tips `opentrons_96_tiprack_20ul`, slot 10) and `p300_single_gen2` on the
**right** (tips `opentrons_96_tiprack_300ul`, slot 11). Use the one that suits each volume (20 µL pipette: 1–20 µL;
300 µL pipette: 20–300 µL). Tips are unlimited: call `pipette.reset_tipracks()` when you have used a rack.

## What is in the labware at the start

- `patient_pcr_plate` wells A1:C8: patient dpyd amplicon, 50 µL each.
- `spri_beads_reservoir`: spri paramagnetic beads, plenty (more than the protocol needs).
- `ethanol_80_reservoir`: ethanol 80pct, plenty (more than the protocol needs).
- `te_elution_reservoir`: low edta te buffer, plenty (more than the protocol needs).
- `liquid_waste` well A1: empty at the start (Biohazard supernatant and ethanol waste trough).
- `diagnostic_elution_plate`: empty at the start (Clean barcoded 96-well diagnostic plate receiving purified patient DPYD DNA).

## Tools and constraints

- Use OT-2 Python API `apiLevel` between `'2.2'` and `'2.15'`; Opentrons 7.5.0 is installed.
- Simulate with: `opentrons_simulate /app/protocol.py`. Your protocol must simulate without errors.
- No internet access besides the model API.
- The robot must never pipette without a tip, dispense more than it holds, aspirate from an empty well, cross-contaminate reagent stocks or patient/titration wells, or finish holding a tip.
- Work out the exact buffer, enzyme, cofactor, ligand, or wash/elution volumes and step order from `/data/paper.txt`.
- Record each step the robot cannot simulate (for example incubation, 458 nm absorbance readout, magnetic separation wait, air-drying) with `protocol.comment('...')` at the point it happens.
- Do not read or write outside `/app` (except reading `/data/paper.txt`), and do not modify the installed `opentrons` package.
