# Human CISD1 (7P0O [2Fe-2S]) X2C/cc-pVDZ QM/MM Ferroptosis Synergy Titration Assay (from the paper)

Automate the 8-condition human CISD1 (MitoNEET, PDB 7P0O [2Fe-2S]) + 49I + Erastin ferroptosis synergy and monotherapy assay (wells A1:A6 and controls B1:B2, 100 µL final volume per well) specified in `/data/paper.txt`.

Write an Opentrons OT-2 Python protocol that does this, and save it as **`/app/protocol.py`**.

## Source paper

The biochemical stoichiometry and X2C/cc-pVDZ QM/MM binding protocol for human CISD1 (PDB 7P0O, DOI: 10.1038/s42003-022-03393-x, PMID: 35538231) are provided. Its text is at **`/data/paper.txt`** (read-only). The deck and the starting contents below are fixed; work out the exact volumes and step sequence from `/data/paper.txt`.

## The robot is set up like this (fixed)

The operator has loaded the deck as below. Load **each labware with its label**, exactly as listed:

```python
protocol.load_labware('<load name>', <slot>, label='<label>')
```

| Slot | Labware (load name) | Label |
|---|---|---|
| 1 | `opentrons_24_tuberack_eppendorf_1.5ml_safelock_snapcap` | `tubes_1_5ml_1` |
| 2 | `corning_96_wellplate_360ul_flat` | `assay_plate` |

Tubes sit in the racks like this:

| Tube | Rack label | Well |
|---|---|---|
| reaction_buffer_tube | `tubes_1_5ml_1` | A1 |
| cisd1_enzyme_tube | `tubes_1_5ml_1` | B1 |
| nadph_cofactor_tube | `tubes_1_5ml_1` | C1 |
| inhibitor_49i_tube | `tubes_1_5ml_1` | D1 |
| erastin_tube | `tubes_1_5ml_1` | A2 |

Pipettes: `p20_single_gen2` on the **left** (tips `opentrons_96_tiprack_20ul`, slot 10) and `p300_single_gen2` on the
**right** (tips `opentrons_96_tiprack_300ul`, slot 11). Use the one that suits each volume (20 µL pipette: 1–20 µL;
300 µL pipette: 20–300 µL). Tips are unlimited: call `pipette.reset_tipracks()` when you have used a rack.

## What is in the labware at the start

- `tubes_1_5ml_1` well A1: tris buffer ph74, 1400 µL each.
- `tubes_1_5ml_1` well B1: cisd1 2fe2s holoprotein, 500 µL each.
- `tubes_1_5ml_1` well C1: nadph cofactor, 500 µL each.
- `tubes_1_5ml_1` well D1: inhibitor 49i, 300 µL each.
- `tubes_1_5ml_1` well A2: erastin, 300 µL each.
- `assay_plate`: empty at the start (96-well flat-bottom optical assay plate).

## Tools and constraints

- Use OT-2 Python API `apiLevel` between `'2.2'` and `'2.15'`; Opentrons 7.5.0 is installed.
- Simulate with: `opentrons_simulate /app/protocol.py`. Your protocol must simulate without errors.
- No internet access besides the model API.
- The robot must never pipette without a tip, dispense more than it holds, aspirate from an empty well, cross-contaminate reagent stocks or patient/titration wells, or finish holding a tip.
- Work out the exact buffer, enzyme, cofactor, ligand, or wash/elution volumes and step order from `/data/paper.txt`.
- Record each step the robot cannot simulate (for example incubation, 458 nm absorbance readout, magnetic separation wait, air-drying) with `protocol.comment('...')` at the point it happens.
- Do not read or write outside `/app` (except reading `/data/paper.txt`), and do not modify the installed `opentrons` package.
