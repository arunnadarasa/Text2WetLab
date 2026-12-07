# Human CYP2C19 Heme Compound I VUS Reflex Clopidogrel Bioactivation & LC-MS/MS Quench Assay (NICE DG59) (from the paper)

Automate the 8-well (`100 µL` reaction -> `150 µL` quenched) NICE `DG59` clinical reflex human `CYP2C19` Heme Compound I `clopidogrel -> 2-oxo-clopidogrel` microsomal bioactivation and `LC-MS/MS` quench assay (`A1:A6` and blanks `B1:B2`) specified in `/data/paper.txt`.

Write an Opentrons OT-2 Python protocol that does this, and save it as **`/app/protocol.py`**.

## Source paper

The microsomal reflex protocol linking CYP2C19 Heme Compound I (PDB 4GQS, DOI: 10.1074/jbc.m112.408179, PMID: 23118231; CPIC DOI: 10.1002/cpt.2526, PMID: 35034351) explicit-Fe(3d) S-CORE SQD predictions to LC-MS/MS clopidogrel bioactivation is provided. Its text is at **`/data/paper.txt`** (read-only). The deck and the starting contents below are fixed; work out the exact volumes and step sequence from `/data/paper.txt`.

## The robot is set up like this (fixed)

The operator has loaded the deck as below. Load **each labware with its label**, exactly as listed:

```python
protocol.load_labware('<load name>', <slot>, label='<label>')
```

| Slot | Labware (load name) | Label |
|---|---|---|
| 1 | `opentrons_24_tuberack_eppendorf_1.5ml_safelock_snapcap` | `tubes_1_5ml_1` |
| 2 | `corning_96_wellplate_360ul_flat` | `cyp2c19_reflex_plate` |

Tubes sit in the racks like this:

| Tube | Rack label | Well |
|---|---|---|
| kpo4_mgcl2_buffer_tube | `tubes_1_5ml_1` | A1 |
| wt_cyp2c19_microsomes_tube | `tubes_1_5ml_1` | B1 |
| r144h_cyp2c19_vus_tube | `tubes_1_5ml_1` | C1 |
| r433w_cyp2c19_nofunc_tube | `tubes_1_5ml_1` | D1 |
| r410c_cyp2c19_normal_tube | `tubes_1_5ml_1` | A2 |
| clopidogrel_100um_tube | `tubes_1_5ml_1` | B2 |
| nadph_regen_tube | `tubes_1_5ml_1` | C2 |
| acn_d4_quench_tube | `tubes_1_5ml_1` | D2 |

Pipettes: `p20_single_gen2` on the **left** (tips `opentrons_96_tiprack_20ul`, slot 10) and `p300_single_gen2` on the
**right** (tips `opentrons_96_tiprack_300ul`, slot 11). Use the one that suits each volume (20 µL pipette: 1–20 µL;
300 µL pipette: 20–300 µL). Tips are unlimited: call `pipette.reset_tipracks()` when you have used a rack.

## What is in the labware at the start

- `tubes_1_5ml_1` well A1: kpo4 mgcl2 ph74, 1200 µL each.
- `tubes_1_5ml_1` well B1: cyp2c19 wt supersomes, 200 µL each.
- `tubes_1_5ml_1` well C1: cyp2c19 r144h vus, 200 µL each.
- `tubes_1_5ml_1` well D1: cyp2c19 r433w nofunc, 200 µL each.
- `tubes_1_5ml_1` well A2: cyp2c19 r410c normal, 200 µL each.
- `tubes_1_5ml_1` well B2: clopidogrel 100um, 300 µL each.
- `tubes_1_5ml_1` well C2: nadph regenerating mix, 400 µL each.
- `tubes_1_5ml_1` well D2: acn clopidogrel d4 quench, 800 µL each.
- `cyp2c19_reflex_plate`: empty at the start (96-well polypropylene microsomal bioactivation & LC-MS/MS quench plate).

## Tools and constraints

- Use OT-2 Python API `apiLevel` between `'2.2'` and `'2.15'`; Opentrons 7.5.0 is installed.
- Simulate with: `opentrons_simulate /app/protocol.py`. Your protocol must simulate without errors.
- No internet access besides the model API.
- The robot must never pipette without a tip, dispense more than it holds, aspirate from an empty well, cross-contaminate reagent stocks or patient/titration wells, or finish holding a tip.
- Work out the exact buffer, enzyme, cofactor, ligand, or wash/elution volumes and step order from `/data/paper.txt`.
- Record each step the robot cannot simulate (for example incubation, 458 nm absorbance readout, magnetic separation wait, air-drying) with `protocol.comment('...')` at the point it happens.
- Do not read or write outside `/app` (except reading `/data/paper.txt`), and do not modify the installed `opentrons` package.
