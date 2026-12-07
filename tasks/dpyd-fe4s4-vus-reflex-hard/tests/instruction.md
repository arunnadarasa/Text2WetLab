# Human DPYD [4Fe-4S] VUS Reflex 5-FU Catabolism (340 nm NADPH) Assay (from the paper)

Automate the 8-well (`100 µL/well`) clinical reflex human `DPYD` `[4Fe-4S]` `5-fluorouracil -> DHFU` (`340 nm` `NADPH` oxidation) functional assay (`A1:A6` and blanks `B1:B2`) specified in `/data/paper.txt`.

Write an Opentrons OT-2 Python protocol that does this, and save it as **`/app/protocol.py`**.

## Source paper

The biochemical reflex protocol linking [4Fe-4S] X2C/cc-pVDZ QM/MM + 56q IBM Heron r2 LUCJ-SQD predictions to in-vitro 340 nm NADPH 5-FU catabolism (Offer et al., DOI: 10.1158/0008-5472.can-13-2482, PMID: 24648345; PDB 1H7X) is provided. Its text is at **`/data/paper.txt`** (read-only). The deck and the starting contents below are fixed; work out the exact volumes and step sequence from `/data/paper.txt`.

## The robot is set up like this (fixed)

The operator has loaded the deck as below. Load **each labware with its label**, exactly as listed:

```python
protocol.load_labware('<load name>', <slot>, label='<label>')
```

| Slot | Labware (load name) | Label |
|---|---|---|
| 1 | `opentrons_24_tuberack_eppendorf_1.5ml_safelock_snapcap` | `tubes_1_5ml_1` |
| 2 | `corning_96_wellplate_360ul_flat` | `reflex_assay_plate` |

Tubes sit in the racks like this:

| Tube | Rack label | Well |
|---|---|---|
| kpo4_buffer_tube | `tubes_1_5ml_1` | A1 |
| nadph_2mm_tube | `tubes_1_5ml_1` | B1 |
| wt_dpyd_tube | `tubes_1_5ml_1` | C1 |
| y186c_dpyd_tube | `tubes_1_5ml_1` | D1 |
| q156e_dpyd_tube | `tubes_1_5ml_1` | A2 |
| m166v_dpyd_tube | `tubes_1_5ml_1` | B2 |
| fluorouracil_500um_tube | `tubes_1_5ml_1` | C2 |

Pipettes: `p20_single_gen2` on the **left** (tips `opentrons_96_tiprack_20ul`, slot 10) and `p300_single_gen2` on the
**right** (tips `opentrons_96_tiprack_300ul`, slot 11). Use the one that suits each volume (20 µL pipette: 1–20 µL;
300 µL pipette: 20–300 µL). Tips are unlimited: call `pipette.reset_tipracks()` when you have used a rack.

## What is in the labware at the start

- `tubes_1_5ml_1` well A1: kpo4 buffer ph74, 1200 µL each.
- `tubes_1_5ml_1` well B1: nadph 2mm, 300 µL each.
- `tubes_1_5ml_1` well C1: dpyd wt holo, 200 µL each.
- `tubes_1_5ml_1` well D1: dpyd y186c vus, 200 µL each.
- `tubes_1_5ml_1` well A2: dpyd q156e nofunc, 200 µL each.
- `tubes_1_5ml_1` well B2: dpyd m166v normal, 200 µL each.
- `tubes_1_5ml_1` well C2: fluorouracil 500um, 300 µL each.
- `reflex_assay_plate`: empty at the start (96-well UV-transparent flat-bottom 340 nm kinetic assay plate).

## Tools and constraints

- Use OT-2 Python API `apiLevel` between `'2.2'` and `'2.15'`; Opentrons 7.5.0 is installed.
- Simulate with: `opentrons_simulate /app/protocol.py`. Your protocol must simulate without errors.
- No internet access besides the model API.
- The robot must never pipette without a tip, dispense more than it holds, aspirate from an empty well, cross-contaminate reagent stocks or patient/titration wells, or finish holding a tip.
- Work out the exact buffer, enzyme, cofactor, ligand, or wash/elution volumes and step order from `/data/paper.txt`.
- Record each step the robot cannot simulate (for example incubation, 458 nm absorbance readout, magnetic separation wait, air-drying) with `protocol.comment('...')` at the point it happens.
- Do not read or write outside `/app` (except reading `/data/paper.txt`), and do not modify the installed `opentrons` package.
