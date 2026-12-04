# Human CISD1 (7P0O [2Fe-2S]) X2C/cc-pVDZ QM/MM Ferroptosis Synergy Titration Assay

Prepare an 8-well (100 µL/well) human CISD1 (MitoNEET, PDB 7P0O [2Fe-2S]) ferroptosis synergy and monotherapy titration matrix in `assay_plate` (`A1:A6` and controls `B1:B2`): dispense Tris-HCl pH 7.4 buffer (`70 µL` into `A1:A3` and `A5:A6`, `80 µL` into `A4`, `85 µL` into `B1`, `95 µL` into `B2`), `5 µL` of 1 mM NADPH cofactor into all 8 wells (`A1:A6`, `B1:B2`), `10 µL` of 250 nM CISD1 holoprotein into `A1:A6` and `B1` (leaving `B2` enzyme-free as apo blank), titrate 100 µM inhibitor `49I` (`7.5 µL` A1, `10 µL` A2, `5 µL` A3, `2.5 µL` A4, `15 µL` A5) and 100 µM `Erastin` (`7.5 µL` A1, `5 µL` A2, `10 µL` A3, `2.5 µL` A4, `15 µL` A6), mix 3 cycles at `50 µL` with a fresh tip per well, and record a 15 min 25 °C incubation prior to 458 nm [2Fe-2S] cluster-release readout.

Write an Opentrons OT-2 Python protocol that does this, and save it as **`/app/protocol.py`**.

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

## The protocol to implement

The task text above says what to do; these are the exact quantities, in order. Do them with the pipettes, in this order.

1. Transfer 70 µL of tris buffer ph74 from `tubes_1_5ml_1` (well A1) to `assay_plate` wells A1:A3, A5:A6.
2. Transfer 80 µL of tris buffer ph74 from `tubes_1_5ml_1` (well A1) to `assay_plate` wells A4.
3. Transfer 85 µL of tris buffer ph74 from `tubes_1_5ml_1` (well A1) to `assay_plate` wells B1.
4. Transfer 95 µL of tris buffer ph74 from `tubes_1_5ml_1` (well A1) to `assay_plate` wells B2.
5. Transfer 5 µL of nadph cofactor from `tubes_1_5ml_1` (well C1) to `assay_plate` wells A1:A6, B1:B2.
6. Transfer 10 µL of cisd1 2fe2s holoprotein from `tubes_1_5ml_1` (well B1) to `assay_plate` wells A1:A6, B1.
7. Transfer 7.5 µL of inhibitor 49i from `tubes_1_5ml_1` (well D1) to `assay_plate` wells A1.
8. Transfer 10 µL of inhibitor 49i from `tubes_1_5ml_1` (well D1) to `assay_plate` wells A2.
9. Transfer 5 µL of inhibitor 49i from `tubes_1_5ml_1` (well D1) to `assay_plate` wells A3.
10. Transfer 2.5 µL of inhibitor 49i from `tubes_1_5ml_1` (well D1) to `assay_plate` wells A4.
11. Transfer 15 µL of inhibitor 49i from `tubes_1_5ml_1` (well D1) to `assay_plate` wells A5.
12. Transfer 7.5 µL of erastin from `tubes_1_5ml_1` (well A2) to `assay_plate` wells A1.
13. Transfer 5 µL of erastin from `tubes_1_5ml_1` (well A2) to `assay_plate` wells A2.
14. Transfer 10 µL of erastin from `tubes_1_5ml_1` (well A2) to `assay_plate` wells A3.
15. Transfer 2.5 µL of erastin from `tubes_1_5ml_1` (well A2) to `assay_plate` wells A4.
16. Transfer 15 µL of erastin from `tubes_1_5ml_1` (well A2) to `assay_plate` wells A6.
17. Mix `assay_plate` wells A1:A6, B1:B2, 3 cycles at 50 µL.
18. (Not simulated, record with `protocol.comment`) Incubate assay_plate 15 min at 25 °C and record [2Fe-2S] cluster release kinetics at 458 nm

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
