# Human DPYD [4Fe-4S] VUS Reflex 5-FU Catabolism (340 nm NADPH) Assay

Assemble an 8-well (`100 µL/well`) clinical reflex `DPYD` `[4Fe-4S]` `5-fluorouracil -> DHFU` (`340 nm` `NADPH` oxidation) functional assay in `reflex_assay_plate` (`A1:A6` and blanks `B1:B2`) under NHS `DCB0129` fresh-tip enzyme isolation: dispense potassium phosphate pH 7.4 buffer (`65 µL` into `A1:A6`, `75 µL` into substrate-free blank `B1`, `80 µL` into enzyme-free blank `B2`), `10 µL` of `2 mM NADPH` into all 8 wells (`A1:A6`, `B1:B2`), `15 µL` of `200 nM` wild-type `DPYD` into `A1:A2` and `B1`, `15 µL` of `p.Tyr186Cys` (`rs115232898`) into `A3:A4`, `15 µL` of `p.Gln156Glu` (`SF4-1026` no-function control) into `A5`, and `15 µL` of `p.Met166Val` (`rs2297595` normal-function specificity control) into `A6` (leaving `B2` enzyme-free), initiate the reaction with `10 µL` of `500 µM` `5-fluorouracil` into `A1:A6` and `B2` (omitting `5-FU` in `B1`), mix 3 cycles at `50 µL` with a fresh tip per well, and record a `20 min` `37 °C` incubation for `340 nm` kinetic readout.

Write an Opentrons OT-2 Python protocol that does this, and save it as **`/app/protocol.py`**.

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

## The protocol to implement

The task text above says what to do; these are the exact quantities, in order. Do them with the pipettes, in this order.

1. Transfer 65 µL of kpo4 buffer ph74 from `tubes_1_5ml_1` (well A1) to `reflex_assay_plate` wells A1:A6.
2. Transfer 75 µL of kpo4 buffer ph74 from `tubes_1_5ml_1` (well A1) to `reflex_assay_plate` wells B1.
3. Transfer 80 µL of kpo4 buffer ph74 from `tubes_1_5ml_1` (well A1) to `reflex_assay_plate` wells B2.
4. Transfer 10 µL of nadph 2mm from `tubes_1_5ml_1` (well B1) to `reflex_assay_plate` wells A1:A6, B1:B2.
5. Transfer 15 µL of dpyd wt holo from `tubes_1_5ml_1` (well C1) to `reflex_assay_plate` wells A1:A2, B1.
6. Transfer 15 µL of dpyd y186c vus from `tubes_1_5ml_1` (well D1) to `reflex_assay_plate` wells A3:A4.
7. Transfer 15 µL of dpyd q156e nofunc from `tubes_1_5ml_1` (well A2) to `reflex_assay_plate` wells A5.
8. Transfer 15 µL of dpyd m166v normal from `tubes_1_5ml_1` (well B2) to `reflex_assay_plate` wells A6.
9. Transfer 10 µL of fluorouracil 500um from `tubes_1_5ml_1` (well C2) to `reflex_assay_plate` wells A1:A6, B2.
10. Mix `reflex_assay_plate` wells A1:A6, B1:B2, 3 cycles at 50 µL.
11. (Not simulated, record with `protocol.comment`) Incubate 20 min at 37 C and record 340 nm NADPH oxidation slope (% WT 5-FU -> DHFU activity)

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
