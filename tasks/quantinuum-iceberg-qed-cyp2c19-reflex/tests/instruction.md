# Quantinuum [[16, 14, 2]] Flag-QED & Tierkreis-Gated CYP2C19 Compound I Multi-Ancestry Reflex Assay

Execute the `Tierkreis 3.2` `HAZ-CQ-001` Commit-Gated 8-well (`100 µL` reaction -> `150 µL` quenched) Quantinuum `[[16, 14, 2]]` Flag-QED `CYP2C19` Heme Compound I multi-ancestry stroke/TIA reflex assay in `iceberg_qed_reflex_plate` (`A1:A6` and blanks `B1:B2`) under NHS `DCB0129` fresh-tip isolation: dispense `100 mM` potassium phosphate/`MgCl2` pH 7.4 buffer (`50 µL` into `A1:A6`, `60 µL` into substrate-free blank `B1`, `65 µL` into microsome-free blank `B2`), `15 µL` of wild-type `CYP2C19*1` supersomes into `A1:A2` and `B1`, `15 µL` of `CYP2C19*9` `p.Arg144His` (`rs17884712`) into `A3:A4`, `15 µL` of `CYP2C19*16` `p.Arg442Cys` (`rs192154563` proximal-`Cys435` pocket VUS) into `A5`, and `15 µL` of `CYP2C19*5` `p.Arg433Trp` (`rs56337013` no-function control) into `A6` (leaving `B2` microsome-free), add `10 µL` of `100 µM` `clopidogrel` into `A1:A6` and `B2` (omitting `clopidogrel` in `B1`), record the `Tierkreis 3.2` `HAZ-CQ-001` Commit-Gate `PASS` check (`Ba-137` ternary `measure_leaked <= 2.5%`, `[[16, 14, 2]]` Flag-QED TSR error `<= 1.60 mHa`) via `protocol.comment(...)`, dispense the `25 µL` `Tierkreis`-approved `NADPH` regenerating mix into all 8 wells (`A1:A6`, `B1:B2`), mix 4 cycles at `50 µL` (fresh tip per well), record a `30 min` `37 °C` incubation, then quench all 8 wells (`A1:A6`, `B1:B2`) with `50 µL` ice-cold acetonitrile + `100 nM` `clopidogrel-d4` and mix 5 cycles at `75 µL` (fresh tip per well).

Write an Opentrons OT-2 Python protocol that does this, and save it as **`/app/protocol.py`**.

## The robot is set up like this (fixed)

The operator has loaded the deck as below. Load **each labware with its label**, exactly as listed:

```python
protocol.load_labware('<load name>', <slot>, label='<label>')
```

| Slot | Labware (load name) | Label |
|---|---|---|
| 1 | `opentrons_24_tuberack_eppendorf_1.5ml_safelock_snapcap` | `tubes_1_5ml_1` |
| 2 | `corning_96_wellplate_360ul_flat` | `iceberg_qed_reflex_plate` |

Tubes sit in the racks like this:

| Tube | Rack label | Well |
|---|---|---|
| kpo4_mgcl2_buffer_tube | `tubes_1_5ml_1` | A1 |
| wt_cyp2c19_supersomes_tube | `tubes_1_5ml_1` | B1 |
| r144h_cyp2c19_vus_tube | `tubes_1_5ml_1` | C1 |
| r442c_cyp2c19_heme_vus_tube | `tubes_1_5ml_1` | D1 |
| r433w_cyp2c19_nofunc_tube | `tubes_1_5ml_1` | A2 |
| clopidogrel_100um_tube | `tubes_1_5ml_1` | B2 |
| nadph_tierkreis_gated_tube | `tubes_1_5ml_1` | C2 |
| acn_d4_quench_tube | `tubes_1_5ml_1` | D2 |

Pipettes: `p20_single_gen2` on the **left** (tips `opentrons_96_tiprack_20ul`, slot 10) and `p300_single_gen2` on the
**right** (tips `opentrons_96_tiprack_300ul`, slot 11). Use the one that suits each volume (20 µL pipette: 1–20 µL;
300 µL pipette: 20–300 µL). Tips are unlimited: call `pipette.reset_tipracks()` when you have used a rack.

## What is in the labware at the start

- `tubes_1_5ml_1` well A1: kpo4 mgcl2 ph74, 1200 µL each.
- `tubes_1_5ml_1` well B1: cyp2c19 wt supersomes, 200 µL each.
- `tubes_1_5ml_1` well C1: cyp2c19 r144h vus, 200 µL each.
- `tubes_1_5ml_1` well D1: cyp2c19 r442c heme vus, 200 µL each.
- `tubes_1_5ml_1` well A2: cyp2c19 r433w nofunc, 200 µL each.
- `tubes_1_5ml_1` well B2: clopidogrel 100um, 300 µL each.
- `tubes_1_5ml_1` well C2: nadph regenerating mix, 400 µL each.
- `tubes_1_5ml_1` well D2: acn clopidogrel d4 quench, 800 µL each.
- `iceberg_qed_reflex_plate`: empty at the start (96-well polypropylene Tierkreis-gated microsomal LC-MS/MS reflex plate).

## The protocol to implement

The task text above says what to do; these are the exact quantities, in order. Do them with the pipettes, in this order.

1. Transfer 50 µL of kpo4 mgcl2 ph74 from `tubes_1_5ml_1` (well A1) to `iceberg_qed_reflex_plate` wells A1:A6.
2. Transfer 60 µL of kpo4 mgcl2 ph74 from `tubes_1_5ml_1` (well A1) to `iceberg_qed_reflex_plate` wells B1.
3. Transfer 65 µL of kpo4 mgcl2 ph74 from `tubes_1_5ml_1` (well A1) to `iceberg_qed_reflex_plate` wells B2.
4. Transfer 15 µL of cyp2c19 wt supersomes from `tubes_1_5ml_1` (well B1) to `iceberg_qed_reflex_plate` wells A1:A2, B1.
5. Transfer 15 µL of cyp2c19 r144h vus from `tubes_1_5ml_1` (well C1) to `iceberg_qed_reflex_plate` wells A3:A4.
6. Transfer 15 µL of cyp2c19 r442c heme vus from `tubes_1_5ml_1` (well D1) to `iceberg_qed_reflex_plate` wells A5.
7. Transfer 15 µL of cyp2c19 r433w nofunc from `tubes_1_5ml_1` (well A2) to `iceberg_qed_reflex_plate` wells A6.
8. Transfer 10 µL of clopidogrel 100um from `tubes_1_5ml_1` (well B2) to `iceberg_qed_reflex_plate` wells A1:A6, B2.
9. (Not simulated, record with `protocol.comment`) Verify Tierkreis 3.2 HAZ-CQ-001 Commit-Gate PASS (Helios Ba-137 ternary measure_leaked <= 2.5%, [[16,14,2]] Flag-QED TSR error <= 1.60 mHa) before releasing 25 uL NADPH initiation
10. Transfer 25 µL of nadph regenerating mix from `tubes_1_5ml_1` (well C2) to `iceberg_qed_reflex_plate` wells A1:A6, B1:B2.
11. Mix `iceberg_qed_reflex_plate` wells A1:A6, B1:B2, 4 cycles at 50 µL.
12. (Not simulated, record with `protocol.comment`) Incubate 30 min at 37 C for Compound I [Fe(IV)=O] clopidogrel -> 2-oxo-clopidogrel oxidation
13. Transfer 50 µL of acn clopidogrel d4 quench from `tubes_1_5ml_1` (well D2) to `iceberg_qed_reflex_plate` wells A1:A6, B1:B2.
14. Mix `iceberg_qed_reflex_plate` wells A1:A6, B1:B2, 5 cycles at 75 µL.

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
