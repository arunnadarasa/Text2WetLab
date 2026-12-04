# NHS GMS 24-Patient Pre-Treatment DPYD and ctDNA 1.2x SPRI Magnetic-Bead Purification

Purify 24 clinical pre-treatment `DPYD` (`*2A`, `HapB3`, `c.2846A>T`, `*13`) and `ctDNA` PCR reactions (`50 µL` each in wells `A1:C8` of `patient_pcr_plate`) using `1.2×` paramagnetic SPRI beads under NHS `DCB0129` cross-contamination isolation: add `60 µL` SPRI beads from `spri_beads_reservoir` to `A1:C8` and mix 8 times (fresh tip per patient well), incubate 5 min, engage magnet 5 min, remove `110 µL` supernatant to `liquid_waste`, perform two `180 µL` `80%` ethanol washes (`ethanol_80_reservoir` -> `patient_pcr_plate` `A1:C8` -> `180 µL` to `liquid_waste`), air-dry 5 min and disengage magnet, elute with `40 µL` `low_edta_te_buffer` from `te_elution_reservoir` into `A1:C8` (mix 8 times, fresh tip per well), incubate 2 min and engage magnet 3 min, then transfer `35 µL` bead-free eluate from `patient_pcr_plate` `A1:C8` into matching `A1:C8` wells of `diagnostic_elution_plate`.

Write an Opentrons OT-2 Python protocol that does this, and save it as **`/app/protocol.py`**.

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

## The protocol to implement

The task text above says what to do; these are the exact quantities, in order. Do them with the pipettes, in this order.

1. Transfer 60 µL of spri paramagnetic beads from `spri_beads_reservoir` (well A1) to `patient_pcr_plate` wells A1:C8. Mix 8 times after dispensing.
2. (Not simulated, record with `protocol.comment`) Incubate patient_pcr_plate 5 min at room temperature for ctDNA/DPYD amplicon binding
3. (Not simulated, record with `protocol.comment`) Engage magnetic stand for 5 min until paramagnetic bead pellets clear
4. Transfer 110 µL of unbound supernatant from `patient_pcr_plate` wells A1:C8 to `liquid_waste` (well A1).
5. Transfer 180 µL of ethanol 80pct from `ethanol_80_reservoir` (well A1) to `patient_pcr_plate` wells A1:C8.
6. Transfer 180 µL of ethanol wash 1 from `patient_pcr_plate` wells A1:C8 to `liquid_waste` (well A1).
7. Transfer 180 µL of ethanol 80pct from `ethanol_80_reservoir` (well A1) to `patient_pcr_plate` wells A1:C8.
8. Transfer 180 µL of ethanol wash 2 from `patient_pcr_plate` wells A1:C8 to `liquid_waste` (well A1).
9. (Not simulated, record with `protocol.comment`) Air-dry bead pellets 5 min at room temperature and disengage magnet
10. Transfer 40 µL of low edta te buffer from `te_elution_reservoir` (well A1) to `patient_pcr_plate` wells A1:C8. Mix 8 times after dispensing.
11. (Not simulated, record with `protocol.comment`) Incubate 2 min, re-engage magnet 3 min until clear
12. Transfer 35 µL of purified patient dpyd dna from `patient_pcr_plate` wells A1:C8 to `diagnostic_elution_plate` wells A1:C8.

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
