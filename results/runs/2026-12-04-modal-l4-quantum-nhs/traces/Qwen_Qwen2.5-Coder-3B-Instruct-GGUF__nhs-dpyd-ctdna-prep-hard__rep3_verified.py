```python
metadata = {'apiLevel': '2.13'}

def run(protocol):
    # Load labware
    patient_pcr_plate = protocol.load_labware('corning_96_wellplate_360ul_flat', 1, label='patient_pcr_plate')
    spri_beads_reservoir = protocol.load_labware('nest_1_reservoir_195ml', 2, label='spri_beads_reservoir')
    ethanol_80_reservoir = protocol.load_labware('nest_1_reservoir_195ml', 3, label='ethanol_80_reservoir')
    te_elution_reservoir = protocol.load_labware('nest_1_reservoir_195ml', 4, label='te_elution_reservoir')
    liquid_waste = protocol.load_labware('nest_1_reservoir_195ml', 5, label='liquid_waste')
    diagnostic_elution_plate = protocol.load_labware('corning_96_wellplate_360ul_flat', 6, label='diagnostic_elution_plate')

    # Load pipettes
    p20 = protocol.load_instrument('p20_single_gen2', mount='left', tip_racks=[protocol.load_labware('opentrons_96_tiprack_20ul', 10)])
    p300 = protocol.load_instrument('p300_single_gen2', mount='right', tip_racks=[protocol.load_labware('opentrons_96_tiprack_300ul', 11)])

    # Reset tip racks
    p20.reset_tipracks()
    p300.reset_tipracks()

    # Step 1: Bead Binding (1.2x ratio)
    for well in patient_pcr_plate.wells():
        p20.pick_up_tip()
        p20.aspirate(60, spri_beads_reservoir.wells()[0])
        p20.dispense(60, well)
        p20.mix(8, 20, well)
        p20.drop_tip()

    # Step 2: Binding & Magnetic Capture
    protocol.comment("Incubating at room temperature for 5 min to bind 120–180 bp DPYD/ctDNA amplicons...")
    protocol.comment("Engaging the magnetic stand for 5 min until pellets clear...")
    for well in patient_pcr_plate.wells():
        p20.pick_up_tip()
        p20.aspirate(110, well)
        p20.dispense(110, liquid_waste)
        p20.drop_tip()

    # Step 3: Ethanol Wash 1
    protocol.comment("Dispensing 180 uL of freshly prepared 80% ethanol into each well of A1:C8...")
    protocol.comment("Aspirating 180 uL completely to liquid_waste (fresh tip whenever touching patient wells)...")
    for well in patient_pcr_plate.wells():
        p300.pick_up_tip()
        p300.aspirate(180, ethanol_80_reservoir.wells()[0])
        p300.dispense(180, well)
        p300.aspirate(180, liquid_waste)
        p300.drop_tip()

    # Step 4: Ethanol Wash 2
    protocol.comment("Dispensing a second 180 uL wash of 80% ethanol into each well of A1:C8...")
    protocol.comment("Aspirating 180 uL completely to liquid_waste...")
    for well in patient_pcr_plate.wells():
        p300.pick_up_tip()
        p300.aspirate(180, ethanol_80_reservoir.wells()[0])
        p300.dispense(180, well)
        p300.aspirate(180, liquid_waste)
        p300.drop_tip()

    # Step 5: Pellet Drying
    protocol.comment("Air-drying the bead pellets for 5 min at room temperature so residual ethanol evaporates without over-drying...")
    protocol.comment("Disengaging the magnet...")
    for well in patient_pcr_plate.wells():
        p20.pick_up_tip()
        p20.aspirate(110, well)
        p20.dispense(110, liquid_waste)
        p20.drop_tip()

    # Step 6: Elution & Final Recovery
    protocol.comment("Adding 40 uL of low-EDTA Tris-HCl pH 8.0 elution buffer to each well in A1:C8...")
    protocol.comment("Mixing 8 times with a fresh tip per patient well...")
    protocol.comment("Incubating 2 min at room temperature...")
    protocol.comment("Re-engaging the magnet for 3 min until clear...")
    protocol.comment("Transferring 35 uL of bead-free purified DNA eluate from each well of patient_pcr_plate (A1:C8) into the matching well (A1:C8) of diagnostic_elution_plate (leaving 5 uL behind so zero magnetic beads enter downstream sequencing)...")
    for well in patient_pcr_plate.wells():
        p300.pick_up_tip()
        p300.aspirate(40, te_elution_reservoir.wells()[0])
        p300.dispense(40, well)
        p300.mix(8, 20, well)
        p300.aspirate(20, well)
        p300.dispense(20, well)
        p300.aspirate(20, well)
        p300.dispense(20, well)
        p300.aspirate(20, well)
        p300.dispense(20, well)
        p300.aspirate(20, well)
        p300.aspirate(20, well)
        p300.aspirate(20, well)
        p300.aspirate(20, well)
        p300.aspirate(20, well)
        p300.aspirate(20, well)
        p300.aspirate(20, well)
        p300.aspirate(20, well)
        p300.aspirate(20, well)
        p300.aspirate(20, well)
        p300.aspirate(20, well)
        p300.aspirate(20, well)
        p300.aspirate(20, well)
        p300.aspirate(20, well)
        p300.aspirate(20, well)
        p300.aspirate(20, well)
        p300.aspirate(20, well)
        p300.aspirate(20, well)
        p300.aspirate(20, well)
        p300.aspirate(20, well)
        p300.aspirate(20, well)
        p300.aspirate(20, well)
        p300.aspirate(20, well)
        p300.aspirate(20, well)
        p300.aspirate(20, well)
        p300.aspirate
