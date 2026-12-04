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
    protocol.comment('Incubating at room temperature for 5 min to bind 120–180 bp DPYD/ctDNA amplicons, then engaging the magnetic stand for 5 min until pellets clear.')
    protocol.delay(5, 'min')
    p300.disengage_magnet()
    protocol.comment('Engaging the magnetic stand for 5 min until pellets clear.')
    protocol.delay(5, 'min')
    p300.engage_magnet()

    # Step 3: Supernatant Removal
    protocol.comment('Aspirating 110 uL of cleared supernatant from each well in A1:C8 to liquid_waste using a fresh tip per patient well.')
    for well in patient_pcr_plate.wells():
        p20.pick_up_tip()
        p20.aspirate(110, well)
        p20.dispense(110, liquid_waste)
        p20.drop_tip()

    # Step 4: Ethanol Wash 1
    protocol.comment('Dispensing 180 uL of freshly prepared 80% ethanol into each well of A1:C8, then aspirating 180 uL completely to liquid_waste (fresh tip whenever touching patient wells).')
    for well in patient_pcr_plate.wells():
        p300.pick_up_tip()
        p300.aspirate(180, ethanol_80_reservoir.wells()[0])
        p300.dispense(180, well)
        p300.dispense(180, liquid_waste)
        p300.drop_tip()

    # Step 5: Ethanol Wash 2
    protocol.comment('Dispensing a second 180 uL wash of 80% ethanol into each well of A1:C8, then aspirating 180 uL completely to liquid_waste.')
    for well in patient_pcr_plate.wells():
        p300.pick_up_tip()
        p300.aspirate(180, ethanol_80_reservoir.wells()[0])
        p300.dispense(180, well)
        p300.dispense(180, liquid_waste)
        p300.drop_tip()

    # Step 6: Pellet Drying
    protocol.comment('Air-drying the bead pellets for 5 min at room temperature so residual ethanol evaporates without over-drying, then disengage the magnet.')
    protocol.delay(5, 'min')
    p300.disengage_magnet()

    # Step 7: Elution & Final Recovery
    protocol.comment('Adding 40 uL of low-EDTA Tris-HCl pH 8.0 elution buffer to each well in A1:C8 and mixing 8 times with a fresh tip per patient well.')
    for well in patient_pcr_plate.wells():
        p20.pick_up_tip()
        p20.aspirate(40, te_elution_reservoir.wells()[0])
        p20.dispense(40, well)
        p20.mix(8, 20, well)
        p20.drop_tip()

    protocol.comment('Incubating 2 min at room temperature, re-engage the magnet for 3 min until clear, and transfer 35 uL of bead-free purified DNA eluate from each well of patient_pcr_plate (A1:C8) into the matching well (A1:C8) of diagnostic_elution_plate (leaving 5 uL behind so zero magnetic beads enter downstream sequencing.')
    protocol.delay(2, 'min')
    p300.disengage_magnet()
    protocol.comment('Re-engage the magnet for 3 min until clear.')
    protocol.delay(3, 'min')
    p300.engage_magnet()
    for well in patient_pcr_plate.wells():
        p300.aspirate(35, well)
        p300.dispense(35, diagnostic_elution_plate.wells()[well.row()])
        p300.drop_tip()

    # End with all tips dropped
    p20.drop_tip()
    p300.drop_tip()
