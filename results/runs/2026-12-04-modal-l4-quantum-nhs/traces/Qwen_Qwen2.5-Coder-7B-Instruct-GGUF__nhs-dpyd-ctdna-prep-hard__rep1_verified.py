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
    p20 = protocol.load_instrument('p20_single_gen2', 'left', tip_racks=[protocol.load_labware('opentrons_96_tiprack_20ul', 10)])
    p300 = protocol.load_instrument('p300_single_gen2', 'right', tip_racks=[protocol.load_labware('opentrons_96_tiprack_300ul', 11)])

    # Step 1: Bead Binding
    for well in [f'{r}{c}' for r in 'ABC' for c in range(1, 9)]:
        p20.pick_up_tip()
        p20.aspirate(60, spri_beads_reservoir['A1'])
        p20.dispense(60, patient_pcr_plate[well])
        p20.mix(8, 20, patient_pcr_plate[well])
        p20.drop_tip()

    # Step 2: Binding & Magnetic Capture
    protocol.comment('Incubate at room temperature for 5 min to bind 120–180 bp DPYD/ctDNA amplicons, then engage the magnetic stand for 5 min until pellets clear.')
    protocol.delay(minutes=5)
    protocol.delay(minutes=5)

    # Step 3: Supernatant Removal
    for well in [f'{r}{c}' for r in 'ABC' for c in range(1, 9)]:
        p20.pick_up_tip()
        p20.aspirate(110, patient_pcr_plate[well])
        p20.dispense(110, liquid_waste['A1'])
        p20.drop_tip()

    # Step 4: Ethanol Wash 1
    for well in [f'{r}{c}' for r in 'ABC' for c in range(1, 9)]:
        p20.pick_up_tip()
        p20.aspirate(180, ethanol_80_reservoir['A1'])
        p20.dispense(180, patient_pcr_plate[well])
        p20.aspirate(180, patient_pcr_plate[well])
        p20.dispense(180, liquid_waste['A1'])
        p20.drop_tip()

    # Step 5: Ethanol Wash 2
    for well in [f'{r}{c}' for r in 'ABC' for c in range(1, 9)]:
        p20.pick_up_tip()
        p20.aspirate(180, ethanol_80_reservoir['A1'])
        p20.dispense(180, patient_pcr_plate[well])
        p20.aspirate(180, patient_pcr_plate[well])
        p20.dispense(180, liquid_waste['A1'])
        p20.drop_tip()

    # Step 6: Pellet Drying
    protocol.comment('Air-dry the bead pellets for 5 min at room temperature so residual ethanol evaporates without over-drying, then disengage the magnet.')
    protocol.delay(minutes=5)

    # Step 7: Elution & Final Recovery
    for well in [f'{r}{c}' for r in 'ABC' for c in range(1, 9)]:
        p20.pick_up_tip()
        p20.aspirate(40, te_elution_reservoir['A1'])
        p20.dispense(40, patient_pcr_plate[well])
        p20.mix(8, 20, patient_pcr_plate[well])
        protocol.delay(minutes=2)
        p20.pick_up_tip()
        p20.aspirate(35, patient_pcr_plate[well])
        p20.dispense(35, diagnostic_elution_plate[well])
        p20.drop_tip()

    # Reset tipracks
    p20.reset_tipracks()
    p300.reset_tipracks()
