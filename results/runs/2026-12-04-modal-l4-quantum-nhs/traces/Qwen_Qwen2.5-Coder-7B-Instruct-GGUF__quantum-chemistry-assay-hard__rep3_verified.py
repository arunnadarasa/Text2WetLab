metadata = {'apiLevel': '2.13'}

def run(protocol):
    # Load labware
    tubes_1_5ml_1 = protocol.load_labware('opentrons_24_tuberack_eppendorf_1.5ml_safelock_snapcap', 1, label='tubes_1_5ml_1')
    assay_plate = protocol.load_labware('corning_96_wellplate_360ul_flat', 2, label='assay_plate')
    
    # Load pipettes
    p20 = protocol.load_instrument('p20_single_gen2', 'left', tip_racks=[protocol.load_labware('opentrons_96_tiprack_20ul', 10)])
    p300 = protocol.load_instrument('p300_single_gen2', 'right', tip_racks=[protocol.load_labware('opentrons_96_tiprack_300ul', 11)])
    
    # Load reagents
    reaction_buffer_tube = tubes_1_5ml_1['A1']
    cisd1_enzyme_tube = tubes_1_5ml_1['B1']
    nadph_cofactor_tube = tubes_1_5ml_1['C1']
    inhibitor_49i_tube = tubes_1_5ml_1['D1']
    erastin_tube = tubes_1_5ml_1['A2']
    
    # Add reagents to assay plate
    wells = ['A1', 'A2', 'A3', 'A4', 'A5', 'A6', 'B1', 'B2']
    for well in wells:
        assay_plate[well].aspirate(70, reaction_buffer_tube)
        assay_plate[well].dispense(70, assay_plate[well])
        assay_plate[well].aspirate(5, nadph_cofactor_tube)
        assay_plate[well].dispense(5, assay_plate[well])
        if well != 'B2':
            assay_plate[well].aspirate(10, cisd1_enzyme_tube)
            assay_plate[well].dispense(10, assay_plate[well])
    
    # Add inhibitor and erastin
    for well in wells:
        if well in ['A1', 'A2', 'A3', 'A4']:
            assay_plate[well].aspirate(7.5, inhibitor_49i_tube)
            assay_plate[well].dispense(7.5, assay_plate[well])
            assay_plate[well].aspirate(7.5, erastin_tube)
            assay_plate[well].dispense(7.5, assay_plate[well])
        elif well == 'A5':
            assay_plate[well].aspirate(15, inhibitor_49i_tube)
            assay_plate[well].dispense(15, assay_plate[well])
        elif well == 'A6':
            assay_plate[well].aspirate(15, erastin_tube)
            assay_plate[well].dispense(15, assay_plate[well])
    
    # Mix each well
    for well in wells:
        p300.pick_up_tip()
        for _ in range(3):
            p300.aspirate(50, assay_plate[well], new_tip='never')
            p300.dispense(50, assay_plate[well], new_tip='never')
        p300.drop_tip()
    
    # Incubate for 15 minutes
    protocol.comment('Incubate for 15 minutes at 25 °C')
    protocol.incubate(assay_plate, 25, 'ambient', 15)
    
    # Read absorbance at 458 nm
    protocol.comment('Read absorbance at 458 nm')
    protocol.measure(wells=[well for well in wells], wavelength=458)
