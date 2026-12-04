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
    wells = [f'A{c}' for c in range(1, 7)] + ['B1', 'B2']
    for well in wells:
        protocol.transfer(5, nadph_cofactor_tube, assay_plate[well], new_tip='always')
        if well in ['A1', 'A2', 'A3', 'A4', 'A5', 'A6']:
            protocol.transfer(10, cisd1_enzyme_tube, assay_plate[well], new_tip='always')
    
    # Add buffer and ligands
    for well in wells:
        protocol.transfer(70, reaction_buffer_tube, assay_plate[well], new_tip='always')
        if well in ['A1', 'A2', 'A3', 'A4', 'A5', 'A6']:
            protocol.transfer(5, nadph_cofactor_tube, assay_plate[well], new_tip='always')
            protocol.transfer(10, cisd1_enzyme_tube, assay_plate[well], new_tip='always')
            if well == 'A1':
                protocol.transfer(7.5, inhibitor_49i_tube, assay_plate[well], new_tip='always')
                protocol.transfer(7.5, erastin_tube, assay_plate[well], new_tip='always')
            elif well == 'A2':
                protocol.transfer(10, inhibitor_49i_tube, assay_plate[well], new_tip='always')
                protocol.transfer(5, erastin_tube, assay_plate[well], new_tip='always')
            elif well == 'A3':
                protocol.transfer(5, inhibitor_49i_tube, assay_plate[well], new_tip='always')
                protocol.transfer(10, erastin_tube, assay_plate[well], new_tip='always')
            elif well == 'A4':
                protocol.transfer(2.5, inhibitor_49i_tube, assay_plate[well], new_tip='always')
                protocol.transfer(2.5, erastin_tube, assay_plate[well], new_tip='always')
            elif well == 'A5':
                protocol.transfer(15, inhibitor_49i_tube, assay_plate[well], new_tip='always')
            elif well == 'A6':
                protocol.transfer(15, erastin_tube, assay_plate[well], new_tip='always')
    
    # Mix each well
    for well in wells:
        p300.pick_up_tip()
        for _ in range(3):
            p300.aspirate(50, assay_plate[well])
            p300.dispense(50, assay_plate[well])
        p300.drop_tip()
    
    # Incubate
    protocol.comment('Incubate for 15 minutes at 25 °C')
    protocol.incubate(assay_plate, 25, 'ambient', 15)
    
    # Read absorbance
    protocol.comment('Read absorbance at 458 nm')
    protocol.measure(wells=[assay_plate[well] for well in wells], wavelength=458)
