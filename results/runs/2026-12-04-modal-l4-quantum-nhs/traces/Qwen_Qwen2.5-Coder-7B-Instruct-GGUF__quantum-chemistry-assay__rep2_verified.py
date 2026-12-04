metadata = {'apiLevel': '2.13'}

def run(protocol):
    # Load labware
    tubes_1_5ml_1 = protocol.load_labware('opentrons_24_tuberack_eppendorf_1.5ml_safelock_snapcap', 1, label='tubes_1_5ml_1')
    assay_plate = protocol.load_labware('corning_96_wellplate_360ul_flat', 2, label='assay_plate')
    
    # Load pipettes
    p20 = protocol.load_instrument('p20_single_gen2', 'left', tip_racks=[protocol.load_labware('opentrons_96_tiprack_20ul', 10)])
    p300 = protocol.load_instrument('p300_single_gen2', 'right', tip_racks=[protocol.load_labware('opentrons_96_tiprack_300ul', 11)])
    
    # Transfer tris buffer ph74
    p20.transfer(70, tubes_1_5ml_1['A1'], [assay_plate[f'A{i}'] for i in range(1, 4)] + [assay_plate[f'A{i}'] for i in range(5, 7)], new_tip='always')
    p20.transfer(80, tubes_1_5ml_1['A1'], assay_plate['A4'], new_tip='always')
    p20.transfer(85, tubes_1_5ml_1['A1'], assay_plate['B1'], new_tip='always')
    p20.transfer(95, tubes_1_5ml_1['A1'], assay_plate['B2'], new_tip='always')
    
    # Transfer nadph cofactor
    p20.transfer(5, tubes_1_5ml_1['C1'], [assay_plate[f'A{i}'] for i in range(1, 7)] + [assay_plate['B1']], new_tip='always')
    
    # Transfer cisd1 2fe2s holoprotein
    p20.transfer(10, tubes_1_5ml_1['B1'], [assay_plate[f'A{i}'] for i in range(1, 7)] + [assay_plate['B1']], new_tip='always')
    
    # Transfer inhibitor 49i
    p20.transfer(7.5, tubes_1_5ml_1['D1'], assay_plate['A1'], new_tip='always')
    p20.transfer(10, tubes_1_5ml_1['D1'], assay_plate['A2'], new_tip='always')
    p20.transfer(5, tubes_1_5ml_1['D1'], assay_plate['A3'], new_tip='always')
    p20.transfer(2.5, tubes_1_5ml_1['D1'], assay_plate['A4'], new_tip='always')
    p20.transfer(15, tubes_1_5ml_1['D1'], assay_plate['A5'], new_tip='always')
    
    # Transfer erastin
    p20.transfer(7.5, tubes_1_5ml_1['A2'], assay_plate['A1'], new_tip='always')
    p20.transfer(5, tubes_1_5ml_1['A2'], assay_plate['A2'], new_tip='always')
    p20.transfer(10, tubes_1_5ml_1['A2'], assay_plate['A3'], new_tip='always')
    p20.transfer(2.5, tubes_1_5ml_1['A2'], assay_plate['A4'], new_tip='always')
    p20.transfer(15, tubes_1_5ml_1['A2'], assay_plate['A6'], new_tip='always')
    
    # Mix wells
    for well in assay_plate.wells():
        p20.pick_up_tip()
        p20.aspirate(50, well)
        p20.dispense(50, well)
        p20.dispense(50, well)
        p20.dispense(50, well)
        p20.drop_tip()
    
    # Incubate
    protocol.comment('Incubate assay_plate 15 min at 25 °C and record [2Fe-2S] cluster release kinetics at 458 nm')
