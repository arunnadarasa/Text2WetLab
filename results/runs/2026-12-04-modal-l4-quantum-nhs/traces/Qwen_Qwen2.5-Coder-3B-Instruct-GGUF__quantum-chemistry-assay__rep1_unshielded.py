metadata = {'apiLevel': '2.13'}

def run(protocol):
    # Load labware
    tubes_1_5ml_1 = protocol.load_labware('opentrons_24_tuberack_eppendorf_1.5ml_safelock_snapcap', 1, label='tubes_1_5ml_1')
    assay_plate = protocol.load_labware('corning_96_wellplate_360ul_flat', 2, label='assay_plate')
    
    # Load pipettes
    p20 = protocol.load_instrument('p20_single_gen2', mount='left', tip_racks=[protocol.load_labware('opentrons_96_tiprack_20ul', 10)])
    p300 = protocol.load_instrument('p300_single_gen2', mount='right', tip_racks=[protocol.load_labware('opentrons_96_tiprack_300ul', 11)])
    
    # Reset tip racks
    p20.reset_tipracks()
    p300.reset_tipracks()
    
    # Transfer tris buffer
    tris_buffer = tubes_1_5ml_1['A1']
    for well in ['A1', 'A2', 'A3', 'A4', 'A5', 'A6']:
        p20.transfer(70, tris_buffer, assay_plate[well], new_tip='always')
    
    # Transfer nadph cofactor
    nadph_cofactor = tubes_1_5ml_1['C1']
    for well in ['A1', 'A2', 'A3', 'A4', 'A5', 'A6', 'B1']:
        p20.transfer(5, nadph_cofactor, assay_plate[well], new_tip='always')
    
    # Transfer cisd1 holoprotein
    cisd1_enzyme = tubes_1_5ml_1['B1']
    for well in ['A1', 'A2', 'A3', 'A4', 'A5', 'A6', 'B1']:
        p20.transfer(10, cisd1_enzyme, assay_plate[well], new_tip='always')
    
    # Transfer inhibitor 49i
    inhibitor_49i = tubes_1_5ml_1['D1']
    for well in ['A1', 'A2', 'A3', 'A4', 'A5']:
        p20.transfer(7.5, inhibitor_49i, assay_plate[well], new_tip='always')
    for well in ['A2']:
        p20.transfer(10, inhibitor_49i, assay_plate[well], new_tip='always')
    for well in ['A3']:
        p20.transfer(5, inhibitor_49i, assay_plate[well], new_tip='always')
    for well in ['A4']:
        p20.transfer(2.5, inhibitor_49i, assay_plate[well], new_tip='always')
    for well in ['A5']:
        p20.transfer(15, inhibitor_49i, assay_plate[well], new_tip='always')
    
    # Transfer erastin
    erastin = tubes_1_5ml_1['A2']
    for well in ['A1', 'A2', 'A3', 'A4', 'A6']:
        p20.transfer(7.5, erastin, assay_plate[well], new_tip='always')
    for well in ['A2']:
        p20.transfer(5, erastin, assay_plate[well], new_tip='always')
    for well in ['A3']:
        p20.transfer(10, erastin, assay_plate[well], new_tip='always')
    for well in ['A4']:
        p20.transfer(2.5, erastin, assay_plate[well], new_tip='always')
    for well in ['A6']:
        p20.transfer(15, erastin, assay_plate[well], new_tip='always')
    
    # Mix
    for well in ['A1', 'A2', 'A3', 'A4', 'A5', 'A6', 'B1']:
        p300.mix(3, 50, assay_plate[well], new_tip='always')
    
    # Incubate
    protocol.comment('Incubate assay_plate 15 min at 25 °C and record [2Fe-2S] cluster release kinetics at 458 nm')
