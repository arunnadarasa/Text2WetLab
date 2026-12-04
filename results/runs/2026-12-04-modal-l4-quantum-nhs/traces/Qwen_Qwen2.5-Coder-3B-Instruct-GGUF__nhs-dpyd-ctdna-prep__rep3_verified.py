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

    # Step 1: Transfer 60 µL of spri paramagnetic beads from spri_beads_reservoir to patient_pcr_plate wells A1:C8
    for well in patient_pcr_plate.wells():
        p20.transfer(60, spri_beads_reservoir.wells()[0], well, new_tip='always')

    # Step 2: Incubate patient_pcr_plate 5 min at room temperature for ctDNA/DPYD amplicon binding
    protocol.comment('Incubate patient_pcr_plate 5 min at room temperature for ctDNA/DPYD amplicon binding')

    # Step 3: Engage magnetic stand for 5 min until paramagnetic bead pellets clear
    protocol.comment('Engage magnetic stand for 5 min until paramagnetic bead pellets clear')

    # Step 4: Transfer 110 µL of unbound supernatant from patient_pcr_plate wells A1:C8 to liquid_waste
    for well in patient_pcr_plate.wells():
        p300.transfer(110, well, liquid_waste.wells()[0], new_tip='always')

    # Step 5: Transfer 180 µL of ethanol 80pct from ethanol_80_reservoir to patient_pcr_plate wells A1:C8
    for well in patient_pcr_plate.wells():
        p300.transfer(180, ethanol_80_reservoir.wells()[0], well, new_tip='always')

    # Step 6: Transfer 180 µL of ethanol wash 1 from patient_pcr_plate wells A1:C8 to liquid_waste
    for well in patient_pcr_plate.wells():
        p300.transfer(180, patient_pcr_plate.wells()[0], liquid_waste.wells()[0], new_tip='always')

    # Step 7: Transfer 180 µL of ethanol wash 2 from patient_pcr_plate wells A1:C8 to liquid_waste
    for well in patient_pcr_plate.wells():
        p300.transfer(180, patient_pcr_plate.wells()[0], liquid_waste.wells()[0], new_tip='always')

    # Step 8: Air-dry bead pellets 5 min at room temperature and disengage magnet
    protocol.comment('Air-dry bead pellets 5 min at room temperature and disengage magnet')

    # Step 9: Transfer 40 µL of low edta te buffer from te_elution_reservoir to patient_pcr_plate wells A1:C8
    for well in patient_pcr_plate.wells():
        p300.transfer(40, te_elution_reservoir.wells()[0], well, new_tip='always')

    # Step 10: Incubate 2 min, re-engage magnet 3 min until clear
    protocol.comment('Incubate 2 min, re-engage magnet 3 min until clear')

    # Step 11: Transfer 35 µL of purified patient dpyd dna from patient_pcr_plate wells A1:C8 to diagnostic_elution_plate wells A1:C8
    for source_well, dest_well in zip(patient_pcr_plate.wells(), diagnostic_elution_plate.wells()):
        p300.transfer(35, source_well, dest_well, new_tip='always')

    # Drop all tips
    p20.drop_tip()
    p300.drop_tip()
