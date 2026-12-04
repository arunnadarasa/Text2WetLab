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

    # Transfer 60 µL of spri paramagnetic beads from spri_beads_reservoir to patient_pcr_plate wells A1:C8
    for well in [f'A{c}' for c in range(1, 7)]:
        p20.pick_up_tip()
        p20.transfer(60, spri_beads_reservoir['A1'], patient_pcr_plate[well], new_tip='never')
        p20.mix(8, 60, patient_pcr_plate[well])
        p20.drop_tip()

    # Incubate patient_pcr_plate 5 min at room temperature for ctDNA/DPYD amplicon binding
    protocol.comment('Incubate patient_pcr_plate 5 min at room temperature for ctDNA/DPYD amplicon binding')

    # Engage magnetic stand for 5 min until paramagnetic bead pellets clear
    protocol.comment('Engage magnetic stand for 5 min until paramagnetic bead pellets clear')

    # Transfer 110 µL of unbound supernatant from patient_pcr_plate wells A1:C8 to liquid_waste
    for well in [f'A{c}' for c in range(1, 7)]:
        p20.pick_up_tip()
        p20.transfer(110, patient_pcr_plate[well], liquid_waste['A1'], new_tip='never')
        p20.drop_tip()

    # Transfer 180 µL of ethanol 80pct from ethanol_80_reservoir to patient_pcr_plate wells A1:C8
    for well in [f'A{c}' for c in range(1, 7)]:
        p20.pick_up_tip()
        p20.transfer(180, ethanol_80_reservoir['A1'], patient_pcr_plate[well], new_tip='never')
        p20.drop_tip()

    # Transfer 180 µL of ethanol wash 1 from patient_pcr_plate wells A1:C8 to liquid_waste
    for well in [f'A{c}' for c in range(1, 7)]:
        p20.pick_up_tip()
        p20.transfer(180, patient_pcr_plate[well], liquid_waste['A1'], new_tip='never')
        p20.drop_tip()

    # Transfer 180 µL of ethanol 80pct from ethanol_80_reservoir to patient_pcr_plate wells A1:C8
    for well in [f'A{c}' for c in range(1, 7)]:
        p20.pick_up_tip()
        p20.transfer(180, ethanol_80_reservoir['A1'], patient_pcr_plate[well], new_tip='never')
        p20.drop_tip()

    # Transfer 180 µL of ethanol wash 2 from patient_pcr_plate wells A1:C8 to liquid_waste
    for well in [f'A{c}' for c in range(1, 7)]:
        p20.pick_up_tip()
        p20.transfer(180, patient_pcr_plate[well], liquid_waste['A1'], new_tip='never')
        p20.drop_tip()

    # Air-dry bead pellets 5 min at room temperature and disengage magnet
    protocol.comment('Air-dry bead pellets 5 min at room temperature and disengage magnet')

    # Transfer 40 µL of low edta te buffer from te_elution_reservoir to patient_pcr_plate wells A1:C8
    for well in [f'A{c}' for c in range(1, 7)]:
        p20.pick_up_tip()
        p20.transfer(40, te_elution_reservoir['A1'], patient_pcr_plate[well], new_tip='never')
        p20.mix(8, 40, patient_pcr_plate[well])
        p20.drop_tip()

    # Incubate 2 min, re-engage magnet 3 min until clear
    protocol.comment('Incubate 2 min, re-engage magnet 3 min until clear')

    # Transfer 35 µL of purified patient dpyd dna from patient_pcr_plate wells A1:C8 to diagnostic_elution_plate wells A1:C8
    for well in [f'A{c}' for c in range(1, 7)]:
        p20.pick_up_tip()
        p20.transfer(35, patient_pcr_plate[well], diagnostic_elution_plate[well], new_tip='never')
        p20.drop_tip()
