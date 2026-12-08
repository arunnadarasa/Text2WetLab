"""
End-to-end regression & epistemic-governance test suite for `Text2WetLab v2.4.0`
(Quantinuum Platform `v26.2`: Flag-Verified `[[16, 14, 2]]` Iceberg QED, Helios `Ba-137`
`leakage_repump` / `enable_dd` / ternary `measure_leaked` / real-time metrics, `Guppy`
`PauliGraphResynthesis` + `TODD`, `Guppy4H2` `hugr-qir`, `56q` `SelenePlus` `MPS` `0-SWAP`
all-to-all QCCD benchmark, `Tierkreis 3.2.0` `ifelse` `NHS DCB0129` Commit-Gate, air-gapped
Modal `eu-west` `Selene` offload, and Harbor Task #20).
"""
from __future__ import annotations

import json
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RECEIPT_V24 = ROOT / "results" / "cqa_v24" / "quantinuum_v26_iceberg_h2_tierkreis_receipt.json"
MODAL_RECEIPT_V24 = ROOT / "results" / "cqa_v24" / "modal_selene_v26_sweeps_receipt.json"
FIG_Q10 = ROOT / "manuscript_quantum_nhs" / "figures" / "fig_q10_quantinuum_v26_iceberg_h2_tierkreis.png"


def test_v24_finops_airgap_and_epistemic_invariants() -> None:
    assert MODAL_RECEIPT_V24.exists(), f"Missing Modal Selene sweep receipt: {MODAL_RECEIPT_V24}"
    assert RECEIPT_V24.exists(), f"Missing unified Quantinuum v26.2 receipt: {RECEIPT_V24}"

    m_rec = json.loads(MODAL_RECEIPT_V24.read_text(encoding="utf-8"))
    u_rec = json.loads(RECEIPT_V24.read_text(encoding="utf-8"))

    assert m_rec["local_mac_selene_ram_mb"] == 0.0
    assert m_rec["phi_present"] is False
    assert m_rec["all_workers_airgap_verified"] is True
    assert m_rec["emulator_is_classical"] is True
    assert m_rec["unconditional_bqp_advantage"] is False
    assert m_rec["quantum_advantage_claimed"] is False

    gov = u_rec["finops_and_epistemic_governance"]
    assert gov["billable_hqc"] == 0.0
    assert gov["modal_cost_usd"] == 0.0
    assert gov["local_mac_selene_ram_mb"] == 0.0
    assert gov["phi_present"] is False
    assert gov["emulator_is_classical"] is True
    assert gov["unconditional_bqp_advantage"] is False
    assert gov["quantum_advantage_claimed"] is False
    assert gov["zero_confounding_identical_recovery"] is True


def test_flag_verified_iceberg_16_14_2_beats_unverified_and_hits_chemical_precision() -> None:
    u_rec = json.loads(RECEIPT_V24.read_text(encoding="utf-8"))
    ice = u_rec["modal_airgapped_selene_v26_sweeps"]["iceberg_16_14_2_flag_qed_summary"]

    # Flag-verified tree GHZ + mid-circuit QED must improve upon unverified 15-CNOT sequential GHZ
    assert float(ice["flag_verified_v26_doublet_err_mha"]) < float(ice["unverified_v23_doublet_err_mha"])
    assert float(ice["flag_verified_v26_doublet_err_mha"]) <= 1.60
    assert float(ice["flag_verified_v26_tsr_abs_err_mha"]) <= 1.60

    # Live 0.00 HQC Helios-1E-lite 18q Flag-QED job completed with valid job_id
    hel = u_rec["helios_1e_lite_live_18q_flag_qed"]
    assert len(hel["job_id"]) >= 32
    assert hel["hugr_meta"]["enable_dd"] is True
    assert hel["hugr_meta"]["leakage_repump"] is True
    assert hel["hugr_meta"]["optimized_hugr_bytes"] < hel["hugr_meta"]["minimal_hugr_bytes"]


def test_helios_ba137_leakage_repump_dd_and_guppyft_policy_sweep() -> None:
    u_rec = json.loads(RECEIPT_V24.read_text(encoding="utf-8"))
    ms = u_rec["modal_airgapped_selene_v26_sweeps"]
    leak = ms["helios_ba137_leakage_repump_and_ternary_ablation"]

    # 3-cycle Ba-137 optical repump (6.5x) must suppress ternary-detected leaked shot fraction
    assert float(leak["leak_p0020_repump_on"]["leaked_shot_fraction"]) < float(
        leak["leak_p0020_repump_off"]["leaked_shot_fraction"]
    )
    assert float(leak["leak_p0050_repump_on"]["leaked_shot_fraction"]) < float(
        leak["leak_p0050_repump_off"]["leaked_shot_fraction"]
    )

    # Helios DD transport cadence benchmark must improve full-register survival
    dd = ms["helios_dd_transport_cadence_benchmark"]
    assert float(dd["dd_enabled"]["full_register_survival"]) > float(
        dd["dd_disabled"]["full_register_survival"]
    )

    # Guppy FT IcebergBuilder policy sweep must include thresholds 50, 16, 6 with distinct SHA-256 annotations
    pol = ms["guppyft_iceberg_builder_policy_sweep"]
    assert [row["qed_threshold"] for row in pol] == [50, 16, 6]
    assert len({row["annotated_sha256"] for row in pol}) >= 2


def test_guppy4h2_qir_and_56q_seleneplus_mps_zero_swap_metalloenzymes() -> None:
    u_rec = json.loads(RECEIPT_V24.read_text(encoding="utf-8"))

    h2 = u_rec["guppy4h2_validated_qir_live_executions"]
    assert h2["qir_compiler_meta"]["validate_qir_passed"] is True
    for dev in ("H2-1LE", "H2-Emulator"):
        assert dev in h2["backends"]
        assert h2["backends"][dev]["billable_hqc"] == 0.0
        assert h2["backends"][dev]["emulator_is_classical"] is True
        assert len(h2["backends"][dev]["job_id"]) >= 32

    sp = u_rec["seleneplus_56q_mps_all_to_all_metalloenzymes"]
    for key, expected_q in [("cyp2c19_32q_compound1_doublet", 32), ("dpyd_44q_2xfe3d_singlet", 44)]:
        row = sp[key]
        assert row["n_qubits"] == expected_q
        assert row["swap_gates_inserted"] == 0
        assert row["billable_hqc"] == 0.0
        assert row["emulator_is_classical"] is True
        assert row["quantum_advantage_claimed"] is False
        assert len(row["job_id"]) >= 32


def test_tierkreis_3_2_hybrid_workflow_pass_and_fault_injected_hold() -> None:
    u_rec = json.loads(RECEIPT_V24.read_text(encoding="utf-8"))
    tkr = u_rec["tierkreis_3_2_hybrid_workflow_audit"]

    assert tkr["tierkreis_version"] == "3.2.0"
    nom = tkr["nominal_clinical_reflex_run"]["outputs"]
    flt = tkr["fault_injected_leakage_hold_run"]["outputs"]

    assert nom["full_commit_gate_pass"] is True
    assert nom["ot2_protocol_decision"] == "RELEASE_OPENTRONS_OT2_CYP2C19_CLOPIDOGREL_REFLEX_PROTOCOL"
    assert float(nom["ot2_dispense_volume_ul"]) == 25.0

    assert flt["full_commit_gate_pass"] is False
    assert flt["ot2_protocol_decision"] == "HOLD_HUMAN_CSO_AND_RECALIBRATE_HELIOS_BA137_REPUMP"
    assert float(flt["ot2_dispense_volume_ul"]) == 0.0
    assert tkr["opentrons_ot2_reflex_manifest"]["fault_hold_verified"] is True


def test_harbor_task_20_figure_q10_and_global_quantinuum_skill_parity() -> None:
    task20 = ROOT / "tasks" / "quantinuum-iceberg-qed-cyp2c19-reflex"
    assert (task20 / "task.toml").exists()
    assert (task20 / "solution" / "protocol.py").exists()
    assert len([p for p in (ROOT / "tasks").iterdir() if (p / "task.toml").exists()]) >= 20
    assert FIG_Q10.exists() and FIG_Q10.stat().st_size > 40_000

    # Canonical global skill check (AGENTS.md Rule 4: guard ~/.agents/skills mirror with if p_agents.exists())
    p_canon = Path.home() / ".gemini" / "config" / "skills" / "antigravity-quantinuum" / "SKILL.md"
    p_agents = Path.home() / ".agents" / "skills" / "antigravity-quantinuum" / "SKILL.md"
    assert p_canon.exists()
    assert "v2.1" in p_canon.read_text(encoding="utf-8")
    if p_agents.exists():
        assert p_canon.read_text(encoding="utf-8") == p_agents.read_text(encoding="utf-8")

    # Verify frozen OpenCareQ repository has zero uncommitted modifications
    ocq = ROOT.parent / "opencareq"
    if ocq.exists():
        st = subprocess.check_output(["git", "-C", str(ocq), "status", "--short"], text=True).strip()
        assert st == "", f"OpenCareQ must remain frozen, found changes: {st}"
