"""Quantum-to-WetLab ab initio QM/MM, Block2 DMRG, and zero-confounding QPU ablation suite."""
from .cisd1_qmmm_dmrg import compute_7p0o_x2c_ccpvdz_qmmm_and_dmrg_suite, parse_7p0o_pocket_and_mm_charges
from .heron_and_nexus_hardware import (
    build_slater_condon_submatrix,
    execute_live_heron_and_nexus_cisd1_campaign,
    shared_zero_oracle_sqd_recovery,
)

__all__ = [
    "build_slater_condon_submatrix",
    "compute_7p0o_x2c_ccpvdz_qmmm_and_dmrg_suite",
    "execute_live_heron_and_nexus_cisd1_campaign",
    "parse_7p0o_pocket_and_mm_charges",
    "shared_zero_oracle_sqd_recovery",
]
