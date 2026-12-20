# SPDX-License-Identifier: LGPL-3.0-or-later
# Copyright (C) 2026 Robert W. Gora
"""Functional entry point kept for scripts: run_eds() = EDSCalculation(...).run(...)."""
from .calc import EDSCalculation
from .result import EDSResult, HARTREE2KCAL, camm_table  # noqa: F401
from .system import Dimer


def run_eds(dimer: Dimer, basis="aug-cc-pvdz", reference="auto", scf_type="pk",
            e_convergence=1e-10, d_convergence=1e-10, level="mp2", dispersion=True, disp_ints="auto",
            freeze_core=False, scs_scales=(6 / 5, 1 / 3), camm=False, df_memory=None,
            options=None):
    """Run the EDS decomposition (HF or HF + MP2, optionally CAMM electrostatics) for a dimer.

    See EDSCalculation for the options; disp_ints selects the three-index factors ('exact', 'df', 'auto')."""
    calc = EDSCalculation(dimer, basis=basis, reference=reference, scf_type=scf_type, ints=disp_ints,
                          e_convergence=e_convergence, d_convergence=d_convergence, scs_scales=scs_scales,
                          freeze_core=freeze_core, df_memory=df_memory, options=options)
    return calc.run(level=level, dispersion=dispersion, camm=camm)
