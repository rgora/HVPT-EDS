# SPDX-License-Identifier: LGPL-3.0-or-later
# Copyright (C) 2026 Robert W. Gora
"""MP2-level EDS components: relaxed densities (finite field), Psi4 DF-MP2 energies, GAMESS EDS."""
import os

import numpy as np
import psi4
import pytest

import edslib
from edslib.mp2 import MP2, ao_factor

DATA = os.path.join(os.path.dirname(__file__), "data")


def eds(mol, level="mp2", dispersion=True, **settings):
    """EDS with explicit settings (basis aug-cc-pVDZ unless given)."""
    settings.setdefault("basis", "aug-cc-pvdz")
    return edslib.EDSCalculation(mol, **settings).run(level=level, dispersion=dispersion)

# GAMESS EDS 2.9.0, water dimer, aug-cc-pVDZ, all electrons, conventional integrals, SCS=.T. (printed values
# are SCS-scaled: 6/5 OS + 1/3 SS)
GAMESS_WATER_SCS = {
    "E(MP,2)SCS": -0.0005945521958288791,
    "E(EL,R,12)SCS": 0.00014509416154818988,
    "E(DS,20)SCS": -0.0028441307563177006,
    "DE(EX-DEL,2)SCS": 0.0021044843989406316,
    "DE(MP2)SCS": -0.006225750753210246,
}


def load(name):
    return edslib.read_geometry(os.path.join(DATA, name))


# GAMESS RI-EDS (EDS 2.9.0 with RI MP2, auxiliary basis ACCD = aug-cc-pVDZ-RI), same system, exact SCF, SCS=.T.
GAMESS_WATER_RI_SCS = {
    "E(MP,2)SCS": -0.000595055607900130,
    "E(EL,R,12)SCS": 0.000145612648020016,
    "E(DS,20)SCS": -0.00284375915652809,
    "DE(EX-DEL,2)SCS": 0.00210309090060795,
    "DE(MP2)SCS": -0.00622625416522465,
}


@pytest.mark.slow
@pytest.mark.parametrize("reference", ["rhf", "uhf"])
def test_water_mp2_vs_gamess(reference):
    r = eds(load("water.psi4mol"), reference=reference, scf_type="pk", mp2_type="conv")
    for key, ref in GAMESS_WATER_SCS.items():
        assert r.components[key] == pytest.approx(ref, abs=5e-9), key


def test_water_ri_mp2_vs_gamess_ri():
    """Exact SCF, RI (aug-cc-pVDZ-RI) for E(DS,20) and the MP2-level terms."""
    r = eds(load("water.psi4mol"), scf_type="pk", mp2_type="df")
    for key, ref in GAMESS_WATER_RI_SCS.items():
        assert r.components[key] == pytest.approx(ref, abs=RI_TOL), key


RI_TOL = 1e-8


def _monomer_mp2(mono, reference, field):
    psi4.core.clean()
    psi4.set_options({"basis": "aug-cc-pvdz", "scf_type": "pk", "reference": reference,
                      "e_convergence": 1e-12, "d_convergence": 1e-11, "perturb_h": field != 0,
                      "perturb_with": "dipole", "perturb_dipole": [0.0, 0.3 * field, field]})
    _, wfn = psi4.energy("scf", molecule=mono, return_wfn=True)
    aux = psi4.core.BasisSet.build(mono, "DF_BASIS_MP2", "", "RIFIT", "aug-cc-pvdz")
    return wfn, MP2(wfn, ao_factor(wfn.basisset(), "df", aux))


@pytest.mark.parametrize("name,reference", [("water.psi4mol", "rhf"), ("oh_water.psi4mol", "uhf")])
def test_relaxed_density_finite_field(name, reference):
    """Tr(D_relaxed mu) must equal dE2/dF for each spin component (monomer B in the dimer basis)."""
    _, _, mono = edslib.Dimer.from_psi4(load(name)).molecules()
    F = 1e-4
    Ep = _monomer_mp2(mono, reference, F)[1].energy()
    Em = _monomer_mp2(mono, reference, -F)[1].energy()
    wfn, mp = _monomer_mp2(mono, reference, 0.0)
    jk = psi4.core.JK.build(wfn.basisset(), jk_type="PK")
    jk.set_memory(int(2e8)); jk.initialize()
    _, parts = mp.relaxed_densities(jk)
    dip = [np.asarray(m) for m in psi4.core.MintsHelper(wfn.basisset()).ao_dipole()]
    op = 0.3 * dip[1] + dip[2]
    for p in ("OS", "SS"):
        analytic = np.vdot(parts[p]["alpha"] + parts[p]["beta"], op)
        assert analytic == pytest.approx((Ep[p] - Em[p]) / (2 * F), rel=2e-5), p


def test_ump2_energy_vs_psi4():
    d = load("oh_water.psi4mol")
    mol, _, _ = edslib.Dimer.from_psi4(d).molecules()
    psi4.set_options({"basis": "aug-cc-pvdz", "scf_type": "pk", "reference": "uhf", "mp2_type": "df",
                      "e_convergence": 1e-10, "d_convergence": 1e-10})
    _, wfn = psi4.energy("mp2", molecule=mol, return_wfn=True)
    aux = psi4.core.BasisSet.build(mol, "DF_BASIS_MP2", "", "RIFIT", "aug-cc-pvdz")
    e = MP2(wfn.reference_wavefunction() or wfn, ao_factor(wfn.basisset(), "df", aux)).energy()
    assert e["OS"] == pytest.approx(psi4.variable("MP2 OPPOSITE-SPIN CORRELATION ENERGY"), abs=1e-9)
    assert e["SS"] == pytest.approx(psi4.variable("MP2 SAME-SPIN CORRELATION ENERGY"), abs=1e-9)
