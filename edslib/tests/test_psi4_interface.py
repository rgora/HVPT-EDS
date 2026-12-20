# SPDX-License-Identifier: LGPL-3.0-or-later
# Copyright (C) 2026 Robert W. Gora
"""Psi4-style input: molecule with -- between monomers, psi4.energy('eds-...'), options and variables."""
import os

import psi4
import pytest

import edslib
from edslib.psi4_interface import variable_name

DATA = os.path.join(os.path.dirname(__file__), "data")
FAST = {"basis": "cc-pvdz", "scf_type": "df", "mp2_type": "df"}


def _fresh(options=FAST):
    psi4.core.clean()
    psi4.core.clean_options()
    psi4.core.clean_variables()
    psi4.set_memory("2 GB")
    psi4.set_options(options)
    return edslib.read_geometry(os.path.join(DATA, "water.psi4mol"))


@pytest.fixture(scope="module")
def water_mp2():
    mol = _fresh()
    r = edslib.EDSCalculation(mol).run(level="mp2")
    return mol, r


def test_read_geometry_fragments():
    mol = edslib.read_geometry(os.path.join(DATA, "oh_water.psi4mol"))
    d = edslib.Dimer.from_psi4(mol)
    assert (len(d.A.atoms), len(d.B.atoms)) == (3, 2)
    assert (d.A.charge, d.A.multiplicity, d.B.charge, d.B.multiplicity) == (0, 1, 0, 2)
    assert d.B.atoms[1][0] == "H" and d.B.atoms[1][2] == pytest.approx(-0.79, abs=1e-10)


def test_settings_from_psi4_options():
    mol = _fresh({**FAST, "mp2_os_scale": 1.0, "mp2_ss_scale": 0.5, "e_convergence": 1e-12})
    calc = edslib.EDSCalculation(mol)
    assert (calc.basis_name, calc.scf_type, calc.mp2_type, calc.reference) == ("cc-pvdz", "df", "df", "rhf")
    assert calc.scs_scales == (1.0, 0.5)
    assert calc.psi4_options["e_convergence"] == 1e-12          # tighter user setting kept
    assert calc.psi4_options["d_convergence"] <= 1e-10
    assert edslib.EDSCalculation(mol, mp2_type="conv").ints == "exact"


@pytest.mark.parametrize("method,key", [("eds-hf", "DE(HF)"), ("eds-mp2", "DE(MP2)"), ("eds-scs-mp2", "DE(MP2)SCS")])
def test_energy_methods(water_mp2, method, key):
    mol, ref = water_mp2
    psi4.set_options(FAST)
    e, wfn = psi4.energy(method, molecule=mol, return_wfn=True)
    assert e == pytest.approx(ref.components[key], abs=1e-10)
    assert psi4.variable("CURRENT ENERGY") == pytest.approx(e, abs=1e-14)
    assert psi4.variable("EDS ELST10 ENERGY") == pytest.approx(ref.components["E(EL,10)"], abs=1e-10)
    assert wfn.variable("EDS HF TOTAL ENERGY") == pytest.approx(ref.components["DE(HF)"], abs=1e-10)
    if method != "eds-hf":
        for comp in ("E(DS,20)OS", "E(EL,R,12)SCS", "DE(EX-DEL,2)SS", "DE(MP2)SCS"):
            assert psi4.variable(variable_name(comp)) == pytest.approx(ref.components[comp], abs=1e-10), comp


def test_variable_names():
    assert variable_name("E(DS,20)OS") == "EDS DISP20 OS ENERGY"
    assert variable_name("E(EL,R,12)") == "EDS ELST12 RESP ENERGY"
    assert variable_name("DE(EX-DEL,2)SCS") == "EDS EXCH-DEL2 SCS ENERGY"
    assert variable_name("DE(MP2)") == "EDS MP2 TOTAL ENERGY"
    assert variable_name("DE(MP2)SCS") == "EDS SCS-MP2 TOTAL ENERGY"


def test_run_with_camm_and_options_not_leaked():
    mol = _fresh()
    r = edslib.run(mol, level="hf", camm=True, reference="uhf", ri=True)
    assert r.reference == "uhf"
    assert psi4.variable("EDS HF PENETRATION ENERGY") == pytest.approx(r.camm["hf"]["penetration"], abs=1e-12)
    assert psi4.variable("EDS HF ELST MTP ENERGY") == pytest.approx(r.camm["hf"]["E_cum"][-1], abs=1e-12)
    assert (psi4.variable("EDS CAMM LMAX"), psi4.variable("EDS CAMM KMAX")) == (4.0, 4.0)
    # the UHF override of this calculation does not stay in the Psi4 options
    assert not psi4.core.has_global_option_changed("REFERENCE")
    assert edslib.EDSCalculation(mol).reference == "rhf"


def test_input_errors():
    _fresh()
    with pytest.raises(ValueError, match="two fragments"):
        psi4.energy("eds-hf", molecule=psi4.geometry("He 0 0 0\nHe 0 0 3"))
    oh = edslib.read_geometry(os.path.join(DATA, "oh_water.psi4mol"))
    with pytest.raises(ValueError, match="closed-shell"):
        edslib.EDSCalculation(oh, reference="rhf")
    assert edslib.EDSCalculation(oh).reference == "uhf"
    with pytest.raises(TypeError, match="disp_ints"):
        edslib.EDSCalculation(oh, disp_ints="df")
    with pytest.raises(ValueError, match="mp2_type"):
        edslib.EDSCalculation(oh, mp2_type="cd")
