# SPDX-License-Identifier: LGPL-3.0-or-later
# Copyright (C) 2026 Robert W. Gora
"""HF-level EDS components against GAMESS EDS and Psi4 SAPT0/USAPT0."""
import os

import psi4
import pytest

import edslib

DATA = os.path.join(os.path.dirname(__file__), "data")


def eds(mol, level="mp2", dispersion=True, **settings):
    """EDS with explicit settings (basis aug-cc-pVDZ unless given)."""
    settings.setdefault("basis", "aug-cc-pvdz")
    return edslib.EDSCalculation(mol, **settings).run(level=level, dispersion=dispersion)

# GAMESS EDS 2.9.0 (GAMESS 15 JUL 2024 R2 P1), water dimer, aug-cc-pVDZ (spherical), DCBS, CONV=1D-10
GAMESS_WATER = {
    "DE(HL)": -0.00173998060699887,
    "E(EL,10)": -0.013853325667113836,
    "E(EX,HL)": 0.012113345060114966,
    "DE(DEL,HF)": -0.0038912179503824973,
    "DE(HF)": -0.005631198557381367,
}


def water():
    return edslib.read_geometry(os.path.join(DATA, "water.psi4mol"))


@pytest.mark.parametrize("reference", ["rhf", "uhf"])
def test_water_vs_gamess(reference):
    r = eds(water(), reference=reference, scf_type="pk", level="hf", dispersion=False)
    for key, ref in GAMESS_WATER.items():
        assert r.components[key] == pytest.approx(ref, abs=1e-8), key
    assert abs(r.details["E_AB_functional_error"]) < 1e-9


def test_water_df_close_to_exact():
    r = eds(water(), scf_type="df", level="hf", dispersion=False)
    for key, ref in GAMESS_WATER.items():
        assert r.components[key] == pytest.approx(ref, abs=5e-6), key


@pytest.mark.parametrize("name,reference", [("water.psi4mol", "rhf"), ("oh_water.psi4mol", "uhf")])
def test_elst10_vs_sapt0(name, reference):
    d = edslib.read_geometry(os.path.join(DATA, name))
    r = eds(d, reference=reference, scf_type="df", level="hf", dispersion=False)
    psi4.core.clean()
    mol = psi4.geometry(edslib.Dimer.from_psi4(d).psi4_string())
    psi4.set_options({"basis": "aug-cc-pvdz", "reference": reference, "scf_type": "df"})
    psi4.energy("sapt0", molecule=mol)
    assert r.components["E(EL,10)"] == pytest.approx(psi4.variable("SAPT ELST10,R ENERGY"), abs=1e-9)


# GAMESS EDS 2.9.0, OH(doublet)...H2O, aug-cc-pVDZ, UHF, exact integrals, CONV=1D-10.  GAMESS gives the HF
# partition and the total UMP2 correction for UHF; E(EL,R,12) and E(DS,20) are not available there.
GAMESS_OH_WATER_UHF = {
    "DE(HL)": 0.000557041679002168,
    "E(EL,10)": -0.0114818581979215,
    "E(EX,HL)": 0.0120388998769236,
    "DE(DEL,HF)": -0.00344323756769427,
    "DE(HF)": -0.00288619588869210,
}
GAMESS_OH_WATER_UMP2 = {"E(MP,2)": -0.00135820743325077, "DE(MP2)": -0.00424440332194287}


def test_oh_water_uhf_vs_gamess():
    d = edslib.read_geometry(os.path.join(DATA, "oh_water.psi4mol"))
    r = eds(d, reference="uhf", scf_type="pk", level="hf", dispersion=False)
    for key, ref in GAMESS_OH_WATER_UHF.items():
        assert r.components[key] == pytest.approx(ref, abs=1e-8), key


@pytest.mark.slow
def test_oh_water_ump2_vs_gamess():
    d = edslib.read_geometry(os.path.join(DATA, "oh_water.psi4mol"))
    r = eds(d, reference="uhf", scf_type="pk", mp2_type="conv")
    for key, ref in GAMESS_OH_WATER_UMP2.items():
        assert r.components[key] == pytest.approx(ref, abs=1e-8), key


# GAMESS EDS with SCS=.T. prints the spin-component-scaled dispersion (6/5 OS + 1/3 SS) as E(DS,20)
GAMESS_WATER_DS20_SCS = -0.0028441307563177006


@pytest.mark.slow
def test_water_disp20_vs_gamess_exact():
    r = eds(water(), scf_type="pk", level="hf", mp2_type="conv")
    assert r.components["E(DS,20)SCS"] == pytest.approx(GAMESS_WATER_DS20_SCS, abs=1e-8)
    assert r.components["E(DS,20)"] == pytest.approx(r.components["E(DS,20)OS"] + r.components["E(DS,20)SS"])


@pytest.mark.parametrize("name,reference", [("water.psi4mol", "rhf"), ("water.psi4mol", "uhf"), ("oh_water.psi4mol", "uhf")])
def test_disp20_vs_sapt0(name, reference):
    d = edslib.read_geometry(os.path.join(DATA, name))
    r = eds(d, reference=reference, scf_type="df", level="hf", mp2_type="df")
    psi4.core.clean()
    mol = psi4.geometry(edslib.Dimer.from_psi4(d).psi4_string())
    psi4.set_options({"basis": "aug-cc-pvdz", "reference": reference, "scf_type": "df"})
    psi4.energy("sapt0", molecule=mol)
    assert r.components["E(DS,20)"] == pytest.approx(psi4.variable("SAPT DISP20 ENERGY"), abs=1e-10)
