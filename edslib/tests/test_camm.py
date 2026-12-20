# SPDX-License-Identifier: LGPL-3.0-or-later
# Copyright (C) 2026 Robert W. Gora
"""CAMM multipole electrostatics, exact electrostatics and penetration (monomer basis)."""
import json
import os

import numpy as np
import psi4
import pytest

import edslib
from edslib.camm import MultipoleElectrostatics, resolve_truncation
from edslib.sites import all_indices, inverse_r_derivatives

DATA = os.path.join(os.path.dirname(__file__), "data")
REF = json.load(open(os.path.join(DATA, "water_camm_reference.json")))


def test_inverse_r_derivatives_finite_difference():
    R = np.array([0.7, -1.1, 1.9])
    T = inverse_r_derivatives(R, 5)
    h = 1e-4
    for m in all_indices(4):
        for ax in range(3):
            e = np.zeros(3); e[ax] = h
            up = list(m); up[ax] += 1
            fd = (inverse_r_derivatives(R + e, 4)[m] - inverse_r_derivatives(R - e, 4)[m]) / (2 * h)
            assert T[tuple(up)] == pytest.approx(fd, rel=1e-6, abs=1e-9)


def _dimer(shift=0.0, basis="aug-cc-pvdz", scf_type="pk"):
    """Water dimer of tests/data/water.psi4mol with monomer B moved by `shift` Angstrom along O...O."""
    d = edslib.Dimer.from_psi4(edslib.read_geometry(os.path.join(DATA, "water.psi4mol")))
    oA, oB = np.array(d.A.atoms[0][1:]), np.array(d.B.atoms[0][1:])
    u = (oB - oA) / np.linalg.norm(oB - oA)
    d.B.atoms = [(s, *(np.array(xyz) + shift * u)) for s, *xyz in d.B.atoms]
    psi4.core.clean()
    psi4.set_options({"basis": basis, "scf_type": scf_type, "e_convergence": 1e-10, "d_convergence": 1e-10})
    mol = psi4.geometry(d.psi4_string())
    _, wfn = psi4.energy("scf", molecule=mol, return_wfn=True)
    return mol, wfn


@pytest.fixture(scope="module")
def water():
    psi4.set_memory("2 GB")
    mol, wfn = _dimer()
    me = MultipoleElectrostatics(mol, wfn, "aug-cc-pvdz", ints="exact")
    return me, me.compute(("hf", "mp2", "scs-mp2"))


def test_water_hf_vs_reference(water):
    _, r = water
    assert r["hf"]["E_L"] == pytest.approx(REF["hf"]["E_L"], abs=1e-8)
    assert r["hf"]["exact"] == pytest.approx(REF["hf"]["exact"], abs=1e-8)
    assert r["hf"]["penetration"] == pytest.approx(REF["hf"]["penetration"], abs=1e-8)
    assert r["hf"]["basis"] == "MCBS"


def test_water_mp2_vs_reference(water):
    """The reference used DF-MP2 densities on a DF-SCF reference; here exact SCF and exact MP2 integrals."""
    _, r = water
    assert r["mp2"]["E_L"] == pytest.approx(REF["mp2"]["E_L"], abs=1e-5)
    assert r["mp2"]["exact"] == pytest.approx(REF["mp2"]["exact"], abs=1e-5)


def test_scs_density_is_linear_in_the_scales(water):
    """CAMM of the SCS-MP2 density = HF CAMM + c_OS M(dD_OS) + c_SS M(dD_SS); (1, 1) reproduces MP2."""
    me, r = water
    cos, css = me.scs_scales
    for mon, sites in ((me.monA, me.sitesA), (me.monB, me.sitesB)):
        M = {k: sites.multipoles(D, nuclear=False).M for k, D in mon.dD.items()}
        expect = sites.multipoles(mon.D_hf).M + cos * M["OS"] + css * M["SS"]
        assert np.abs(sites.multipoles(mon.density("scs-mp2", me.scs_scales)).M - expect).max() < 1e-12
    me.scs_scales = (1.0, 1.0)
    r11 = me.compute(("scs-mp2",))
    me.scs_scales = (6 / 5, 1 / 3)
    assert r11["scs-mp2"]["exact"] == pytest.approx(r["mp2"]["exact"], abs=1e-12)
    assert r11["scs-mp2"]["E_L"] == pytest.approx(r["mp2"]["E_L"], abs=1e-12)


def test_resolve_truncation():
    assert resolve_truncation() == (4, 4)                  # complete series up to R^-5
    assert resolve_truncation(lmax=6) == (6, 6)            # complete series up to R^-7
    assert resolve_truncation(kmax=4) == (8, 4)            # all interactions of moments up to hexadecapoles
    assert resolve_truncation(lmax=6, kmax=4) == (6, 4)
    with pytest.raises(ValueError):
        resolve_truncation(lmax=9, kmax=4)
    with pytest.raises(ValueError):
        resolve_truncation(kmax=-1)


def test_truncation_modes(water):
    """Lower orders do not depend on the truncation; kmax alone = lmax 2 kmax with the same moments."""
    me, r = water
    saved = me.lmax, me.kmax
    try:
        out = {}
        for key, (lmax, kmax) in {"R7": (6, 6), "k4": (8, 4), "k4l8": resolve_truncation(lmax=8, kmax=4)}.items():
            me.lmax, me.kmax = lmax, kmax
            out[key] = me.compute(("hf",))["hf"]
    finally:
        me.lmax, me.kmax = saved
    assert np.allclose(out["R7"]["E_L"][:5], r["hf"]["E_L"], atol=1e-12)
    assert np.allclose(out["k4"]["E_L"][:5], r["hf"]["E_L"], atol=1e-12)
    assert out["k4"]["E_L"] == pytest.approx(out["k4l8"]["E_L"], abs=1e-14)
    for o in out.values():
        assert o["exact"] == pytest.approx(r["hf"]["exact"], abs=1e-12)
        assert o["penetration"] == pytest.approx(o["exact"] - sum(o["E_L"]), abs=1e-14)


def test_penetration_decays_with_distance():
    """Penetration is a short-range (overlap) effect: it falls off much faster than E_el itself."""
    psi4.set_memory("2 GB")
    pen, total = [], []
    for shift in (0.0, 1.0, 2.0, 4.0):
        mol, wfn = _dimer(shift, basis="cc-pvdz")
        r = MultipoleElectrostatics(mol, wfn, "cc-pvdz", ints="exact").compute(("hf",))["hf"]
        pen.append(abs(r["penetration"]))
        total.append(abs(r["exact"]))
    assert all(a > b for a, b in zip(pen, pen[1:]))
    assert pen[-1] < 1e-6 and total[-1] > 1e-4
    assert pen[-1] / total[-1] < 1e-2 * pen[0] / total[0]


def test_open_shell_monomer_rejected():
    psi4.set_memory("2 GB")
    d = edslib.read_geometry(os.path.join(DATA, "oh_water.psi4mol"))
    calc = edslib.EDSCalculation(d, basis="cc-pvdz", reference="uhf", scf_type="df")
    calc.scf()
    with pytest.raises(NotImplementedError):
        calc.multipole_electrostatics()


def test_calculation_and_cli(tmp_path):
    """EDSCalculation.run(camm=True), the table and the CLI with JSON output."""
    from edslib.cli import main
    out = tmp_path / "water.json"
    main([os.path.join(DATA, "water.psi4mol"), "--basis", "cc-pvdz", "--scf-type", "df", "--level", "hf",
          "--camm", "--json", str(out), "--output", str(tmp_path / "psi4.out"), "--memory", "2 GB"])
    data = json.load(open(out))
    c, m = data["components_hartree"], data["camm_hartree"]
    assert set(m) >= {"hf", "E_hf_monomers"} and "mp2" not in m
    # same charge distributions up to the basis-set extension: MCBS exact vs E(EL,10) in DCBS
    assert m["hf"]["exact"] == pytest.approx(c["E(EL,10)"], abs=2e-3)
    assert m["hf"]["penetration"] < 0
