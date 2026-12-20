# SPDX-License-Identifier: LGPL-3.0-or-later
# Copyright (C) 2026 Robert W. Gora
"""CAMM moments from one set of integrals about a common origin, translated to the atoms."""
import numpy as np
import psi4
import pytest

import edslib
from edslib.sites import Sites, all_indices, translate
from edslib.sites import _exponent_from_name

DATA = __import__("pathlib").Path(__file__).parent / "data"


def test_translate_roundtrip():
    rng = np.random.default_rng(1)
    idx = all_indices(4)
    M = rng.normal(size=(3, len(idx)))
    s = rng.normal(size=(3, 3))
    assert np.allclose(translate(translate(M, idx, s), idx, -s), M, atol=1e-12)


@pytest.fixture(scope="module")
def water_monomer():
    psi4.core.clean()
    psi4.set_options({"basis": "aug-cc-pvdz", "scf_type": "pk", "e_convergence": 1e-10, "d_convergence": 1e-10})
    dimer, _, _ = edslib.Dimer.from_psi4(edslib.read_geometry(str(DATA / "water.psi4mol"))).molecules()
    mol = dimer.extract_subsets(1)
    _, wfn = psi4.energy("scf", molecule=mol, return_wfn=True)
    return mol, wfn


def test_camm_vs_per_atom_integrals(water_monomer):
    mol, wfn = water_monomer
    bs, D = wfn.basisset(), 2 * np.asarray(wfn.Da())
    camm = Sites.atoms(bs, mol).multipoles(D)
    # per-site integrals (reference) vs common origin + translation
    ref = np.zeros_like(camm.M)
    centre = np.array([bs.function_to_center(i) for i in range(bs.nbf())])
    mints = psi4.core.MintsHelper(bs)
    S = np.asarray(mints.ao_overlap())
    pos = {m: c for c, m in enumerate(camm.idx)}
    for a in range(mol.natom()):
        rows = centre == a
        ref[a, 0] = mol.Z(a) - np.sum(D[rows] * S[rows])
        for mat in mints.ao_multipoles(4, [mol.x(a), mol.y(a), mol.z(a)]):
            ref[a, pos[_exponent_from_name(mat.name)]] = np.sum(D[rows] * np.asarray(mat)[rows])
    assert np.abs(camm.M - ref).max() < 1e-12
    tot = camm.total()
    assert np.allclose(tot[1:4], np.asarray(wfn.variable("SCF DIPOLE")), atol=1e-9)
    assert tot[0] == pytest.approx(0.0, abs=1e-10)
