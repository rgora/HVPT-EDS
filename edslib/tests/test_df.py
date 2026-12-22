# SPDX-License-Identifier: LGPL-3.0-or-later
# Copyright (C) 2026 Robert W. Gora
"""Exact three-index factors (MP2_TYPE CONV): pivoted Cholesky decomposition of the AO integral matrix."""
from pathlib import Path

import numpy as np
import psi4
import pytest

from edslib.df import ao_factor_exact, pivoted_cholesky
from edslib.system import read_geometry

DATA = Path(__file__).parent / "data"


@pytest.fixture
def basis():
    mol = read_geometry(DATA / "water.psi4mol")
    return psi4.core.BasisSet.build(mol, "BASIS", "cc-pvdz")


def test_pivoted_cholesky_low_rank():
    rng = np.random.default_rng(1)
    X = rng.standard_normal((7, 40))
    V = X.T @ X                                # rank 7
    L = pivoted_cholesky(V, tol=1e-12)
    assert L.shape[0] == 7
    assert np.abs(V - L.T @ L).max() < 1e-10


def test_exact_factors_reproduce_integrals(basis):
    n = basis.nbf()
    eri = np.asarray(psi4.core.MintsHelper(basis).ao_eri()).reshape(n * n, n * n)
    B = ao_factor_exact(basis).reshape(-1, n * n)
    assert np.abs(eri - B.T @ B).max() < 1e-11
    w, U = np.linalg.eigh(eri)                 # the former route, for comparison: same integrals, more vectors
    keep = w > 1e-13
    assert B.shape[0] < keep.sum()
    E = (U[:, keep] * np.sqrt(w[keep])).T
    assert np.abs(E.T @ E - B.T @ B).max() < 1e-11


def test_exact_factors_memory_check(basis, monkeypatch):
    monkeypatch.setattr(psi4, "get_memory", lambda: 1024)
    with pytest.raises(MemoryError, match="MP2_TYPE DF"):
        ao_factor_exact(basis)
