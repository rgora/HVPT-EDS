# SPDX-License-Identifier: LGPL-3.0-or-later
# Copyright (C) 2026 Robert W. Gora
"""Three-index factors of the two-electron integrals, (pq|rs) = sum_Q B[Q,p,q] B[Q,r,s].

`DFFactors` hides where the factors come from:
  * ints='df'    -- psi4 DFHelper (method STORE): AO integrals (Q|mn) with Schwarz screening, built in
                    parallel, kept in core when they fit in the memory given and on disk otherwise;
                    MO transformations are metric-contracted (J^-1/2) and written to disk (mo_core=False)
                    or kept in memory (mo_core=True), and are read back in blocks;
  * ints='exact' -- factors from the eigendecomposition of the full AO integral matrix (validation on
                    small systems only, n <= ~150 basis functions).
"""
import itertools

import numpy as np
import psi4

_counter = itertools.count()


def ao_factor_exact(basis, tol=1e-13):
    eri = np.asarray(psi4.core.MintsHelper(basis).ao_eri())
    n = eri.shape[0]
    w, U = np.linalg.eigh(eri.reshape(n * n, n * n))
    keep = w > tol
    return np.ascontiguousarray((U[:, keep] * np.sqrt(w[keep])).T.reshape(-1, n, n))


def mo_factor(Bao, C1, C2, block=2 ** 26):
    """B[Q, p, q] = sum_mn Bao[Q,m,n] C1[m,p] C2[n,q], in blocks of Q."""
    naux, n, _ = Bao.shape
    out = np.empty((naux, C1.shape[1], C2.shape[1]))
    step = max(1, block // (n * max(C2.shape[1], 1)))
    for q in range(0, naux, step):
        nq = min(step, naux - q)
        half = (Bao[q:q + nq].reshape(nq * n, n) @ C2).reshape(nq, n, C2.shape[1])
        out[q:q + nq] = np.matmul(C1.T[None, :, :], half)
    return out


def _matrix(C):
    return psi4.core.Matrix.from_array(np.ascontiguousarray(np.asarray(C, dtype=float)))


class DFFactors:
    """Metric-contracted three-index factors for MO pairs, from DFHelper or exact integrals."""

    def __init__(self, basis, aux=None, ints="df", memory_bytes=None, nthreads=None, mo_core=False):
        self.basis, self.ints = basis, ints
        self._store = {}
        self._shapes = {}
        if ints == "exact":
            self.Bao = ao_factor_exact(basis)
            self.naux = self.Bao.shape[0]
        elif ints == "df":
            if aux is None:
                raise ValueError("DF factors need an auxiliary basis set")
            memory_bytes = memory_bytes or int(0.5 * psi4.get_memory())
            self.dfh = psi4.core.DFHelper(basis, aux)
            self.dfh.set_memory(int(memory_bytes // 8))
            self.dfh.set_method("STORE")
            self.dfh.set_nthreads(nthreads or psi4.core.get_num_threads())
            self.dfh.set_MO_core(mo_core)
            # AO integrals in core if they fit in the memory given, otherwise on disk (DFHelper's own
            # default is INCORE, which stops when memory is insufficient)
            self.dfh.set_subalgo("AUTO")
            self.dfh.initialize()
            self.naux = aux.nbf()
        else:
            raise ValueError(f"unknown integral type {ints!r}")

    def transform(self, pairs):
        """Register and compute MO factors; pairs = {name: (C1, C2)} with C as (nbf, k) arrays.

        Returns {name: internal key} to be used with get()/blocks()."""
        keys = {}
        live = {}
        for name, (C1, C2) in pairs.items():
            key = f"{name}_{next(_counter)}"
            keys[name] = key
            shape = (self.naux, C1.shape[1], C2.shape[1])
            self._shapes[key] = shape
            if C1.shape[1] == 0 or C2.shape[1] == 0:
                self._store[key] = np.zeros(shape)
            elif self.ints == "exact":
                self._store[key] = mo_factor(self.Bao, np.asarray(C1), np.asarray(C2))
            else:
                live[key] = (C1, C2)
        if live:
            for key, (C1, C2) in live.items():
                self.dfh.add_space(key + "_l", _matrix(C1))
                self.dfh.add_space(key + "_r", _matrix(C2))
                self.dfh.add_transformation(key, key + "_l", key + "_r", "Qpq")
            self.dfh.transform()
            self.dfh.clear_spaces()
        return keys

    def shape(self, key):
        return self._shapes[key]

    def get(self, key, q=None, p=None, r=None):
        """Factor B[Q, p, r] (half-open index ranges, default: everything)."""
        nq, np_, nr = self._shapes[key]
        q = q or (0, nq)
        p = p or (0, np_)
        r = r or (0, nr)
        if key in self._store:
            return self._store[key][q[0]:q[1], p[0]:p[1], r[0]:r[1]]
        if q[0] == q[1] or p[0] == p[1] or r[0] == r[1]:
            return np.zeros((q[1] - q[0], p[1] - p[0], r[1] - r[0]))
        T = np.asarray(self.dfh.get_tensor(key, list(q), list(p), list(r)))
        return T.reshape(q[1] - q[0], p[1] - p[0], r[1] - r[0])

    def blocks(self, key, axis=1, memory_bytes=2 ** 30):
        """Iterate over blocks of index p (axis=1) or r (axis=2): yields (start, stop, B_block)."""
        nq, np_, nr = self._shapes[key]
        other = nr if axis == 1 else np_
        n = np_ if axis == 1 else nr
        step = max(1, int(memory_bytes // (8 * nq * max(other, 1))))
        for s in range(0, n, step):
            e = min(n, s + step)
            yield s, e, (self.get(key, p=(s, e)) if axis == 1 else self.get(key, r=(s, e)))
