# SPDX-License-Identifier: LGPL-3.0-or-later
# Copyright (C) 2026 Robert W. Gora
"""@package edslib.sites
Cumulative atomic multipole moments (CAMM) and their electrostatic interaction.

``Sites.atoms`` assigns the AO density by the atom of the row function (Mulliken-type partition; Sokalski &
Poirier, Chem. Phys. Lett. 98, 86 (1983); Sokalski & Sawaryn, J. Chem. Phys. 87, 526 (1987)).

Moments are Cartesian, non-traceless, of the charge density (nuclei minus electrons), up to rank ``kmax``.
All are computed from ONE set of moment integrals about a common origin and translated exactly to each site:
M_n(c) = sum_{m <= n} prod_k binom(n_k, m_k) (o - c)_k^(n_k - m_k) M_m(o).
"""
from dataclasses import dataclass, field
from math import comb, factorial

import numpy as np
import psi4

## Default rank of the site moments (4 = hexadecapoles) and default total rank of E_el,MTP (terms up to R^-5).
KMAX = 4
LMAX = 4


def multi_indices(order):
    return [(order - i, i - j, j) for i in range(order + 1) for j in range(i + 1)]


def all_indices(kmax):
    return [m for k in range(kmax + 1) for m in multi_indices(k)]


def _exponent_from_name(name):
    """psi4 multipole matrix name ('Quadrupole XY', '32-pole XXYZZ', ...) -> (kx, ky, kz)."""
    lab = name.split()[-1].upper()
    return (lab.count("X"), lab.count("Y"), lab.count("Z"))


def _fact(m):
    return factorial(m[0]) * factorial(m[1]) * factorial(m[2])


def moment_integrals(basis, origin, kmax):
    """Electronic moment integrals -<r|(x-o)^n|s> for all |n| <= kmax: array (ncomp, nbf, nbf), order of all_indices."""
    idx = all_indices(kmax)
    pos = {m: c for c, m in enumerate(idx)}
    mints = psi4.core.MintsHelper(basis)
    out = np.empty((len(idx), basis.nbf(), basis.nbf()))
    out[0] = -np.asarray(mints.ao_overlap())
    if kmax > 0:
        for mat in mints.ao_multipoles(kmax, [float(x) for x in origin]):     # electronic sign (-1) included
            out[pos[_exponent_from_name(mat.name)]] = np.asarray(mat)
    return out


def translate(M, idx, shift):
    """Moments about o -> about c for shift = o - c.  M: (nsite, ncomp) or (ncomp,); shift: (nsite, 3) or (3,)."""
    M = np.atleast_2d(M)
    shift = np.atleast_2d(shift)
    pos = {m: c for c, m in enumerate(idx)}
    out = np.zeros_like(M)
    for c, n in enumerate(idx):
        for mx in range(n[0] + 1):
            for my in range(n[1] + 1):
                for mz in range(n[2] + 1):
                    w = comb(n[0], mx) * comb(n[1], my) * comb(n[2], mz)
                    f = w * shift[:, 0] ** (n[0] - mx) * shift[:, 1] ** (n[1] - my) * shift[:, 2] ** (n[2] - mz)
                    out[:, c] += f * M[:, pos[(mx, my, mz)]]
    return out


# ----------------------------------------------------------------------------------------------- 1/R tensors

def inverse_r_derivatives(R, lmax):
    """d^{t+u+v}/dX^t dY^u dZ^v (1/|R|) for all t+u+v <= lmax; R has shape (..., 3).

    McMurchie-Davidson recursion with R^n_000 = (-1)^n (2n-1)!! / |R|^(2n+1)."""
    X, Y, Z = R[..., 0], R[..., 1], R[..., 2]
    rinv = 1.0 / np.sqrt(X * X + Y * Y + Z * Z)
    base, df = [], 1.0
    for n in range(lmax + 1):
        base.append((-1) ** n * df * rinv ** (2 * n + 1))
        df *= 2 * n + 1
    cache = {}

    def Rn(n, t, u, v):
        key = (n, t, u, v)
        if key not in cache:
            if t < 0 or u < 0 or v < 0:
                val = 0.0
            elif t == u == v == 0:
                val = base[n]
            elif t > 0:
                val = (t - 1) * Rn(n + 1, t - 2, u, v) + X * Rn(n + 1, t - 1, u, v)
            elif u > 0:
                val = (u - 1) * Rn(n + 1, t, u - 2, v) + Y * Rn(n + 1, t, u - 1, v)
            else:
                val = (v - 1) * Rn(n + 1, t, u, v - 2) + Z * Rn(n + 1, t, u, v - 1)
            cache[key] = val
        return cache[key]

    return {m: Rn(0, *m) for m in all_indices(lmax)}


def multipole_energy(cA, MA, idxA, cB, MB, idxB, lmax=None, kmax=None):
    """Interaction energy of two sets of site moments by total rank L (E_L ~ R^-(L+1)), L = 0..lmax.

    Only moments of rank <= kmax enter (default: all given); lmax defaults to the sum of the two ranks."""
    kA = max(sum(m) for m in idxA)
    kB = max(sum(m) for m in idxB)
    if kmax is not None:
        kA, kB = min(kA, kmax), min(kB, kmax)
    lmax = kA + kB if lmax is None else lmax
    disp = cB[None, :, :] - cA[:, None, :]
    T = inverse_r_derivatives(disp, lmax)
    E = np.zeros(lmax + 1)
    for a, n in enumerate(idxA):
        for b, m in enumerate(idxB):
            L = sum(n) + sum(m)
            if L > lmax or sum(n) > kA or sum(m) > kB:
                continue
            s = (n[0] + m[0], n[1] + m[1], n[2] + m[2])
            pref = (-1) ** sum(n) / (_fact(n) * _fact(m))
            E[L] += pref * np.einsum("i,j,ij->", MA[:, a], MB[:, b], T[s] * np.ones(disp.shape[:2]))
    return E


# ----------------------------------------------------------------------------------------------- results

@dataclass
class DistributedMultipoles:
    """Moments M (nsite, ncomp) about the site origins (nsite, 3), components in the order of idx."""
    origins: np.ndarray
    M: np.ndarray
    idx: list
    kind: str
    labels: list = field(default_factory=list)

    @property
    def kmax(self):
        return max(sum(m) for m in self.idx)

    def total(self, origin=(0.0, 0.0, 0.0)):
        """Moments of the whole distribution about one origin."""
        shift = self.origins - np.asarray(origin)[None, :]
        return translate(self.M, self.idx, shift).sum(axis=0)

    def energy(self, other, lmax=None, kmax=None):
        """Electrostatic interaction with another set, by total rank L = 0..lmax (terms ~ R^-(L+1)), from
        moments of rank <= kmax."""
        return multipole_energy(self.origins, self.M, self.idx, other.origins, other.M, other.idx,
                                lmax=lmax, kmax=kmax)


# ----------------------------------------------------------------------------------------------- sites

class Sites:
    """Expansion sites of one molecule (or fragment) in a given AO basis.

    Attributes: origins (nsite, 3) in bohr, labels, kind, Z (nuclear charge carried by each site) and
    ``blocks``, the AO partition: list of (site, row slice, column weights or None)."""

    def __init__(self, basis, molecule, origins, labels, kind, Z, blocks):
        self.basis, self.molecule = basis, molecule
        self.origins = np.asarray(origins, dtype=float).reshape(-1, 3)
        self.labels, self.kind = labels, kind
        self.Z = np.asarray(Z, dtype=float)
        self.blocks = blocks

    def __len__(self):
        return len(self.labels)

    @staticmethod
    def _atom_slices(basis, molecule):
        centre = np.array([basis.function_to_center(i) for i in range(basis.nbf())])
        out = []
        for a in range(molecule.natom()):
            rows = np.nonzero(centre == a)[0]
            if len(rows) and not np.array_equal(rows, np.arange(rows[0], rows[-1] + 1)):
                raise RuntimeError("basis functions of an atom are not contiguous")
            out.append(slice(rows[0], rows[-1] + 1) if len(rows) else slice(0, 0))
        return centre, out

    @classmethod
    def atoms(cls, basis, molecule):
        """CAMM sites: one per atom; rows on the atom, all columns."""
        _, sl = cls._atom_slices(basis, molecule)
        xyz = np.asarray(molecule.geometry())
        n = molecule.natom()
        blocks = [(a, sl[a], None) for a in range(n)]
        return cls(basis, molecule, xyz, [("atom", a) for a in range(n)], "CAMM",
                   [molecule.Z(a) for a in range(n)], blocks)

    def multipoles(self, D, kmax=KMAX, nuclear=True, origin=None):
        """Distributed multipoles of the charge density for a spin-summed AO density D.

        nuclear=False gives the electronic part only (e.g. for a density difference)."""
        idx = all_indices(kmax)
        o = (np.asarray(self.molecule.geometry()).mean(axis=0) if origin is None
             else np.asarray(origin, dtype=float))
        O = moment_integrals(self.basis, o, kmax)
        M = np.zeros((len(self), len(idx)))
        D = 0.5 * (D + D.T)
        for site, rows, w in self.blocks:
            Dw = D[rows] if w is None else D[rows] * w[None, :]
            M[site] = np.einsum("rs,crs->c", Dw, O[:, rows, :])
        M = translate(M, idx, o[None, :] - self.origins)
        if nuclear:
            M[:, 0] += self.Z                    # nuclei sit at their own sites: charge only
        return DistributedMultipoles(self.origins.copy(), M, idx, self.kind if nuclear else "Tr" + self.kind,
                                     list(self.labels))
