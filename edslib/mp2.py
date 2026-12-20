# SPDX-License-Identifier: LGPL-3.0-or-later
# Copyright (C) 2026 Robert W. Gora
"""MP2 energies and relaxed MP2 one-particle densities (RHF and UHF), split into opposite-spin (OS)
and same-spin (SS) parts.

Integrals come as three-index factors B[Q, p, q] from `edslib.df.DFFactors` (psi4 DFHelper, or exact
factors for validation): only the occ-vir factors are kept in memory (Q o v per spin); the occ-occ
factors are small, and the vir-vir factors (needed only for the orbital Lagrangian) are read back in
blocks of virtual orbitals.

Relaxed density (per spin s, MO basis):  P^s = P2^s (occ-occ and vir-vir) + z^s / 2 (occ-vir, symmetric),
with z from the Z-vector equations of the Hylleraas functional, so that for any one-electron perturbation
dE2/dlambda = sum_s Tr(P^s_AO h').  OS and SS parts are relaxed separately (the equations are linear),
so any spin-component scaling of the density is a linear combination of the two.

Amplitudes are never stored whole; they are built one occupied orbital at a time (v o v per slice),
each slice being one large matrix product.
"""
import numpy as np
import psi4

from .df import DFFactors, ao_factor_exact, mo_factor  # noqa: F401  (re-exported for scripts)

SPINS = ("alpha", "beta")


def ao_factor(basis, ints="df", aux=None):
    """Backwards-compatible helper: a DFFactors object for the given basis."""
    return DFFactors(basis, aux, ints=ints)


# --------------------------------------------------------------------------- orbitals

class SpinOrbitals:
    def __init__(self, C, eps, nocc):
        self.C, self.eps, self.nocc = np.asarray(C), np.asarray(eps), int(nocc)
        self.nvir = self.C.shape[1] - self.nocc

    @property
    def Co(self):
        return self.C[:, :self.nocc]

    @property
    def Cv(self):
        return self.C[:, self.nocc:]

    @property
    def eo(self):
        return self.eps[:self.nocc]

    @property
    def ev(self):
        return self.eps[self.nocc:]


def orbitals_from_wfn(wfn):
    return {"alpha": SpinOrbitals(wfn.Ca(), wfn.epsilon_a(), wfn.nalpha()),
            "beta": SpinOrbitals(wfn.Cb(), wfn.epsilon_b(), wfn.nbeta())}


# --------------------------------------------------------------------------- MP2

class MP2:
    """MP2 energy (OS/SS) and, on request, the relaxed OS/SS densities for one SCF wavefunction."""

    def __init__(self, wfn, df, nfrozen=0):
        if nfrozen:
            raise NotImplementedError("relaxed MP2 densities with frozen core are not implemented yet")
        self.wfn = wfn
        self.orb = orbitals_from_wfn(wfn)
        self.df = df
        self.naux = df.naux
        self.restricted = bool(wfn.same_a_b_orbs() and wfn.nalpha() == wfn.nbeta())
        spins = ("alpha",) if self.restricted else SPINS
        keys = df.transform({s: (self.orb[s].Co, self.orb[s].Cv) for s in spins})
        self.Bov = {s: np.ascontiguousarray(df.get(keys[s])) for s in spins}
        if self.restricted:
            self.Bov["beta"] = self.Bov["alpha"]

    # ---------------------------------------------------------------- amplitude slices

    def _os_slice_i(self, i):
        """OS amplitudes and integrals for alpha occupied i: t[a, J, B], g[a, J, B]."""
        oa, ob = self.orb["alpha"], self.orb["beta"]
        g = np.einsum("Qa,QJB->aJB", self.Bov["alpha"][:, i, :], self.Bov["beta"], optimize=True)
        d = oa.eo[i] - oa.ev[:, None, None] + ob.eo[None, :, None] - ob.ev[None, None, :]
        return g / d, g

    def _os_slice_K(self, K):
        """OS amplitudes for beta occupied K: t[i, a, B]."""
        oa, ob = self.orb["alpha"], self.orb["beta"]
        g = np.einsum("Qia,QB->iaB", self.Bov["alpha"], self.Bov["beta"][:, K, :], optimize=True)
        d = oa.eo[:, None, None] - oa.ev[None, :, None] + ob.eo[K] - ob.ev[None, None, :]
        return g / d

    def _ss_slice(self, s, i):
        """Antisymmetrised SS amplitudes and integrals for occupied i of spin s: t[a, j, b], g[a, j, b]."""
        o = self.orb[s]
        B = self.Bov[s]
        g = np.einsum("Qa,Qjb->ajb", B[:, i, :], B, optimize=True)
        anti = g - g.transpose(2, 1, 0)
        d = o.eo[i] - o.ev[:, None, None] + o.eo[None, :, None] - o.ev[None, None, :]
        return anti / d, g

    def energy(self):
        e_os = 0.0
        for i in range(self.orb["alpha"].nocc):
            t, g = self._os_slice_i(i)
            e_os += float(np.sum(t * g))
        e_ss = 0.0
        for s in SPINS:
            if s == "beta" and self.restricted:
                e_ss *= 2.0
                break
            for i in range(self.orb[s].nocc):
                t, g = self._ss_slice(s, i)
                e_ss += 0.5 * float(np.sum(t * g))
        return {"OS": e_os, "SS": e_ss}

    # ---------------------------------------------------------------- densities

    def relaxed_densities(self, jk):
        """Return energies {'OS','SS'} and AO relaxed density corrections {part: {spin: D}}."""
        oa, ob = self.orb["alpha"], self.orb["beta"]
        naux = self.naux
        # ---- OS
        P2 = {"alpha": [np.zeros((oa.nocc, oa.nocc)), np.zeros((oa.nvir, oa.nvir))],
              "beta": [np.zeros((ob.nocc, ob.nocc)), np.zeros((ob.nvir, ob.nvir))]}
        Gam = {"alpha": np.zeros((naux, oa.nocc, oa.nvir))}
        e_os = 0.0
        for i in range(oa.nocc):
            t, g = self._os_slice_i(i)                                    # t[a, J, B]
            e_os += float(np.sum(t * g))
            P2["alpha"][1] += np.einsum("aJC,bJC->ab", t, t, optimize=True)
            P2["beta"][0] -= np.einsum("aIB,aJB->IJ", t, t, optimize=True)
            Gam["alpha"][:, i, :] = np.einsum("aJB,QJB->Qa", t, self.Bov["beta"], optimize=True)
        if self.restricted:
            P2["alpha"][0] = P2["beta"][0].copy()
            P2["beta"][1] = P2["alpha"][1].copy()
            Gam["beta"] = Gam["alpha"]
        else:
            Gam["beta"] = np.zeros((naux, ob.nocc, ob.nvir))
            for K in range(ob.nocc):
                t = self._os_slice_K(K)                                   # t[i, a, B]
                P2["alpha"][0] -= np.einsum("iaB,jaB->ij", t, t, optimize=True)
                P2["beta"][1] += np.einsum("iaA,iaB->AB", t, t, optimize=True)
                Gam["beta"][:, K, :] = np.einsum("iaB,Qia->QB", t, self.Bov["alpha"], optimize=True)
        parts = {"OS": self._relax(P2, Gam, jk)}
        del Gam
        # ---- SS
        e_ss = 0.0
        P2, Gam = {}, {}
        for s in SPINS:
            if s == "beta" and self.restricted:
                P2[s], Gam[s] = P2["alpha"], Gam["alpha"]
                e_ss *= 2.0
                continue
            o = self.orb[s]
            Poo, Pvv = np.zeros((o.nocc, o.nocc)), np.zeros((o.nvir, o.nvir))
            G = np.zeros((naux, o.nocc, o.nvir))
            for i in range(o.nocc):
                t, g = self._ss_slice(s, i)                               # t[a, j, b] = t_ij^ab
                e_ss += 0.5 * float(np.sum(t * g))
                Pvv += 0.5 * np.einsum("cjb,ajb->ca", t, t, optimize=True)
                Poo -= 0.5 * np.einsum("ajb,akb->jk", t, t, optimize=True)  # t_ij^ab = t_ji^ba
                G[:, i, :] = np.einsum("ajb,Qjb->Qa", t, self.Bov[s], optimize=True)
            P2[s], Gam[s] = [Poo, Pvv], G
        parts["SS"] = self._relax(P2, Gam, jk)
        return {"OS": e_os, "SS": e_ss}, parts

    def _lagrangian_integral_part(self, s, Gam, block_bytes=2 ** 30):
        """I_ai = 2 sum_Q [ sum_b Gam[Q,i,b] (ab|Q) - sum_j Gam[Q,j,a] (ji|Q) ].

        The vir-vir factor is read in blocks of the first virtual index."""
        o = self.orb[s]
        keys = self.df.transform({"oo": (o.Co, o.Co), "vv": (o.Cv, o.Cv)})
        term1 = np.zeros((o.nvir, o.nocc))
        for a0, a1, Bvv in self.df.blocks(keys["vv"], axis=1, memory_bytes=block_bytes):
            term1[a0:a1] = np.einsum("Qib,Qab->ai", Gam, Bvv, optimize=True)
        term2 = np.einsum("Qja,Qji->ai", Gam, self.df.get(keys["oo"]), optimize=True)
        return 2.0 * (term1 - term2)

    def _relax(self, P2, Gam, jk):
        """Solve the Z-vector equations and return AO relaxed densities {spin: D_AO}."""
        L, Pmo, P2ao = {}, {}, {}
        for s in SPINS:
            o = self.orb[s]
            Pmo[s] = np.zeros((o.C.shape[1], o.C.shape[1]))
            Pmo[s][:o.nocc, :o.nocc] = P2[s][0]
            Pmo[s][o.nocc:, o.nocc:] = P2[s][1]
            P2ao[s] = o.C @ Pmo[s] @ o.C.T
        G = fock_response(jk, P2ao)
        for s in SPINS:
            if s == "beta" and self.restricted:
                L[s] = L["alpha"]
                continue
            o = self.orb[s]
            L[s] = self._lagrangian_integral_part(s, Gam[s]) + 2.0 * (o.Cv.T @ G[s] @ o.Co)
        z = solve_zvector(self.orb, L, jk)
        D = {}
        for s in SPINS:
            o = self.orb[s]
            Pmo[s][o.nocc:, :o.nocc] = 0.5 * z[s]
            Pmo[s][:o.nocc, o.nocc:] = 0.5 * z[s].T
            D[s] = o.C @ Pmo[s] @ o.C.T
        return D


# --------------------------------------------------------------------------- response helpers

def fock_response(jk, Dao):
    """G^s(D) = J(D^a + D^b) - K(D^s) for symmetric AO densities (via psi4 JK with C_left/C_right)."""
    n = Dao["alpha"].shape[0]
    jk.C_clear()
    live = []
    for s in SPINS:
        D = 0.5 * (Dao[s] + Dao[s].T)
        w, U = np.linalg.eigh(D)
        keep = np.abs(w) > 1e-14 * max(1.0, np.abs(w).max())
        if keep.any():
            jk.C_left_add(psi4.core.Matrix.from_array(np.ascontiguousarray(U[:, keep] * w[keep])))
            jk.C_right_add(psi4.core.Matrix.from_array(np.ascontiguousarray(U[:, keep])))
            live.append(s)
    J = {s: np.zeros((n, n)) for s in SPINS}
    K = {s: np.zeros((n, n)) for s in SPINS}
    if live:
        jk.compute()
        for k, s in enumerate(live):
            J[s] = np.asarray(jk.J()[k]).copy()
            K[s] = np.asarray(jk.K()[k]).copy()
    Jt = J["alpha"] + J["beta"]
    return {s: Jt - K[s] for s in SPINS}


def solve_zvector(orb, L, jk, tol=1e-10, maxiter=100):
    """Solve (e_a - e_i) z_ai + G^s(dD(z))_ai = -L_ai, dD^s = sum_bj z_bj (C_b C_j^T + C_j C_b^T),
    by preconditioned conjugate gradients (the response matrix is symmetric positive definite)."""
    diag = {s: orb[s].ev[:, None] - orb[s].eo[None, :] for s in SPINS}

    def apply(x):
        D = {s: orb[s].Cv @ x[s] @ orb[s].Co.T for s in SPINS}
        D = {s: D[s] + D[s].T for s in SPINS}
        G = fock_response(jk, D)
        return {s: diag[s] * x[s] + orb[s].Cv.T @ G[s] @ orb[s].Co for s in SPINS}

    def dot(a, b):
        return sum(float(np.vdot(a[s], b[s])) for s in SPINS)

    b = {s: -L[s] for s in SPINS}
    x = {s: b[s] / diag[s] for s in SPINS}
    Ax = apply(x)
    r = {s: b[s] - Ax[s] for s in SPINS}
    zprec = {s: r[s] / diag[s] for s in SPINS}
    p = {s: zprec[s].copy() for s in SPINS}
    rz = dot(r, zprec)
    bnorm = np.sqrt(dot(b, b)) or 1.0
    for it in range(maxiter):
        if np.sqrt(dot(r, r)) / bnorm < tol:
            return x
        Ap = apply(p)
        alpha = rz / dot(p, Ap)
        x = {s: x[s] + alpha * p[s] for s in SPINS}
        r = {s: r[s] - alpha * Ap[s] for s in SPINS}
        zprec = {s: r[s] / diag[s] for s in SPINS}
        rz_new = dot(r, zprec)
        p = {s: zprec[s] + (rz_new / rz) * p[s] for s in SPINS}
        rz = rz_new
    raise RuntimeError("Z-vector equations did not converge")
