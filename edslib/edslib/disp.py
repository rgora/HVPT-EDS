# SPDX-License-Identifier: LGPL-3.0-or-later
# Copyright (C) 2026 Robert W. Gora
"""Second-order dispersion energy E(DS,20) from monomer HF orbitals in the dimer basis (DCBS).

    E(DS,20) = sum_{s,s'} sum_{a r in A(s)} sum_{b t in B(s')} (a r | b t)^2 / (e_a + e_b - e_r - e_t)

with spin orbitals of the monomers (s, s' = alpha, beta).  For an RHF reference the four spin blocks are
equal, so only one is computed (4 sum (ar|bt)^2 / Delta).  The result is split into the opposite-spin
(alpha-beta + beta-alpha) and same-spin (alpha-alpha + beta-beta) parts, as needed for SCS variants.

Integrals: three-index factors from `edslib.df.DFFactors`; (ar|bt) is built for a block of occupied
orbitals of A at a time as one matrix product (a r, Q) x (Q, b t), as in psi4's FISAPT::disp.
"""
import numpy as np

SPINS = ("alpha", "beta")


class Disp20:
    """E(DS,20) with OS/SS parts for monomer wavefunctions A and B expanded in the same (dimer) basis."""

    def __init__(self, wfn_A, wfn_B, df, nfrozen_A=0, nfrozen_B=0, os_scale=6 / 5, ss_scale=1 / 3):
        self.df = df
        self.os_scale, self.ss_scale = os_scale, ss_scale
        self.restricted = all(w.same_a_b_orbs() and w.nalpha() == w.nbeta() for w in (wfn_A, wfn_B))
        self.orb = {"A": self._orbitals(wfn_A, nfrozen_A), "B": self._orbitals(wfn_B, nfrozen_B)}

    def _orbitals(self, wfn, nfrozen):
        out = {}
        for spin in SPINS:
            get_C = wfn.Ca_subset if spin == "alpha" else wfn.Cb_subset
            get_e = wfn.epsilon_a_subset if spin == "alpha" else wfn.epsilon_b_subset
            out[spin] = (np.asarray(get_C("AO", "OCC"))[:, nfrozen:], np.asarray(get_C("AO", "VIR")),
                         np.asarray(get_e("AO", "OCC"))[nfrozen:], np.asarray(get_e("AO", "VIR")))
        return out

    def _pair(self, BA, BB, oA, oB, block_bytes=2 ** 29):
        """sum_{a r b t} (ar|bt)^2 / Delta for one pair of spin blocks."""
        _, _, eoA, evA = oA
        _, _, eoB, evB = oB
        if len(eoA) == 0 or len(eoB) == 0:
            return 0.0
        naux, nA, vA = BA.shape
        _, nB, vB = BB.shape
        BBm = BB.reshape(naux, nB * vB)
        dB = (eoB[:, None] - evB[None, :]).reshape(-1)
        step = max(1, int(block_bytes // (8 * vA * nB * vB)))
        total = 0.0
        for a0 in range(0, nA, step):
            a1 = min(nA, a0 + step)
            v = BA[:, a0:a1, :].reshape(naux, -1).T @ BBm                          # (a r, b t)
            dA = (eoA[a0:a1, None] - evA[None, :]).reshape(-1)
            total += float(np.sum(v * v / (dA[:, None] + dB[None, :])))
        return total

    def compute(self):
        spins = ("alpha",) if self.restricted else SPINS
        B = {}
        for m in ("A", "B"):
            k = self.df.transform({s: self.orb[m][s][:2] for s in spins})
            B[m] = {s: np.ascontiguousarray(self.df.get(k[s])) for s in spins}
        if self.restricted:
            e = self._pair(B["A"]["alpha"], B["B"]["alpha"], self.orb["A"]["alpha"], self.orb["B"]["alpha"])
            os_, ss = 2 * e, 2 * e
        else:
            E = {(sa, sb): self._pair(B["A"][sa], B["B"][sb], self.orb["A"][sa], self.orb["B"][sb])
                 for sa in SPINS for sb in SPINS}
            os_ = E[("alpha", "beta")] + E[("beta", "alpha")]
            ss = E[("alpha", "alpha")] + E[("beta", "beta")]
        return {"E(DS,20)": os_ + ss, "E(DS,20)OS": os_, "E(DS,20)SS": ss,
                "E(DS,20)SCS": self.os_scale * os_ + self.ss_scale * ss}


def disp20(wfn_A, wfn_B, df, nfrozen_A=0, nfrozen_B=0, os_scale=6 / 5, ss_scale=1 / 3):
    """Functional interface to Disp20.compute()."""
    return Disp20(wfn_A, wfn_B, df, nfrozen_A, nfrozen_B, os_scale, ss_scale).compute()
