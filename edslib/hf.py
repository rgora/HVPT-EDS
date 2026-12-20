# SPDX-License-Identifier: LGPL-3.0-or-later
# Copyright (C) 2026 Robert W. Gora
"""HF-level EDS components: E(EL,10), DE(HL), E(EX,HL), DE(DEL,HF).

All quantities are evaluated in the dimer-centred basis set (DCBS), as in GAMESS EDS:

    DE(HF) = E(EL,10) + E(EX,HL) + DE(DEL,HF)
    DE(HL) = E(EL,10) + E(EX,HL)

E(HL) is the energy of the antisymmetrised product of the monomer HF determinants, obtained from
the occupied monomer orbitals of both monomers orthonormalised together (separately for alpha and
beta spin).  For open-shell monomers this is the high-spin coupling of the two determinants.
"""
import numpy as np
import psi4


def occupied(wfn):
    """(C_alpha_occ, C_beta_occ) of a wavefunction as numpy arrays in the AO basis."""
    Ca = np.asarray(wfn.Ca_subset("AO", "OCC"))
    Cb = np.asarray(wfn.Cb_subset("AO", "OCC"))
    return Ca, Cb


class JKHelper:
    """Coulomb and exchange matrices for densities given as C C^T (thin wrapper over psi4 JK)."""

    def __init__(self, wfn):
        basis = wfn.basisset()
        scf_type = psi4.core.get_global_option("SCF_TYPE").upper()
        if scf_type in ("DF", "MEM_DF", "DISK_DF", "CD"):
            aux = wfn.get_basisset("DF_BASIS_SCF")
            self.jk = psi4.core.JK.build(basis, aux, jk_type="MEM_DF")
        else:
            self.jk = psi4.core.JK.build(basis, jk_type=scf_type if scf_type in ("PK", "DIRECT", "OUT_OF_CORE") else "PK")
        self.jk.set_memory(int(psi4.get_memory() * 0.8 / 8))
        self.jk.initialize()

    def compute(self, Cs, do_K=True):
        """Return lists (J_i, K_i) for each occupied block C_i (density D_i = C_i C_i^T).

        K is always built by the JK object (it is set up once); do_K=False only drops it."""
        self.jk.C_clear()
        live = [C for C in Cs if C.shape[1] > 0]
        for C in live:
            self.jk.C_left_add(psi4.core.Matrix.from_array(np.ascontiguousarray(C)))
        if live:
            self.jk.compute()
        Js, Ks, k = [], [], 0
        for C in Cs:
            n = C.shape[0]
            if C.shape[1] == 0:
                Js.append(np.zeros((n, n))); Ks.append(np.zeros((n, n)))
                continue
            Js.append(np.asarray(self.jk.J()[k]).copy())
            Ks.append(np.asarray(self.jk.K()[k]).copy() if do_K else None)
            k += 1
        return Js, Ks

    def finalize(self):
        self.jk.finalize()


def lowdin_occupied(C, S):
    """Orbitals spanning the same space as C, orthonormal in the S metric (C S_mo^-1/2)."""
    if C.shape[1] == 0:
        return C
    Smo = C.T @ S @ C
    w, U = np.linalg.eigh(Smo)
    if w.min() < 1e-10:
        raise RuntimeError(f"occupied monomer orbitals are nearly linearly dependent (min eigenvalue {w.min():.3e})")
    return C @ (U * w ** -0.5) @ U.T


def hf_energy(H, Enuc, Ca, Cb, Ja, Jb, Ka, Kb):
    Da, Db = Ca @ Ca.T, Cb @ Cb.T
    J = Ja + Jb
    return Enuc + np.vdot(Da + Db, H) + 0.5 * (np.vdot(Da, J - Ka) + np.vdot(Db, J - Kb))


def hf_components(wfn_AB, wfn_A, wfn_B, dimer, monoA, monoB):
    """Return a dict of HF-level EDS components (hartree) and auxiliary data."""
    basis = wfn_AB.basisset()
    mints = psi4.core.MintsHelper(basis)
    S = np.asarray(mints.ao_overlap())
    T = np.asarray(mints.ao_kinetic())
    # nuclear attraction of each monomer's nuclei (ghost atoms have Z = 0)
    VA = np.asarray(psi4.core.MintsHelper(wfn_A.basisset()).ao_potential())
    VB = np.asarray(psi4.core.MintsHelper(wfn_B.basisset()).ao_potential())
    H = T + VA + VB

    EnucA, EnucB, EnucAB = monoA.nuclear_repulsion_energy(), monoB.nuclear_repulsion_energy(), dimer.nuclear_repulsion_energy()

    CaA, CbA = occupied(wfn_A)
    CaB, CbB = occupied(wfn_B)
    DA = CaA @ CaA.T + CbA @ CbA.T
    DB = CaB @ CaB.T + CbB @ CbB.T

    jk = JKHelper(wfn_AB)

    # --- E(EL,10): electrostatics of the unperturbed monomer charge distributions
    (JaA, JbA, JaB, JbB), _ = jk.compute([CaA, CbA, CaB, CbB], do_K=False)
    JA, JB = JaA + JbA, JaB + JbB
    e_el10 = np.vdot(DA, VB) + np.vdot(DB, VA) + np.vdot(DA, JB) + (EnucAB - EnucA - EnucB)

    # --- E(HL): antisymmetrised product of the monomer determinants
    Xa = lowdin_occupied(np.hstack([CaA, CaB]), S)
    Xb = lowdin_occupied(np.hstack([CbA, CbB]), S)
    (Ja, Jb), (Ka, Kb) = jk.compute([Xa, Xb])
    E_HL = hf_energy(H, EnucAB, Xa, Xb, Ja, Jb, Ka, Kb)

    # internal check: the same energy functional reproduces the dimer SCF energy
    Ca, Cb = occupied(wfn_AB)
    (Ja, Jb), (Ka, Kb) = jk.compute([Ca, Cb])
    E_AB_check = hf_energy(H, EnucAB, Ca, Cb, Ja, Jb, Ka, Kb)
    jk.finalize()

    E_AB, E_A, E_B = wfn_AB.energy(), wfn_A.energy(), wfn_B.energy()
    de_hf = E_AB - E_A - E_B
    de_hl = E_HL - E_A - E_B
    return {
        "E(EL,10)": e_el10,
        "E(EX,HL)": de_hl - e_el10,
        "DE(HL)": de_hl,
        "DE(DEL,HF)": de_hf - de_hl,
        "DE(HF)": de_hf,
        "_energies": {"E_AB": E_AB, "E_A": E_A, "E_B": E_B, "E_HL": E_HL,
                      "E_AB_functional_error": E_AB_check - E_AB},
        # electrostatic potentials of the unperturbed monomers (for E(EL,R,12))
        "_potentials": {"A": VA + JA, "B": VB + JB},
    }
