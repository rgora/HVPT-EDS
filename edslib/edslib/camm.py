# SPDX-License-Identifier: LGPL-3.0-or-later
# Copyright (C) 2026 Robert W. Gora
"""@package edslib.camm
Multipole electrostatics from cumulative atomic multipole moments (CAMM) and the penetration energy.

The monomers are described in their own basis set (MCBS).  For each density level (HF and, optionally,
relaxed MP2 and SCS-MP2 densities) the module gives

  * E_el,MTP by total rank L = l_A + l_B (terms ~ R^-(L+1)), from atomic moments of rank l <= kmax;
  * two truncations, chosen with resolve_truncation(): lmax alone keeps the complete asymptotic series up to
    R^-(lmax+1) (moments up to rank lmax, default lmax = 4, i.e. R^-5); kmax alone keeps all interactions of
    moments up to rank kmax whatever their R dependence (L up to 2 kmax); both apply both limits;
  * the exact Coulomb interaction of the same two charge distributions;
  * the penetration energy, exact - sum_L E_L.

CAMM: Sokalski & Poirier, Chem. Phys. Lett. 98, 86 (1983); Sokalski & Sawaryn, J. Chem. Phys. 87, 526 (1987).

Why MCBS: a Mulliken-type partition of a monomer density in the dimer basis assigns part of the density to
ghost functions that sit on the atoms of the partner, which makes the site expansion meaningless (R = 0).
E(EL,10) of the EDS partition is evaluated in the dimer basis; the exact MCBS electrostatics differs from it
by the basis-set extension of the monomer densities.
"""
import numpy as np
import psi4

from .df import DFFactors
from .hf import JKHelper
from .mp2 import MP2
from .sites import KMAX, LMAX, Sites

## Density levels and the labels used in results and tables.
LEVELS = {"hf": "HF", "mp2": "MP2", "scs-mp2": "SCS-MP2"}


class Monomer:
    """Closed-shell monomer in its own basis (MCBS), embedded in the dimer AO basis by zero padding.

    psi4 orders the dimer basis functions atom by atom, monomer A first, so the monomer block of the dimer
    basis is a contiguous slice starting at @p offset."""

    def __init__(self, molecule, offset, nbf_dimer, reference="rhf"):
        if molecule.multiplicity() != 1:
            raise NotImplementedError("CAMM electrostatics is implemented for closed-shell (RHF) monomers only")
        psi4.set_options({"reference": reference})
        psi4.core.set_local_option("SCF", "REFERENCE", reference.upper())
        _, self.wfn = psi4.energy("scf", molecule=molecule, return_wfn=True)
        if not (self.wfn.same_a_b_orbs() and self.wfn.nalpha() == self.wfn.nbeta()):
            raise NotImplementedError("CAMM electrostatics is implemented for closed-shell (RHF) monomers only")
        self.molecule = molecule
        self.basis = self.wfn.basisset()
        self.nbf, self.offset, self.nbf_dimer = self.basis.nbf(), offset, nbf_dimer
        Co = np.asarray(self.wfn.Ca_subset("AO", "OCC"))
        ## Spin-summed HF density in the monomer basis.
        self.D_hf = 2.0 * Co @ Co.T
        ## Relaxed MP2 density corrections {"OS": dD, "SS": dD} (set by mp2_corrections()).
        self.dD = None

    def mp2_corrections(self, basis_name, ints="df"):
        """Relaxed opposite- and same-spin MP2 density corrections (Z-vector) in the monomer basis."""
        aux = (psi4.core.BasisSet.build(self.molecule, "DF_BASIS_MP2", "", "RIFIT", basis_name)
               if ints == "df" else None)
        jk = JKHelper(self.wfn).jk
        _, parts = MP2(self.wfn, DFFactors(self.basis, aux, ints=ints)).relaxed_densities(jk)
        jk.finalize()
        self.dD = {p: parts[p]["alpha"] + parts[p]["beta"] for p in ("OS", "SS")}
        return self.dD

    def density(self, level, scs_scales=(6 / 5, 1 / 3)):
        """Spin-summed density of the given level ('hf', 'mp2', 'scs-mp2') in the monomer basis."""
        if level == "hf":
            return self.D_hf
        if self.dD is None:
            raise RuntimeError("call mp2_corrections() first")
        cos, css = (1.0, 1.0) if level == "mp2" else scs_scales
        return self.D_hf + cos * self.dD["OS"] + css * self.dD["SS"]

    def embed(self, D):
        """Monomer-basis matrix -> dimer-basis matrix (zero outside the monomer block)."""
        out = np.zeros((self.nbf_dimer, self.nbf_dimer))
        sl = slice(self.offset, self.offset + self.nbf)
        out[sl, sl] = D
        return out


def resolve_truncation(lmax=None, kmax=None):
    """(lmax, kmax) of the multipole series from the user's choice.

    neither:      lmax = kmax = 4, the complete series up to R^-5 (default);
    lmax only:    kmax = lmax, the complete asymptotic series up to R^-(lmax+1);
    kmax only:    lmax = 2 kmax, all interactions of moments up to rank kmax, whatever their R dependence;
    both:         moments up to rank kmax and terms up to R^-(lmax+1) (lmax <= 2 kmax)."""
    if lmax is None and kmax is None:
        lmax, kmax = LMAX, KMAX
    elif kmax is None:
        kmax = lmax
    elif lmax is None:
        lmax = 2 * kmax
    lmax, kmax = int(lmax), int(kmax)
    if lmax < 0 or kmax < 0:
        raise ValueError("lmax and kmax must not be negative")
    if lmax > 2 * kmax:
        raise ValueError(f"lmax = {lmax} needs moments up to rank {(lmax + 1) // 2} at least; kmax = {kmax}")
    return lmax, kmax


class MultipoleElectrostatics:
    """CAMM electrostatics, exact electrostatics and penetration for a closed-shell dimer (MCBS).

    @code
    me = MultipoleElectrostatics(dimer_mol, dimer_wfn, "aug-cc-pvdz", ints="df")
    res = me.compute(levels=("hf", "mp2", "scs-mp2"))
    res["hf"]["penetration"]           # hartree
    @endcode

    @param dimer_mol   psi4 Molecule of the dimer (two fragments)
    @param dimer_wfn   SCF wavefunction of the dimer (gives the dimer basis and the JK object)
    @param basis_name  orbital basis name, also used to build the RI basis for the MP2 densities
    @param ints        'df' or 'exact' three-index factors for the relaxed MP2 densities
    @param scs_scales  (opposite-spin, same-spin) factors for the SCS-MP2 density
    @param lmax        highest total rank L in E_el,MTP (terms up to R^-(lmax+1)); see resolve_truncation
    @param kmax        highest rank of the atomic moments; see resolve_truncation
    """

    def __init__(self, dimer_mol, dimer_wfn, basis_name, ints="df", scs_scales=(6 / 5, 1 / 3), lmax=None,
                 kmax=None):
        self.lmax, self.kmax = resolve_truncation(lmax, kmax)
        self.dimer_mol, self.dimer_wfn, self.basis_name = dimer_mol, dimer_wfn, basis_name
        self.ints, self.scs_scales = ints, tuple(scs_scales)
        self.molA, self.molB = dimer_mol.extract_subsets(1), dimer_mol.extract_subsets(2)
        self.basis = dimer_wfn.basisset()
        n = self.basis.nbf()
        self.monA = Monomer(self.molA, 0, n)
        self.monB = Monomer(self.molB, self.monA.nbf, n)
        if self.monA.nbf + self.monB.nbf != n:
            raise RuntimeError("monomer basis sets do not add up to the dimer basis")
        self.sitesA = Sites.atoms(self.monA.basis, self.molA)
        self.sitesB = Sites.atoms(self.monB.basis, self.molB)
        self._potentials()

    def _potentials(self):
        """Nuclear potentials of each monomer in the dimer basis (ghost atoms carry no charge)."""
        def V(real, ghost):
            mol = self.dimer_mol.extract_subsets(real, ghost)
            bs = psi4.core.BasisSet.build(mol, "BASIS", self.basis_name)
            return np.asarray(psi4.core.MintsHelper(bs).ao_potential())
        self.VA, self.VB = V(1, 2), V(2, 1)
        self.Enn = (self.dimer_mol.nuclear_repulsion_energy() - self.molA.nuclear_repulsion_energy()
                    - self.molB.nuclear_repulsion_energy())

    def exact(self, DA, DB, jk):
        """Exact Coulomb energy of two charge distributions (spin-summed densities in the dimer basis)."""
        w, U = np.linalg.eigh(0.5 * (DB + DB.T))
        keep = np.abs(w) > 1e-14
        jk.C_clear()
        jk.C_left_add(psi4.core.Matrix.from_array(np.ascontiguousarray(U[:, keep] * w[keep])))
        jk.C_right_add(psi4.core.Matrix.from_array(np.ascontiguousarray(U[:, keep])))
        jk.compute()
        JB = np.asarray(jk.J()[0])
        return float(self.Enn + np.vdot(DA, self.VB) + np.vdot(DB, self.VA) + np.vdot(DA, JB))

    def multipoles(self, level):
        """(CAMM of A, CAMM of B) for a density level."""
        return (self.sitesA.multipoles(self.monA.density(level, self.scs_scales), kmax=self.kmax),
                self.sitesB.multipoles(self.monB.density(level, self.scs_scales), kmax=self.kmax))

    def compute(self, levels=("hf",)):
        """Results for each level: dict with E_L, E_cum (by L, hartree), exact, penetration, lmax, basis."""
        levels = tuple(levels)
        for lv in levels:
            if lv not in LEVELS:
                raise ValueError(f"unknown level {lv!r}; use any of {tuple(LEVELS)}")
        if any(lv != "hf" for lv in levels):
            for mon in (self.monA, self.monB):
                if mon.dD is None:
                    mon.mp2_corrections(self.basis_name, self.ints)
        jk = JKHelper(self.dimer_wfn).jk
        out = {}
        for lv in levels:
            mA, mB = self.multipoles(lv)
            EL = mA.energy(mB, lmax=self.lmax, kmax=self.kmax)
            ex = self.exact(self.monA.embed(self.monA.density(lv, self.scs_scales)),
                            self.monB.embed(self.monB.density(lv, self.scs_scales)), jk)
            out[lv] = {"E_L": [float(x) for x in EL], "E_cum": [float(x) for x in np.cumsum(EL)],
                       "exact": ex, "penetration": float(ex - EL.sum()), "lmax": self.lmax, "kmax": self.kmax,
                       "basis": "MCBS"}
        jk.finalize()
        out["E_hf_monomers"] = [self.monA.wfn.energy(), self.monB.wfn.energy()]
        out["scs_scales"] = list(self.scs_scales)
        return out
