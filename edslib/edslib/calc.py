# SPDX-License-Identifier: LGPL-3.0-or-later
# Copyright (C) 2026 Robert W. Gora
"""EDSCalculation: one EDS (+ CAMM electrostatics) calculation for a dimer, step by step.

    calc = EDSCalculation(read_xyz("dimer.xyz"), basis="aug-cc-pvdz", scf_type="df")
    result = calc.run(level="mp2", camm=True)         # or: calc.scf(); calc.hf(); calc.dispersion(); ...

Intermediate objects (SCF wavefunctions, JK, DF factors, potentials) are computed once and kept as
attributes, so that the individual steps can be run, inspected or repeated separately.
"""
import numpy as np
import psi4

from .df import DFFactors
from .disp import Disp20
from .hf import JKHelper, hf_components
from .mp2 import MP2
from .result import EDSResult
from .system import Dimer


class EDSCalculation:
    """Variational-perturbational interaction energy decomposition (EDS) for a dimer in the dimer basis.

    reference: 'rhf', 'uhf' or 'auto' (RHF when both monomers are singlets, otherwise UHF).
    scf_type:  'pk' or 'direct' (exact integrals, for comparison with GAMESS) or 'df'.
    ints:      three-index factors for E(DS,20) and MP2: 'df' (psi4 DFHelper with the RI basis,
               DF_BASIS_MP2, default {basis}-ri), 'exact' (small systems only) or 'auto' (exact for exact SCF
               and at most 150 basis functions, else df).
    scs_scales: (opposite-spin, same-spin) factors for the ...SCS components (GAMESS EDS defaults).
    freeze_core: exclude core orbitals from E(DS,20) (MP2-level terms: not implemented yet).
    df_memory:  bytes for DFHelper (AO integrals kept in core if they fit, MO factors on disk);
                default half of psi4's memory.
    """

    def __init__(self, dimer: Dimer, basis="aug-cc-pvdz", reference="auto", scf_type="pk", ints="auto",
                 e_convergence=1e-10, d_convergence=1e-10, scs_scales=(6 / 5, 1 / 3), freeze_core=False,
                 df_memory=None, options=None):
        if reference == "auto":
            reference = "rhf" if dimer.A.multiplicity == 1 and dimer.B.multiplicity == 1 else "uhf"
        reference = reference.lower()
        if reference == "rhf" and (dimer.A.multiplicity != 1 or dimer.B.multiplicity != 1):
            raise ValueError("RHF requires closed-shell monomers; use reference='uhf'")
        self.dimer, self.basis_name, self.reference = dimer, basis, reference
        self.scf_type, self.ints_request = scf_type, ints
        self.scs_scales, self.freeze_core, self.df_memory = tuple(scs_scales), freeze_core, df_memory
        self.psi4_options = {"basis": basis, "scf_type": scf_type, "e_convergence": e_convergence,
                             "d_convergence": d_convergence, "guess": "sad", "maxiter": 200,
                             "ints_tolerance": 1e-14, "freeze_core": freeze_core}
        if options:
            self.psi4_options.update(options)
        self.components, self.details = {}, {"scs_scales": list(self.scs_scales)}
        self.wfn = None
        self._df = None
        self.camm = None

    # ------------------------------------------------------------------ setup

    def _set_options(self):
        psi4.set_options(self.psi4_options)
        psi4.set_options({"reference": self.reference})

    def scf(self):
        """SCF for the dimer and for both monomers in the dimer basis."""
        self._set_options()
        self.mol = dict(zip(("AB", "A", "B"), self.dimer.molecules()))
        self.wfn = {}
        for key in ("AB", "A", "B"):
            _, self.wfn[key] = psi4.energy("scf", molecule=self.mol[key], return_wfn=True)
        return self.wfn

    @property
    def nbf(self):
        return self.wfn["AB"].basisset().nbf()

    @property
    def ints(self):
        if self.ints_request != "auto":
            return self.ints_request
        exact_scf = self.scf_type.lower() in ("pk", "direct", "out_of_core")
        return "exact" if exact_scf and self.nbf <= 150 else "df"

    @property
    def df(self):
        """Three-index factors in the dimer basis (built on first use)."""
        if self._df is None:
            aux = None
            if self.ints == "df":
                aux = psi4.core.BasisSet.build(self.mol["AB"], "DF_BASIS_MP2",
                                               psi4.core.get_global_option("DF_BASIS_MP2"), "RIFIT", self.basis_name)
            self._df = DFFactors(self.wfn["AB"].basisset(), aux, ints=self.ints, memory_bytes=self.df_memory)
            self.details["ints"] = self.ints
        return self._df

    def _nfrozen(self, key):
        return self.wfn[key].basisset().n_frozen_core() if self.freeze_core else 0

    # ------------------------------------------------------------------ steps

    def hf(self):
        """E(EL,10), DE(HL), E(EX,HL), DE(DEL,HF), DE(HF)."""
        if self.wfn is None:
            self.scf()
        comps = hf_components(self.wfn["AB"], self.wfn["A"], self.wfn["B"], self.mol["AB"], self.mol["A"], self.mol["B"])
        self.details.update(comps.pop("_energies"))
        self.potentials = comps.pop("_potentials")
        self.components.update(comps)
        return comps

    def dispersion(self):
        """E(DS,20) with OS, SS and SCS parts."""
        if self.wfn is None:
            self.scf()
        nfA, nfB = self._nfrozen("A"), self._nfrozen("B")
        comps = Disp20(self.wfn["A"], self.wfn["B"], self.df, nfA, nfB, *self.scs_scales).compute()
        self.details["nfrozen"] = [nfA, nfB]
        self.components.update(comps)
        return comps

    def mp2(self):
        """E(MP,2), E(EL,R,12) (relaxed MP2 monomer densities), DE(EX-DEL,2), DE(MP2), with OS/SS/SCS parts.

        E(EL,R,12) = Tr dD_A (V_B + J[D_B]) + Tr dD_B (V_A + J[D_A]), linear in the relaxed MP2 density
        corrections dD as in GAMESS EDS."""
        if "DE(HF)" not in self.components:
            self.hf()
        if "E(DS,20)" not in self.components:
            self.dispersion()
        if self.freeze_core:
            raise NotImplementedError("MP2-level terms with frozen core are not implemented yet")
        jk = JKHelper(self.wfn["AB"]).jk
        e2, dens = {}, {}
        for key in ("A", "B"):
            e2[key], parts = MP2(self.wfn[key], self.df).relaxed_densities(jk)
            dens[key] = {p: parts[p]["alpha"] + parts[p]["beta"] for p in ("OS", "SS")}
        e2["AB"] = MP2(self.wfn["AB"], self.df).energy()
        jk.finalize()
        self.mp2_density_corrections = dens

        c, out = self.components, {}
        cos, css = self.scs_scales
        for p in ("OS", "SS"):
            out["E(MP,2)" + p] = e2["AB"][p] - e2["A"][p] - e2["B"][p]
            out["E(EL,R,12)" + p] = (np.vdot(dens["A"][p], self.potentials["B"])
                                     + np.vdot(dens["B"][p], self.potentials["A"]))
            out["E(DS,20)" + p] = c["E(DS,20)" + p]
        for k in ("E(MP,2)", "E(EL,R,12)", "E(DS,20)"):
            out[k] = out[k + "OS"] + out[k + "SS"]
            out[k + "SCS"] = cos * out[k + "OS"] + css * out[k + "SS"]
        for suffix in ("", "OS", "SS", "SCS"):
            out["DE(EX-DEL,2)" + suffix] = (out["E(MP,2)" + suffix] - out["E(EL,R,12)" + suffix]
                                            - out["E(DS,20)" + suffix])
        out["DE(MP2)"] = c["DE(HF)"] + out["E(MP,2)"]
        out["DE(MP2)SCS"] = c["DE(HF)"] + out["E(MP,2)SCS"]
        out = {k: float(v) for k, v in out.items()}
        self.components.update(out)
        return out

    def multipole_electrostatics(self, levels=None, lmax=4):
        """CAMM electrostatics E_el,MTP (R^-1 ... R^-(lmax+1)), exact electrostatics and penetration.

        Monomers in their own basis (MCBS), closed-shell monomers only.  levels: any of 'hf', 'mp2',
        'scs-mp2' (default: 'hf', plus 'mp2' and 'scs-mp2' after mp2()).  See edslib.camm."""
        from .camm import MultipoleElectrostatics
        if self.wfn is None:
            self.scf()
        if levels is None:
            levels = ("hf", "mp2", "scs-mp2") if "E(MP,2)" in self.components else ("hf",)
        me = MultipoleElectrostatics(self.mol["AB"], self.wfn["AB"], self.basis_name, ints=self.ints,
                                     scs_scales=self.scs_scales, lmax=lmax)
        self.camm = me.compute(levels)
        self._set_options()
        return self.camm

    def result(self):
        return EDSResult(dict(self.components), self.reference, self.basis_name, self.scf_type,
                         dict(self.details), self.camm)

    def run(self, level="mp2", dispersion=True, camm=False):
        """level 'hf' (HF terms; E(DS,20) if dispersion) or 'mp2' (full decomposition); camm adds the CAMM
        multipole electrostatics and penetration energy (MCBS) for the densities of that level."""
        level = level.lower()
        if level not in ("hf", "mp2"):
            raise ValueError("level must be 'hf' or 'mp2'")
        self.scf()
        self.hf()
        if dispersion or level == "mp2":
            self.dispersion()
        if level == "mp2":
            self.mp2()
        if camm:
            self.multipole_electrostatics()
        return self.result()
