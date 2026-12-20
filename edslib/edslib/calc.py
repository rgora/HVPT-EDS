# SPDX-License-Identifier: LGPL-3.0-or-later
# Copyright (C) 2026 Robert W. Gora
"""EDSCalculation: one EDS (+ CAMM electrostatics) calculation for a dimer, step by step.

    dimer = psi4.geometry(open("dimer.psi4mol").read())   # two fragments separated by --, as for SAPT
    psi4.set_options({"basis": "aug-cc-pvdz", "scf_type": "df", "mp2_type": "df"})
    calc = EDSCalculation(dimer)
    result = calc.run(level="mp2", camm=True)         # or: calc.scf(); calc.hf(); calc.dispersion(); ...

The settings come from the Psi4 options (see EDSCalculation); keyword arguments override them for this
calculation.  Intermediate objects (SCF wavefunctions, JK, DF factors, potentials) are computed once and
kept as attributes, so that the individual steps can be run, inspected or repeated separately.
"""
from contextlib import contextmanager
import functools

import numpy as np
import psi4
from psi4.driver.p4util import OptionsState

from .df import DFFactors
from .disp import Disp20
from .hf import JKHelper, hf_components
from .mp2 import MP2
from .result import EDSResult
from .system import Dimer

## Convergence that edslib uses at least (tighter Psi4 settings are kept).
CONVERGENCE = 1e-10
## EDSCalculation settings and the Psi4 options they are read from.
SETTINGS = ("basis", "scf_type", "mp2_type", "reference", "scs_scales", "freeze_core", "e_convergence",
            "d_convergence", "df_memory")


def _option(name, module="SCF"):
    """Value of a Psi4 option: the module's own setting if the user gave one, else the global one."""
    if psi4.core.has_option_changed(module, name):
        return psi4.core.get_option(module, name)
    return psi4.core.get_global_option(name)


def psi4_settings():
    """EDS settings from the current Psi4 options (see EDSCalculation for their meaning)."""
    fc = str(psi4.core.get_global_option("FREEZE_CORE")).upper()
    ref = "auto"
    if psi4.core.has_global_option_changed("REFERENCE") or psi4.core.has_option_changed("SCF", "REFERENCE"):
        ref = str(_option("REFERENCE")).lower()
    return {"basis": psi4.core.get_global_option("BASIS").lower(),
            "scf_type": str(_option("SCF_TYPE")).lower(),
            "mp2_type": str(psi4.core.get_global_option("MP2_TYPE")).lower(),
            "reference": ref,
            "scs_scales": (psi4.core.get_global_option("MP2_OS_SCALE"), psi4.core.get_global_option("MP2_SS_SCALE")),
            "freeze_core": fc not in ("FALSE", "0"),
            "e_convergence": min(_option("E_CONVERGENCE"), CONVERGENCE),
            "d_convergence": min(_option("D_CONVERGENCE"), CONVERGENCE),
            "df_memory": None}


## Options also set locally for the SCF module (local settings, e.g. from psi4.energy(), win over globals).
SCF_LOCAL = ("e_convergence", "d_convergence", "scf_type", "reference")


def _with_options(step):
    """Run an EDSCalculation step with the calculation's Psi4 options (restored afterwards)."""
    @functools.wraps(step)
    def wrapper(self, *args, **kwargs):
        with self.options():
            return step(self, *args, **kwargs)
    return wrapper


class EDSCalculation:
    """Variational-perturbational interaction energy decomposition (EDS) for a dimer in the dimer basis.

    molecule: a Psi4 molecule with two fragments separated by ``--`` (each with its charge and multiplicity),
    or an edslib.system.Dimer.  The settings are read from the Psi4 options when the object is made;
    keyword arguments of the same name override them:

    basis:       BASIS.
    scf_type:    SCF_TYPE: 'pk' or 'direct' (exact integrals, for comparison with GAMESS) or 'df'.
    mp2_type:    MP2_TYPE: 'df' (RI for E(DS,20) and the MP2-level terms, psi4 DFHelper with DF_BASIS_MP2,
                 default {basis}-ri) or 'conv' (exact four-index integrals, small systems).
    reference:   REFERENCE if the user set it, otherwise 'auto': RHF when both monomers are singlets, else UHF.
    scs_scales:  (MP2_OS_SCALE, MP2_SS_SCALE), the factors of the ...SCS components (Psi4 and GAMESS EDS
                 defaults 6/5 and 1/3).
    freeze_core: FREEZE_CORE; excludes core orbitals from E(DS,20) (MP2-level terms: not implemented yet).
    e_convergence, d_convergence: SCF convergence, at most 1e-10 (tighter user settings are kept).
    df_memory:   bytes for DFHelper (AO integrals kept in core if they fit, MO factors on disk);
                 default half of psi4's memory.
    options:     further Psi4 options set for the SCF runs of this calculation.
    """

    def __init__(self, molecule, options=None, **overrides):
        unknown = set(overrides) - set(SETTINGS)
        if unknown:
            raise TypeError(f"unknown EDSCalculation settings: {', '.join(sorted(unknown))}")
        dimer = molecule if isinstance(molecule, Dimer) else Dimer.from_psi4(molecule)
        s = psi4_settings()
        s.update(overrides)
        if not s["basis"]:
            raise ValueError("no basis set: set the Psi4 option BASIS or pass basis=")
        mp2_type = s["mp2_type"].lower()
        if mp2_type not in ("df", "conv"):
            raise ValueError("mp2_type must be 'df' or 'conv'")
        reference = s["reference"].lower()
        closed = dimer.A.multiplicity == 1 and dimer.B.multiplicity == 1
        if reference == "auto":
            reference = "rhf" if closed else "uhf"
        if reference not in ("rhf", "uhf"):
            raise ValueError("EDS needs an RHF or UHF reference")
        if reference == "rhf" and not closed:
            raise ValueError("RHF requires closed-shell monomers; use reference='uhf'")
        self.dimer, self.basis_name, self.reference = dimer, s["basis"], reference
        self.scf_type, self.mp2_type = s["scf_type"].lower(), mp2_type
        self.scs_scales = tuple(float(x) for x in s["scs_scales"])
        self.freeze_core, self.df_memory = bool(s["freeze_core"]), s["df_memory"]
        self.psi4_options = {"basis": self.basis_name, "scf_type": self.scf_type, "mp2_type": mp2_type,
                             "e_convergence": s["e_convergence"], "d_convergence": s["d_convergence"],
                             "guess": "sad", "maxiter": 200, "ints_tolerance": 1e-14,
                             "freeze_core": self.freeze_core}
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
        local = dict(self.psi4_options, reference=self.reference)
        for key in SCF_LOCAL:                                   # local SCF settings win over globals
            psi4.core.set_local_option("SCF", key.upper(), local[key])

    @contextmanager
    def options(self):
        """The Psi4 options of this calculation, set for the duration of a step and restored afterwards."""
        stash = OptionsState(*([k.upper()] for k in list(self.psi4_options) + ["reference"]),
                             *(["SCF", k.upper()] for k in SCF_LOCAL))
        self._set_options()
        try:
            yield
        finally:
            stash.restore()

    @_with_options
    def scf(self):
        """SCF for the dimer and for both monomers in the dimer basis."""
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
        """Three-index factors: 'df' (MP2_TYPE DF) or 'exact' (MP2_TYPE CONV)."""
        return "df" if self.mp2_type == "df" else "exact"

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

    @_with_options
    def hf(self):
        """E(EL,10), DE(HL), E(EX,HL), DE(DEL,HF), DE(HF)."""
        if self.wfn is None:
            self.scf()
        comps = hf_components(self.wfn["AB"], self.wfn["A"], self.wfn["B"], self.mol["AB"], self.mol["A"], self.mol["B"])
        self.details.update(comps.pop("_energies"))
        self.potentials = comps.pop("_potentials")
        self.components.update(comps)
        return comps

    @_with_options
    def dispersion(self):
        """E(DS,20) with OS, SS and SCS parts."""
        if self.wfn is None:
            self.scf()
        nfA, nfB = self._nfrozen("A"), self._nfrozen("B")
        comps = Disp20(self.wfn["A"], self.wfn["B"], self.df, nfA, nfB, *self.scs_scales).compute()
        self.details["nfrozen"] = [nfA, nfB]
        self.components.update(comps)
        return comps

    @_with_options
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

    @_with_options
    def multipole_electrostatics(self, levels=None, lmax=None, kmax=None):
        """CAMM electrostatics E_el,MTP, exact electrostatics and penetration.

        Truncation (edslib.camm.resolve_truncation): default the complete series up to R^-5; lmax alone up to
        R^-(lmax+1); kmax alone all interactions of moments up to rank kmax; both: both limits.

        Monomers in their own basis (MCBS), closed-shell monomers only.  levels: any of 'hf', 'mp2',
        'scs-mp2' (default: 'hf', plus 'mp2' and 'scs-mp2' after mp2()).  See edslib.camm."""
        from .camm import MultipoleElectrostatics
        if self.wfn is None:
            self.scf()
        if levels is None:
            levels = ("hf", "mp2", "scs-mp2") if "E(MP,2)" in self.components else ("hf",)
        me = MultipoleElectrostatics(self.mol["AB"], self.wfn["AB"], self.basis_name, ints=self.ints,
                                     scs_scales=self.scs_scales, lmax=lmax, kmax=kmax)
        self.camm = me.compute(levels)
        return self.camm

    def result(self):
        return EDSResult(dict(self.components), self.reference, self.basis_name, self.scf_type,
                         dict(self.details), self.camm)

    @_with_options
    def run(self, level="mp2", dispersion=True, camm=False, lmax=None, kmax=None):
        """level 'hf' (HF terms; E(DS,20) if dispersion), 'mp2' or 'scs-mp2' (full decomposition; the two differ
        only in the energy edslib.psi4_interface returns); camm adds the CAMM multipole electrostatics and
        penetration energy (MCBS) for the densities of that level, truncated by lmax/kmax as in
        multipole_electrostatics."""
        level = level.lower()
        if level not in ("hf", "mp2", "scs-mp2"):
            raise ValueError("level must be 'hf', 'mp2' or 'scs-mp2'")
        self.scf()
        self.hf()
        if dispersion or level != "hf":
            self.dispersion()
        if level != "hf":
            self.mp2()
        if camm:
            self.multipole_electrostatics(lmax=lmax, kmax=kmax)
        self.details["level"] = level
        return self.result()
