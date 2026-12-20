# SPDX-License-Identifier: LGPL-3.0-or-later
# Copyright (C) 2026 Robert W. Gora
"""EDS as Psi4 methods: ``psi4.energy("eds-hf" | "eds-mp2" | "eds-scs-mp2")`` and ``edslib.run``.

``import edslib`` registers the three methods in Psi4.  The dimer is the molecule (two fragments separated by
``--``), the settings are the Psi4 options (see edslib.calc.EDSCalculation), and every component is stored in
a Psi4 variable (global and on the returned wavefunction), named as the SAPT ones, for example
``EDS ELST10 ENERGY``, ``EDS DISP20 OS ENERGY`` or ``EDS SCS-MP2 TOTAL ENERGY``.

    import psi4, edslib
    dimer = psi4.geometry(open("dimer.psi4mol").read())
    psi4.set_options({"basis": "aug-cc-pvdz", "scf_type": "df", "mp2_type": "df"})
    e = psi4.energy("eds-scs-mp2", camm=True)        # DE(SCS-MP2); all components in psi4 variables
"""
import psi4

from .calc import EDSCalculation

## Psi4 variable names (before the spin label and " ENERGY") of the EDS components.
VARIABLE_STEMS = {
    "E(EL,10)": "EDS ELST10",
    "DE(HL)": "EDS HL",
    "E(EX,HL)": "EDS EXCH HL",
    "DE(DEL,HF)": "EDS DEL HF",
    "DE(HF)": "EDS HF TOTAL",
    "E(MP,2)": "EDS MP2 CORRELATION",
    "E(EL,R,12)": "EDS ELST12 RESP",
    "E(DS,20)": "EDS DISP20",
    "DE(EX-DEL,2)": "EDS EXCH-DEL2",
    "DE(MP2)": "EDS MP2 TOTAL",
}
## Energy returned (CURRENT ENERGY) by each method.
RETURNED = {"hf": "DE(HF)", "mp2": "DE(MP2)", "scs-mp2": "DE(MP2)SCS"}
## Labels of the CAMM levels in the variable names.
CAMM_LABEL = {"hf": "HF", "mp2": "MP2", "scs-mp2": "SCS-MP2"}


def variable_name(component):
    """Psi4 variable name of an EDS component key, e.g. 'E(DS,20)OS' -> 'EDS DISP20 OS ENERGY'."""
    if component == "DE(MP2)SCS":
        return "EDS SCS-MP2 TOTAL ENERGY"
    for key, stem in VARIABLE_STEMS.items():
        if component.startswith(key):
            spin = component[len(key):]
            return f"{stem} {spin} ENERGY" if spin else f"{stem} ENERGY"
    raise KeyError(component)


def variables(result):
    """All Psi4 variables (name -> value in hartree) of an EDSResult."""
    out = {variable_name(k): v for k, v in result.components.items()}
    for level, data in (result.camm or {}).items():
        if level in CAMM_LABEL:
            lab = CAMM_LABEL[level]
            out[f"EDS {lab} ELST MTP ENERGY"] = data["E_cum"][-1]
            out[f"EDS {lab} ELST MCBS ENERGY"] = data["exact"]
            out[f"EDS {lab} PENETRATION ENERGY"] = data["penetration"]
            out["EDS CAMM LMAX"], out["EDS CAMM KMAX"] = float(data["lmax"]), float(data["kmax"])
    return out


def run(molecule=None, level="mp2", camm=False, ri=None, lmax=None, kmax=None, **overrides):
    """Run EDS on a Psi4 molecule (default: the active one) with the current Psi4 options.

    level: 'hf', 'mp2' or 'scs-mp2'; camm: CAMM electrostatics and penetration, truncated by lmax (complete
    series up to R^-(lmax+1), default R^-5) and/or kmax (rank of the atomic moments); ri: shortcut for
    mp2_type 'df' (True) or 'conv' (False); further keyword arguments override the Psi4 options as in
    EDSCalculation.  Stores the Psi4 variables and returns the edslib.result.EDSResult."""
    if molecule is None:
        molecule = psi4.core.get_active_molecule()
    if ri is not None:
        overrides["mp2_type"] = "df" if ri else "conv"
    calc = EDSCalculation(molecule, **overrides)
    result = calc.run(level=level, camm=camm, lmax=lmax, kmax=kmax)
    _store(result, calc.wfn["AB"], level)
    return result


def _store(result, wfn, level):
    for name, value in variables(result).items():
        psi4.core.set_variable(name, value)
        wfn.set_variable(name, value)
    e = result.components[RETURNED[level]]
    for name in ("CURRENT ENERGY", f"EDS {CAMM_LABEL[level]} INTERACTION ENERGY"):
        psi4.core.set_variable(name, e)
        wfn.set_variable(name, e)


def _procedure(level):
    def run_eds(name, **kwargs):
        molecule = kwargs.pop("molecule", None) or psi4.core.get_active_molecule()
        camm = kwargs.pop("camm", False)
        lmax, kmax = kwargs.pop("lmax", None), kwargs.pop("kmax", None)
        calc = EDSCalculation(molecule)
        psi4.core.print_out(f"\n  ==> EDS ({name}): Hybrid variational-perturbational decomposition <==\n\n")
        result = calc.run(level=level, camm=camm, lmax=lmax, kmax=kmax)
        psi4.core.print_out("\n" + result.table() + "\n\n")
        wfn = calc.wfn["AB"]
        _store(result, wfn, level)
        return wfn
    run_eds.__name__ = f"run_eds_{level.replace('-', '_')}"
    return run_eds


def register():
    """Add eds-hf, eds-mp2 and eds-scs-mp2 to psi4.energy() (done on import edslib)."""
    table = psi4.driver.procedures["energy"]
    for level in ("hf", "mp2", "scs-mp2"):
        table[f"eds-{level}"] = _procedure(level)
