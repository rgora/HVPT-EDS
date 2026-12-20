"""Penetration energy along a rigid O...O scan of the water dimer (HF and relaxed SCS-MP2 densities).

Monomer B is moved along the O...O axis; the penetration energy (exact - CAMM up to R^-5, monomer basis)
falls off much faster than the electrostatic energy itself.
Run: python penetration_scan.py
"""
import numpy as np
import psi4

import edslib
from edslib.result import HARTREE2KCAL

SHIFTS = (-0.2, 0.0, 0.25, 0.5, 1.0, 2.0)      # Angstrom, relative to water.psi4mol
BASIS = "aug-cc-pvdz"

psi4.set_memory("4 GB")
psi4.set_num_threads(4)
psi4.core.set_output_file("penetration_scan.out", False)

psi4.set_options({"basis": BASIS, "scf_type": "df", "mp2_type": "df"})
base = edslib.Dimer.from_psi4(edslib.read_geometry("water.psi4mol"))
oA, oB = np.array(base.A.atoms[0][1:]), np.array(base.B.atoms[0][1:])
u = (oB - oA) / np.linalg.norm(oB - oA)

print(f"{'R(O..O)/A':>10s}{'E(EL,10)':>11s}{'exact HF':>11s}{'pen HF':>10s}{'exact SCS':>11s}{'pen SCS':>10s}  kcal/mol")
for s in SHIFTS:
    d = edslib.Dimer(base.A, edslib.Fragment([(sym, *(np.array(xyz) + s * u)) for sym, *xyz in base.B.atoms]))
    calc = edslib.EDSCalculation(d)
    calc.scf()
    calc.hf()
    calc.mp2()
    m = calc.multipole_electrostatics(levels=("hf", "scs-mp2"))
    k = HARTREE2KCAL
    print(f"{np.linalg.norm(oB - oA) + s:10.3f}{calc.components['E(EL,10)'] * k:11.3f}"
          f"{m['hf']['exact'] * k:11.3f}{m['hf']['penetration'] * k:10.3f}"
          f"{m['scs-mp2']['exact'] * k:11.3f}{m['scs-mp2']['penetration'] * k:10.3f}")
