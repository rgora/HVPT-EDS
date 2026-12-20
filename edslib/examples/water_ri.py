"""EDS with density fitting in the SCF and RI for E(DS,20) and the MP2-level terms (the route for large dimers).

Step by step with EDSCalculation; the settings are the Psi4 options.
Run: python water_ri.py   (seconds)
"""
import psi4

import edslib

psi4.set_memory("4 GB")
psi4.set_num_threads(4)
psi4.core.set_output_file("water_ri.out", False)

dimer = edslib.read_geometry("water.psi4mol")
psi4.set_options({"basis": "aug-cc-pvdz", "scf_type": "df", "mp2_type": "df"})
calc = edslib.EDSCalculation(dimer)
calc.scf()
calc.hf()
calc.dispersion()
calc.mp2()
c = calc.components
print(calc.result().table())
print(f"\nSCS-MP2 interaction energy: {c['DE(MP2)SCS'] * edslib.result.HARTREE2KCAL:.3f} kcal/mol")
