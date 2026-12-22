"""Run UHF-based EDS for HO2...H2O from a Psi4 molecule file.

Run from the directory containing ho2_water.psi4mol: python ho2_water.py
"""
import psi4

import edslib

psi4.set_memory("4 GB")
psi4.set_num_threads(2)
psi4.core.set_output_file("ho2_water.out", False)
psi4.set_options({"basis": "aug-cc-pvdz", "scf_type": "df", "mp2_type": "df"})

molecule = edslib.read_geometry("ho2_water.psi4mol")
result = edslib.run(molecule, level="mp2")
print(result.table())
result.to_json("ho2_water.json")
