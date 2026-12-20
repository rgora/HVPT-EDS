"""Open-shell dimer OH...H2O (doublet + singlet): UHF-based EDS with OS/SS/SCS parts.

The multiplicity line of the second fragment (0 2) makes the reference UHF.
Run: python oh_water_uhf.py
"""
import psi4

import edslib

psi4.set_memory("4 GB")
psi4.set_num_threads(4)
psi4.core.set_output_file("oh_water_uhf.out", False)

psi4.set_options({"basis": "aug-cc-pvdz", "scf_type": "df", "mp2_type": "df"})
result = edslib.run(edslib.read_geometry("oh_water.psi4mol"), level="mp2")
print(result.table())
