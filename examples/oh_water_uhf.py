"""Open-shell dimer OH...H2O (doublet + singlet): UHF-based EDS with OS/SS/SCS parts.

The xyz comment line sets the multiplicity of monomer B (mB=2); reference='auto' selects UHF.
Run: python oh_water_uhf.py
"""
import psi4

import edslib

psi4.set_memory("4 GB")
psi4.set_num_threads(4)
psi4.core.set_output_file("oh_water_uhf.out", False)

result = edslib.run_eds(edslib.read_xyz("oh_water.xyz"), basis="aug-cc-pvdz", scf_type="df", disp_ints="df")
print(result.table())
