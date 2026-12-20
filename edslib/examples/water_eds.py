"""Full EDS (HF + MP2, OS/SS/SCS) and CAMM electrostatics for the water dimer, as a Psi4 method.

Exact integrals (SCF_TYPE PK, MP2_TYPE CONV): the HF and MP2-level terms reproduce GAMESS EDS (SCS=.T.) to
about 1e-8 Eh.  Every component is also stored in a Psi4 variable (EDS ... ENERGY).
Run: python water_eds.py   (about 2 min on 4 cores)
"""
import psi4

import edslib

psi4.set_memory("4 GB")
psi4.set_num_threads(4)
psi4.core.set_output_file("water_eds.out", False)

dimer = edslib.read_geometry("water.psi4mol")        # psi4.geometry() of the file: two fragments, --
psi4.set_options({"basis": "aug-cc-pvdz", "scf_type": "pk", "mp2_type": "conv"})
e = psi4.energy("eds-scs-mp2", camm=True)
print(f"DE(SCS-MP2) = {e:.10f} Eh")
for name in ("EDS ELST10 ENERGY", "EDS DISP20 SCS ENERGY", "EDS SCS-MP2 PENETRATION ENERGY"):
    print(f"{name:32s}{psi4.variable(name):16.10f}")
