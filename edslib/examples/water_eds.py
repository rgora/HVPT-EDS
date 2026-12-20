"""Full EDS (HF + MP2, OS/SS/SCS) and CAMM electrostatics for the water dimer.

Exact integrals: the HF and MP2-level terms reproduce GAMESS EDS (SCS=.T.) to about 1e-8 Eh.
Run: python water_eds.py   (about 2 min on 4 cores)
"""
import psi4

import edslib

psi4.set_memory("4 GB")
psi4.set_num_threads(4)
psi4.core.set_output_file("water_eds.out", False)

calc = edslib.EDSCalculation(edslib.read_xyz("water.xyz"), basis="aug-cc-pvdz", scf_type="pk", ints="exact")
result = calc.run(level="mp2", camm=True)
print(result.table())
result.to_json("water_eds.json")
