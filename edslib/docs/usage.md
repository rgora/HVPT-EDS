Installation and usage {#usage}
======================

Installation
------------

Psi4 is installed from conda-forge; edslib itself is a pure Python package.

~~~{.sh}
conda env create -f environment.yml        # or: conda create -n edslib -c conda-forge psi4 python=3.12 pytest
conda activate edslib
pip install .                              # or: pip install -e . for development
pytest -m "not slow" tests                 # about 1 min on 4 cores
~~~

Input geometry
--------------

An xyz file whose comment line gives the number of atoms of monomer A (`nA=`) and, optionally, the charges
(`chA=`, `chB=`) and multiplicities (`mA=`, `mB=`):

~~~
5
oh-water nA=3 mB=2
O   0.1316968225  -0.0350975100  -0.0001441987
...
~~~

Command line
------------

~~~{.sh}
edslib dimer.xyz --basis aug-cc-pvdz --scf-type df --threads 4 --memory "8 GB" --camm --json dimer.json
~~~

`--level hf` stops after the HF terms and E(DS,20); `--reference rhf|uhf|auto`; `--scf-type pk|direct|df`.

Python
------

~~~{.py}
import psi4, edslib

psi4.set_memory("8 GB")
psi4.set_num_threads(4)
calc = edslib.EDSCalculation(edslib.read_xyz("dimer.xyz"), basis="aug-cc-pvdz", scf_type="df", ints="df")
calc.scf()                       # dimer and monomers in the dimer basis
calc.hf()                        # E(EL,10), DE(HL), E(EX,HL), DE(DEL,HF), DE(HF)
calc.dispersion()                # E(DS,20) OS/SS/SCS
calc.mp2()                       # E(MP,2), E(EL,R,12), DE(EX-DEL,2), DE(MP2) with OS/SS/SCS
calc.multipole_electrostatics()  # CAMM E_el,MTP, exact electrostatics, penetration (MCBS)
result = calc.result()
print(result.table())
result.to_json("dimer.json")
~~~

`edslib.run_eds(dimer, ...)` runs the same steps in one call. Intermediate objects (wavefunctions, DF
factors, potentials) stay on the edslib.calc.EDSCalculation object.

Options that matter
-------------------

| Option | Values | Effect |
|---|---|---|
| `scf_type` | `pk`, `direct`, `df` | exact or density-fitted SCF |
| `ints` | `auto`, `exact`, `df` | integrals for E(DS,20) and MP2 terms; `auto` = exact for exact SCF and at most 150 basis functions |
| `scs_scales` | `(c_OS, c_SS)` | factors of the `…SCS` components, default (6/5, 1/3) |
| `reference` | `auto`, `rhf`, `uhf` | `auto`: RHF for two singlets, otherwise UHF |
| `df_memory` | bytes | memory for DFHelper; default half of Psi4's memory |

Cost and limits
---------------

MP2 and E(DS,20) scale as O(o² v² Q); memory Q·o·v plus blocks, disk Q·n² (AO factors, if not in core) and
Q·v². A nucleobase pair in aug-cc-pVDZ takes about 12 min and 10 GB on 4 cores. Calculations run on one node
(OpenMP and threaded BLAS). Not implemented: frozen core in the MP2-level terms, more than two monomers,
CAMM for open-shell monomers.
