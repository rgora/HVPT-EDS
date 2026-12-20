# Installation and usage

Installation
------------

Psi4 is installed from conda-forge; edslib itself is a pure Python package.

```sh
conda env create -f environment.yml        # or: conda create -n edslib -c conda-forge psi4 python=3.12 pytest
conda activate edslib
pip install .                              # or: pip install -e . for development
pytest -m "not slow" tests                 # about 1 min on 4 cores
```

Input geometry
--------------

The dimer is a Psi4 molecule with the two monomers separated by `--`, each with its own charge and
multiplicity line, as for SAPT in Psi4. The reference follows from the multiplicities: RHF for two singlets,
otherwise UHF. A geometry file (`.psi4mol` in the examples) holds the same block:

```
# OH(doublet)...H2O
0 1
O     0.1316968225   -0.0350975100   -0.0001441987
H     1.0872348658    0.1020705618   -0.0000402920
H    -0.2399098472    0.8479059355    0.0000086295
--
0 2
O     3.0160306958    0.1235572426    0.0001033225
H     3.3642874604   -0.7900000000    0.0000000000
units angstrom
symmetry c1
no_reorient
no_com
```

`edslib.read_geometry(path)` reads it into `psi4.geometry`; ghost atoms are not allowed (edslib adds them).

Psi4 input
----------

`import edslib` adds three methods to `psi4.energy()`:

| Method | Computes | Returns (`CURRENT ENERGY`) |
|---|---|---|
| `eds-hf` | E(EL,10), DE(HL), E(EX,HL), DE(DEL,HF), DE(HF) and E(DS,20) | DE(HF) |
| `eds-mp2` | in addition E(MP,2), E(EL,R,12), DE(EX-DEL,2), DE(MP2), with OS, SS and SCS parts | DE(MP2) |
| `eds-scs-mp2` | the same as `eds-mp2` | DE(SCS-MP2) |

```python
import psi4, edslib

psi4.set_memory("8 GB")
psi4.set_num_threads(4)
dimer = edslib.read_geometry("dimer.psi4mol")          # or psi4.geometry("""...""")
psi4.set_options({"basis": "aug-cc-pvdz", "scf_type": "df", "mp2_type": "df"})
e = psi4.energy("eds-scs-mp2", camm=True)             # camm: CAMM electrostatics and penetration
# camm=True, lmax=6: complete series up to R^-7; camm=True, kmax=4: all interactions of moments up to hexadecapoles
print(psi4.variable("EDS DISP20 SCS ENERGY"))
```

The same lines work in a Psi4 input file (`psi4 input.dat`). The table of components goes to the Psi4
output file.

Psi4 options
------------

| Option | Values | Effect |
|---|---|---|
| `BASIS` | any orbital basis | dimer-centred basis of all components |
| `SCF_TYPE` | `PK`, `DIRECT`, `DF` | exact or density-fitted SCF |
| `MP2_TYPE` | `DF`, `CONV` | RI (with `DF_BASIS_MP2`, default `<basis>-ri`) or exact four-index integrals for E(DS,20) and the MP2-level terms |
| `MP2_OS_SCALE`, `MP2_SS_SCALE` | numbers | factors of the `…SCS` components, default 6/5 and 1/3 |
| `REFERENCE` | `RHF`, `UHF` | only if set: overrides the choice from the multiplicities (`UHF` for singlets is allowed) |
| `FREEZE_CORE` | `TRUE`, `FALSE` | frozen core in E(DS,20) (not implemented for the MP2-level terms) |
| `E_CONVERGENCE`, `D_CONVERGENCE` | numbers | edslib uses at most 1e-10; tighter settings are kept |

edslib sets these options only for its own SCF runs and restores them afterwards.

Psi4 variables
--------------

Every component is stored as a global variable and on the returned wavefunction (`return_wfn=True` gives
the dimer SCF wavefunction):

| Component | Variable |
|---|---|
| E(EL,10) | `EDS ELST10 ENERGY` |
| DE(HL), E(EX,HL) | `EDS HL ENERGY`, `EDS EXCH HL ENERGY` |
| DE(DEL,HF), DE(HF) | `EDS DEL HF ENERGY`, `EDS HF TOTAL ENERGY` |
| E(MP,2) | `EDS MP2 CORRELATION ENERGY` |
| E(EL,R,12) | `EDS ELST12 RESP ENERGY` |
| E(DS,20) | `EDS DISP20 ENERGY` |
| DE(EX-DEL,2) | `EDS EXCH-DEL2 ENERGY` |
| DE(MP2), DE(SCS-MP2) | `EDS MP2 TOTAL ENERGY`, `EDS SCS-MP2 TOTAL ENERGY` |

Spin parts insert `OS`, `SS` or `SCS` before `ENERGY`, e.g. `EDS DISP20 OS ENERGY`. With `camm=True`, for
each level `L` of `HF`, `MP2`, `SCS-MP2`: `EDS L ELST MTP ENERGY` (up to R^-5), `EDS L ELST MCBS ENERGY` (exact,
monomer basis) and `EDS L PENETRATION ENERGY`. `EDS CAMM LMAX` and `EDS CAMM KMAX` record the truncation (`lmax`, `kmax`; see
the theory page). `EDS HF INTERACTION ENERGY` (or `MP2`, `SCS-MP2`) holds the
returned energy.

Command line
------------

```sh
edslib dimer.psi4mol --basis aug-cc-pvdz --scf-type df --mp2-type df --threads 4 --memory "8 GB" --camm --json dimer.json
```

`--level hf|mp2|scs-mp2`; `--lmax`, `--kmax` (CAMM truncation); `--reference rhf|uhf` (default from the multiplicities); `--scf-type pk|direct|df`;
`--mp2-type df|conv`.

Python
------

`edslib.run(molecule, level="mp2", camm=False, ri=None)` runs EDS with the current Psi4 options, stores the
variables and returns an edslib.result.EDSResult (`table()`, `to_json()`); `ri=True`/`False` is a shortcut for
`mp2_type`. Step by step, with access to intermediate objects (wavefunctions, DF factors, potentials):

```python
calc = edslib.EDSCalculation(dimer)        # settings from the Psi4 options; keyword arguments override them
calc.scf()                       # dimer and monomers in the dimer basis
calc.hf()                        # E(EL,10), DE(HL), E(EX,HL), DE(DEL,HF), DE(HF)
calc.dispersion()                # E(DS,20) OS/SS/SCS
calc.mp2()                       # E(MP,2), E(EL,R,12), DE(EX-DEL,2), DE(MP2) with OS/SS/SCS
calc.multipole_electrostatics()  # CAMM E_el,MTP, exact electrostatics, penetration (MCBS)
result = calc.result()
print(result.table())
result.to_json("dimer.json")
```

Keyword arguments of EDSCalculation (`basis`, `scf_type`, `mp2_type`, `reference`, `scs_scales`,
`freeze_core`, `e_convergence`, `d_convergence`, `df_memory`) override the Psi4 options for that
calculation only; `df_memory` (bytes, default half of Psi4's memory) is the DFHelper budget.

Cost and limits
---------------

MP2 and E(DS,20) scale as O(o² v² Q); memory Q·o·v plus blocks, disk Q·n² (AO factors, if not in core) and
Q·v². A nucleobase pair in aug-cc-pVDZ takes about 12 min and 10 GB on 4 cores. Calculations run on one node
(OpenMP and threaded BLAS). Not implemented: frozen core in the MP2-level terms, more than two monomers,
CAMM for open-shell monomers.
