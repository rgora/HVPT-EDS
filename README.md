# HVPT-EDS

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25460059.svg)](https://doi.org/10.5281/zenodo.25460059)

Hybrid variational–perturbational interaction-energy decomposition (EDS). The method partitions HF
interaction energies into electrostatics, Heitler–London exchange and delocalisation, and resolves MP2
correlation into the correlation correction to electrostatics (EL12), direct dispersion and a residual
contribution, with optional spin-component scaling (SCS) and RI.

The repository serves two separate implementations:

| | edslib | EDS in GAMESS US |
|---|---|---|
| What | independent pure-Python implementation on Psi4 | integration of EDS into GAMESS (Fortran) |
| Source | public, in [`edslib/`](edslib/README.md) | patch from the author on request, for holders of a GAMESS licence; not in this repository |
| Scope | HF and MP2 dimer partition (RHF, UHF), SCS, RI, CAMM electrostatics and penetration | HF and MP2 partition, many-body terms, environment models, SCS and RI |
| Licence | LGPL-3.0-or-later (`edslib/COPYING.LESSER`) | GAMESS licence; helper scripts here: LGPL-3.0-or-later ([COPYING.LESSER](COPYING.LESSER)) |

# edslib: EDS on Psi4

[`edslib/`](edslib/README.md) contains an independent pure-Python implementation of EDS on top of
[Psi4](https://psicode.org). It gives the HF-level components and, at the MP2 level, E(EL,R,12), E(DS,20)
and DE(EX-DEL,2) with opposite-spin, same-spin and SCS parts, for RHF and UHF references, with density
fitting (RI), and CAMM multipole electrostatics with the penetration energy. It does not need GAMESS; its
tests compare it with GAMESS EDS, GAMESS RI-EDS and Psi4 SAPT0. Documentation: [`edslib/README.md`](edslib/README.md),
the pages in [`edslib/docs/`](edslib/docs/mainpage.md) and the HTML documentation at <https://rgora.github.io/HVPT-EDS/>.

```bash
conda create -n edslib -c conda-forge "psi4>=1.11" python=3.12
conda activate edslib
pip install "git+https://github.com/rgora/HVPT-EDS.git#subdirectory=edslib"
edslib dimer.psi4mol --basis aug-cc-pvdz --scf-type df --camm     # Psi4 molecule block, -- between monomers
```

The whole repository, edslib and the helper scripts, is distributed under the GNU LGPL version 3 or later
([COPYING.LESSER](COPYING.LESSER), [COPYING](COPYING)); the helper scripts were GPL-2.0-or-later before v1.0.1.

## EDS and SAPT tutorial

[Work through water, HO₂–water and benzene-stacking scans](edslib/tutorials/README.md),
with an executed Jupyter notebook, Matplotlib figures, numerical checks and a
[Google Colab option](https://colab.research.google.com/github/rgora/HVPT-EDS/blob/main/edslib/tutorials/EDS_and_SAPT_distance_scans.ipynb).
The [rendered lesson](https://rgora.github.io/HVPT-EDS/tutorials/eds-sapt/) includes component and x-range controls, plus SCS-MP2 comparisons with response SAPT(DFT).

# EDS in GAMESS US

## Documentation

- [Theory](docs/Theory.md): definitions, many-body terms, SCS-MP2 and RI-MP2.
- [Tutorial](docs/Tutorial.md): prepare a water-dimer input, run EDS and export tables.
- [User manual](docs/Manual.md): fragment input, keywords, interpretation and validation.
- [Installation and patch access](docs/Installation.md): obtain GAMESS, apply the received patch and rebuild.
- [References](docs/References.md): method papers, software citation and selected applications.

The same documentation is available in the [project wiki](https://github.com/rgora/HVPT-EDS/wiki).

## EDS integration patch

An integration patch for **GAMESS US 15 JUL 2024 R2 Patch 1** is available on
request from [Robert W. Góra](mailto:robert.gora@pwr.edu.pl) to users holding a
valid GAMESS licence. Obtain the matching GAMESS source independently through
the [official registration process](https://www.msg.chem.iastate.edu/GAMESS/download/register/).
The patch requires that source tree; a binary installation is insufficient.
Specify whether the optional SCS/RI update is needed when requesting it.

Public release of the patch is pending a response from the GAMESS maintainers.
This repository does not contain GAMESS source or the integration patch.
[Installation instructions](docs/Installation.md) explain how to apply the patch
received from the author, configure the build and verify the resulting program.

## Helper scripts

`xyz2eds.py` prepares GAMESS inputs from XYZ geometries and a local `gamess.tmpl`.
`geds.py` exports EDS output tables as text, CSV or LaTeX. Both require Python 3
and NumPy. The [tutorial](docs/Tutorial.md) gives working commands and describes
the limitations of the historical parser. The existing example inputs and logs
illustrate the workflow; their old energies are not current-build references.

The helper scripts are distributed under the GNU LGPL version 3 or later ([COPYING.LESSER](COPYING.LESSER)).
Their licence does not grant rights to the separate GAMESS software.

## Finite-field properties

[FF.py](https://github.com/rgora/FF.py) prepares independent-field calculations
and aggregates energies/dipoles for numerical derivatives, including
interaction-induced properties. See the [finite-field workflow](docs/Tutorial.md#independent-finite-field-calculations-with-ffpy)
and its [theory](https://github.com/rgora/FF.py/blob/master/Theory.md) for formulas
and current implementation limitations. GAMESS also provides native finite-field
calculations.

# Support

Contact [Robert W. Góra](mailto:robert.gora@pwr.edu.pl) with the GAMESS release,
EDS patch revision and a minimal input when reporting an issue with EDS in GAMESS.
Report edslib issues on GitHub with the edslib and Psi4 versions and a minimal input.
