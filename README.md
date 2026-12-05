# HVPT-EDS

Hybrid variational–perturbational interaction-energy decomposition (EDS) for
GAMESS US, with public helper scripts, documentation and illustrative examples.
The method partitions HF interaction energies into electrostatics, Heitler–London
exchange and delocalisation, and resolves RHF/MP2 correlation into EL12, direct
dispersion and a residual contribution. Many-body and environment calculations
are described in the documentation.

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

The helper scripts are distributed under their existing [licence](LICENSE).
Their licence does not grant rights to the separate GAMESS software.

## Finite-field properties

[FF.py](https://github.com/rgora/FF.py) prepares independent-field calculations
and aggregates energies/dipoles for numerical derivatives, including
interaction-induced properties. See the [finite-field workflow](docs/Tutorial.md#independent-finite-field-calculations-with-ffpy)
and its [theory](https://github.com/rgora/FF.py/blob/master/Theory.md) for formulas
and current implementation limitations. GAMESS also provides native finite-field
calculations.

## Support

Contact [Robert W. Góra](mailto:robert.gora@pwr.edu.pl) with the GAMESS release,
EDS patch revision and a minimal input when reporting an issue.
