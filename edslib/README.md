# edslib

Hybrid variational–perturbational decomposition of the interaction energy (EDS) at the HF and MP2 levels,
with spin-component scaling (SCS) and density fitting (RI), implemented on top of
[Psi4](https://psicode.org) as a pure Python package (Psi4 + NumPy, no compilation).

For a dimer in the dimer-centred basis set, edslib gives

| Component | Meaning |
|---|---|
| `E(EL,10)` | electrostatics of the unperturbed monomer HF charge distributions |
| `DE(HL)` | Heitler–London interaction energy |
| `E(EX,HL)` | HL exchange, `DE(HL) − E(EL,10)` |
| `DE(DEL,HF)` | delocalisation, `DE(HF) − DE(HL)` |
| `DE(HF)` | counterpoise-corrected HF interaction energy |
| `E(DS,20)` | second-order dispersion from the monomer HF orbitals |
| `E(EL,R,12)` | correlation correction to electrostatics from relaxed MP2 monomer densities |
| `E(MP,2)` | MP2 correlation part of the interaction energy |
| `DE(EX-DEL,2)` | `E(MP,2) − E(EL,R,12) − E(DS,20)` |
| `DE(MP2)` | `DE(HF) + E(MP,2)` |

for RHF and UHF references. Every MP2-level term is also given as its opposite-spin (`…OS`), same-spin
(`…SS`) and spin-component-scaled (`…SCS`, 6/5·OS + 1/3·SS by default) part. In addition, CAMM multipole
electrostatics (R^-1 … R^-5), the exact electrostatics of the same charge distributions and the penetration
energy are available for closed-shell monomers (monomer basis, from HF, relaxed MP2 and SCS-MP2 densities).

## Installation

```bash
conda env create -f environment.yml      # Psi4 >= 1.11 from conda-forge
conda activate edslib
pip install .                            # in edslib/, or without a clone:
# pip install "git+https://github.com/rgora/HVPT-EDS.git#subdirectory=edslib"
pytest -m "not slow" tests               # about 1 min
```

## Usage

The comment line of the xyz file gives the number of atoms of monomer A, and optionally charges and
multiplicities: `nA=3 mB=2`.

```bash
edslib dimer.xyz --basis aug-cc-pvdz --scf-type df --threads 4 --memory "8 GB" --camm --json dimer.json
```

```python
import psi4, edslib

psi4.set_memory("8 GB")
calc = edslib.EDSCalculation(edslib.read_xyz("dimer.xyz"), basis="aug-cc-pvdz", scf_type="df", ints="df")
result = calc.run(level="mp2", camm=True)     # or step by step: calc.scf(); calc.hf(); calc.dispersion(); ...
print(result.table())
```

More in `examples/` and in the documentation: the pages in [`docs/`](docs/mainpage.md) (theory, usage, validation)
read directly on GitHub, and the full HTML documentation with the API is at <https://rgora.github.io/HVPT-EDS/>
(locally: `cd docs && doxygen`, then open `docs/html/index.html`).

## Validation

With exact integrals all HF and MP2-level components (SCS) agree with GAMESS EDS within 1e-8 Eh for the
water dimer, and the RI terms agree with GAMESS RI-EDS within 1e-8 Eh. For the open-shell OH···H2O dimer
the UHF HF partition and the total UMP2 correction agree with GAMESS EDS within 1e-8 Eh. E(EL,10) and E(DS,20) agree with
Psi4 SAPT0 (closed and open shell). For nucleobase pairs (aug-cc-pVDZ, DF throughout) the largest difference
from GAMESS RI-EDS is 1.1e-5 Eh. Details: [`docs/validation.md`](docs/validation.md) and [`validation/`](validation/).

## Limitations

Dimers only; all electrons correlated in the MP2-level terms; CAMM for closed-shell monomers; one node
(OpenMP and threaded BLAS).

## Citing

See `CITATION.cff` in the repository root. Please also cite Psi4.

## Licence

GNU Lesser General Public License, version 3 or later (`COPYING`, `COPYING.LESSER`).

## Acknowledgements

Parts of the code and documentation were developed with the assistance of Claude (Anthropic). All results
were checked against independent implementations by the author.
