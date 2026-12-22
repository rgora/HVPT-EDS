# edslib

edslib computes the hybrid variational–perturbational decomposition of the interaction energy (EDS) of a
dimer at the HF and MP2 levels, with opposite-spin, same-spin and spin-component-scaled (SCS) parts of every
correlation term, optional density fitting (RI), and the multipole (CAMM) electrostatics needed to obtain the
penetration energy. It is a pure Python package on top of [Psi4](https://psicode.org) and NumPy.

- [Theory and definitions](theory.md)
- [Installation and usage](usage.md)
- [Command-line and qjob tutorial](tutorial.md)
- [Validation](validation.md)
- [Teaching tutorial: EDS and SAPT distance scans](https://rgora.github.io/eds-sapt_nb/)

Code map
--------

| Module | Contents |
|---|---|
| edslib.calc | edslib.calc.EDSCalculation: SCF, HF terms, dispersion, MP2 terms and CAMM electrostatics, step by step |
| edslib.hf | E(EL,10), DE(HL), E(EX,HL), DE(DEL,HF) |
| edslib.disp | edslib.disp.Disp20: E(DS,20) with OS/SS parts |
| edslib.mp2 | edslib.mp2.MP2: MP2 energies and relaxed OS/SS densities (Z-vector), RHF and UHF |
| edslib.df | edslib.df.DFFactors: three-index factors from psi4 DFHelper or exact integrals |
| edslib.sites | edslib.sites.Sites, edslib.sites.DistributedMultipoles: CAMM and their interaction |
| edslib.camm | edslib.camm.MultipoleElectrostatics: E_el,MTP, exact electrostatics and penetration |
| edslib.result | edslib.result.EDSResult: tables and JSON |
| edslib.system | edslib.system.Dimer, edslib.system.read_geometry: the dimer from a Psi4 molecule (`--` between monomers) |
| edslib.psi4_interface | `psi4.energy('eds-hf' / 'eds-mp2' / 'eds-scs-mp2')`, Psi4 variables, edslib.psi4_interface.run |
| edslib.cli | the `edslib` command |

Licence: GNU LGPL version 3 or later (files `COPYING` and `COPYING.LESSER`).
