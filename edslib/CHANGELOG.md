# Changelog

## 1.0.0 (2026-12-20)

First public release.

* EDS components at the HF level (E(EL,10), DE(HL), E(EX,HL), DE(DEL,HF), DE(HF)) and at the MP2 level
  (E(MP,2), E(EL,R,12), E(DS,20), DE(EX-DEL,2), DE(MP2)) for RHF and UHF references, dimer-centred basis.
* Opposite-spin, same-spin and spin-component-scaled parts of every MP2-level term; relaxed OS/SS MP2
  densities from the Z-vector equations.
* Density fitting in the SCF and RI (psi4 DFHelper) for E(DS,20) and the MP2-level terms.
* CAMM multipole electrostatics (up to R^-5), exact electrostatics and penetration energy in the monomer
  basis, from HF, relaxed MP2 and SCS-MP2 densities (closed-shell monomers).
* Command line program `edslib`, JSON output, Doxygen documentation.
