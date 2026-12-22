# Changelog

## 1.1.1 (unreleased)

* Fix: `MP2_TYPE CONV` crashed (segmentation fault) from 182 basis functions on. The exact three-index factors
  came from `numpy.linalg.eigh` of the full n² × n² integral matrix, whose LAPACK workspace (1 + 6N + 2N²,
  N = n²) overflows 32-bit integers. They now come from a pivoted Cholesky decomposition of that matrix
  (threshold 1e-12), which needs no LAPACK workspace and costs O(n² M²) instead of O(n⁶); results are unchanged
  (water dimer aug-cc-pVDZ: 2e-13 Eh; aug-cc-pVTZ, 184 functions: GAMESS EDS within 8e-9 Eh).
* A clear `MemoryError` when the integral matrix (8 n⁴ bytes) does not fit in the memory given to Psi4.

## 1.1.0 (2026-12-21)

Input and output in the style of Psi4 SAPT. The 1.0 input routes are removed (1.0.0 was the first public
release); results are unchanged.

* The dimer is a Psi4 molecule with the monomers separated by `--`, each with its charge and multiplicity;
  the reference follows from the multiplicities. `edslib.read_geometry` reads such a block from a file.
* `import edslib` adds `psi4.energy("eds-hf")`, `"eds-mp2"` and `"eds-scs-mp2"`; every component is stored in
  a Psi4 variable (`EDS ELST10 ENERGY`, `EDS DISP20 OS ENERGY`, `EDS SCS-MP2 TOTAL ENERGY`, ...).
* Settings are Psi4 options: `BASIS`, `SCF_TYPE`, `MP2_TYPE` (DF = RI, CONV = exact integrals),
  `DF_BASIS_MP2`, `MP2_OS_SCALE`, `MP2_SS_SCALE`, `REFERENCE`, `FREEZE_CORE`; keyword arguments of
  `EDSCalculation` override them for one calculation, and edslib restores the options after its SCF runs.
* `edslib.run(molecule, level=..., camm=..., ri=...)` replaces `run_eds`; the command line takes a Psi4
  molecule file and `--mp2-type`.
* Removed: xyz files with `nA=`/`chA=`/`mA=` on the comment line, `read_xyz`, `run_eds`, the `ints`/`disp_ints`
  and `auto` choice of integrals (use `MP2_TYPE`).
* CAMM truncation in two independent forms: `lmax` (complete series up to R^-(lmax+1), default R^-5) and
  `kmax` (rank of the atomic moments; alone: all their interactions); `--lmax`, `--kmax` on the command line,
  variables `EDS CAMM LMAX`, `EDS CAMM KMAX`. The default result is unchanged.
* Documentation pages written for GitHub; HTML documentation on GitHub Pages.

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
