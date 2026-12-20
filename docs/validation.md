Validation {#validation}
==========

Reference values are stored in the tests (`tests/`); larger runs are in `validation/`.

| Quantity | Reference | Agreement | Test |
|---|---|---|---|
| HF terms, water dimer, RHF and UHF | GAMESS EDS 2.9.0, exact integrals | 1e-8 Eh | `test_hf.py::test_water_vs_gamess` |
| HF terms, OH···H2O (doublet + singlet), UHF | GAMESS EDS 2.9.0, exact integrals | 1e-8 Eh | `test_hf.py::test_oh_water_uhf_vs_gamess` |
| E(MP,2), DE(MP2), OH···H2O, UHF | GAMESS EDS 2.9.0 (total UMP2 correction) | 1e-8 Eh | `test_hf.py::test_oh_water_ump2_vs_gamess` |
| HF terms with DF-SCF | the same | 5e-6 Eh | `test_hf.py::test_water_df_close_to_exact` |
| E(EL,10), RHF and open shell | Psi4 SAPT0 Elst10 | 1e-9 Eh | `test_hf.py::test_elst10_vs_sapt0` |
| E(DS,20), RHF and open shell | Psi4 SAPT0 Disp20 (same DF basis) | 1e-10 Eh | `test_hf.py::test_disp20_vs_sapt0` |
| E(DS,20)SCS, exact integrals | GAMESS EDS, `SCS=.T.` | 1e-8 Eh | `test_hf.py::test_water_disp20_vs_gamess_exact` |
| MP2-level SCS terms, exact integrals | GAMESS EDS, `SCS=.T.` | 5e-9 Eh | `test_mp2.py::test_water_mp2_vs_gamess` |
| MP2-level SCS terms, RI | GAMESS RI-EDS (ACCD) | 1e-8 Eh | `test_mp2.py::test_water_ri_mp2_vs_gamess_ri` |
| Relaxed OS/SS MP2 densities | finite-field derivatives of the OS/SS MP2 energies | rel. 2e-5 | `test_mp2.py::test_relaxed_density_finite_field` |
| UMP2 OS/SS energies | Psi4 DF-MP2 | 1e-9 Eh | `test_mp2.py::test_ump2_energy_vs_psi4` |
| CAMM | per-atom moment integrals; total dipole = SCF dipole | 1e-12 | `test_sites.py` |
| E_el,MTP, exact electrostatics, penetration (HF) | independent CAMM code on PySCF | 1e-8 Eh | `test_camm.py` |
| the same from relaxed MP2 densities | the same (DF-MP2 on DF-SCF) | 1e-5 Eh | `test_camm.py` |
| Nucleobase pairs CC, AT, GC, aug-cc-pVDZ, DF | GAMESS RI-EDS | ≤ 1.1e-5 Eh | `validation/` |

For open-shell monomers GAMESS EDS gives only the HF partition and the total UMP2 correction; the UHF
E(EL,R,12) and E(DS,20) of edslib are checked against Psi4 open-shell SAPT0 (E(DS,20)) and finite-field
derivatives (relaxed UMP2 densities).

Tests marked `slow` (exact four-index integrals, several minutes) are skipped with `pytest -m "not slow"`.
