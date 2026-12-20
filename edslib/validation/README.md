# Validation against GAMESS RI-EDS: nucleobase pairs

`<pair>_adz_df.log`: cytosine–cytosine (CC), adenine–thymine (AT) and guanine–cytosine (GC) pairs,
aug-cc-pVDZ, all electrons. The runs used the development version of edslib (EDSDEV 0.5, the label in the
logs) with `scf_type="df"` (aug-cc-pVDZ-jkfit) and DF MP2/DISP20
(aug-cc-pVDZ-ri), compared with GAMESS EDS 2.9.0 RI-EDS (conventional SCF, RI MP2 with the ACCD auxiliary
basis, `SCS=.T.`). GAMESS prints SCS-scaled MP2-level values, so they are compared with the `…SCS`
components.

Largest differences: CC 2.5e-6, AT 3.1e-6, GC 1.1e-5 Eh (0.007 kcal/mol). They come from density fitting in
the SCF (absolute SCF energies differ by ~1e-3 Eh); with exact SCF the RI terms agree with GAMESS RI-EDS to
1e-8 Eh (water dimer, `tests/test_mp2.py::test_water_ri_mp2_vs_gamess_ri`).

`GC_adz_df_v05.log`: the same GC run after the move to psi4 DFHelper; all components equal the earlier ones
to 1e-9 Eh. Wall time 723 s on 4 cores, 6 GB psi4 memory, maximum resident memory 9.7 GB.

Geometries (Psi4 molecule blocks, Å, monomers separated by `--`): `geometries/CC.psi4mol`,
`geometries/AT.psi4mol`, `geometries/GC.psi4mol`. To repeat a run:

```bash
edslib geometries/GC.psi4mol --basis aug-cc-pvdz --scf-type df --mp2-type df --threads 4 --memory "6 GB" --json GC.json
```
