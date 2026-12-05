# References and citation

Cite GAMESS and the EDS method papers appropriate to the calculation. The
following foundational list is retained from the original HVPT-EDS wiki.
The current software is the EDS 2.9.0 integration with GAMESS US 15 JUL 2024
R2P1, with optional SCS/RI additions supplied with the corresponding patch bundle.
Identify the EDS revision, GAMESS release and actual executable used. The public
helper-script revision alone does not identify the computational implementation.
No new software DOI is implied.

## Original theoretical references

<a id="ref-1"></a>

[1] Gutowski, M., Duijneveldt, F.V., Chalasiński, G., Piela, L.: Proper correction for the basis set superposition error in SCF calculations of intermolecular interactions. Mol. Phys. 61, 233–247 (1987)

<a id="ref-2"></a>

[2] Sokalski, W.A., Roszak, S., Pecul, K.: An efficient procedure for decomposition of the SCF interaction energy into components with reduced basis set dependence. Chem. Phys. Lett. 153, 153–159 (1988)

<a id="ref-3"></a>

[3] Jeziorski, B., Moszyński, R., Szalewicz, K.: Perturbation Theory Approach to Intermolecular Potential Energy Surfaces of van der Waals Complexes. Chem. Rev. 94, 1887–1930 (1994)

<a id="ref-4"></a>

[4] Moszyński, R.: Theory of Intermolecular Forces: An Introductory Account. In: Sokalski, W.A. (ed.) Molecular Materials with Specific Interactions - Modeling and Design, pp. 1–152. Springer (2007)

<a id="ref-5"></a>

[5] Schmidt, M.W., Baldridge, K.K., Boatz, J.A., Elbert, S.T., Gordon, M.S., Jensen, J.H., Koseki, S., Matsunaga, N., Nguyen, K.A., Su, S., Windus, T.L., Dupuis, M., Montgomery, J.A.: General atomic and molecular electronic structure system. J. Comput. Chem. 14, 1347–1363 (1993)

<a id="ref-6"></a>

[6] Chalasiński, G., Szczęsniak, M.M.: On the connection between the super-molecular Møller–Plesset treatment of the interaction energy and the perturbation theory of intermolecular forces. Mol. Phys. 63, 205–224 (1988)

<a id="ref-7"></a>

[7] Cybulski, S.M., Chalasiński, G., Moszyński, R.: On decomposition of second-order Møller–Plesset supermolecular interaction energy and basis set effects. J. Chem. Phys. 92, 4357–4363 (1990)

<a id="ref-8"></a>

[8] R. Moszyński and S. Rybak and S. Cybulski and G. Chalasiński: Correlation correction to the Hartree-Fock electrostatic energy including orbital relaxation. Chem. Phys. Lett. 166, 609–614 (1990)

<a id="ref-9"></a>

[9] Góra, R.W., Bartkowiak, W., Roszak, S., Leszczynski, J.: A new theoretical insight into the nature of intermolecular interactions in the molecular crystal of urea. J. Chem. Phys. 117, 1031–1039 (2002)

<a id="ref-10"></a>

[10] Góra, R.W., Sokalski, W.A., Leszczynski, J., Pett, V.B.: The Nature of Interactions in the Ionic Crystal of 3-Pentenenitrile, 2-Nitro-5-oxo, Ion(-1), Sodium. J. Phys. Chem. B 109, 2027–2033 (2005)

<a id="ref-11"></a>

[11] Góra, R.W., Bartkowiak, W., Roszak, S., Leszczynski, J.: Intermolecular interactions in solution: Elucidating the influence of the solvent. J. Chem. Phys. 120, 2802–2813 (2004)

<a id="ref-12"></a>

[12] Chalasiński, G., Szczęśniak, M.M.: Origins of Structure and Energetics of van der Waals Clusters from ab Initio Calculations. Chem. Rev. 94, 1723– 1765 (1994)

<a id="ref-13"></a>

[13] Boys, S.F., Bernardi, F.: The calculation of small molecular interactions by the differences of separate total energies. Some procedures with reduced errors. Mol. Phys. 19, 553–566 (1970)

## Spin scaling and RI

- S. Grimme, *Improved second-order Møller–Plesset perturbation theory by
  separate scaling of parallel- and antiparallel-spin pair correlation energies*,
  J. Chem. Phys. **118**, 9095–9102 (2003).
  [DOI](https://doi.org/10.1063/1.1569242).
- F. Weigend, A. Köhn and C. Hättig, *Efficient use of the correlation consistent
  basis sets in resolution of the identity MP2 calculations*, J. Chem. Phys.
  **116**, 3175–3183 (2002). [DOI](https://doi.org/10.1063/1.1445115).
- M. Katouda and S. Nagase, *Efficient parallel algorithm of second-order
  Møller–Plesset perturbation theory with resolution-of-identity approximation
  (RI-MP2)*, Int. J. Quantum Chem. **109**, 2121–2130 (2009).
  [DOI](https://doi.org/10.1002/qua.22068).

The spin conventions and RI scope are described in [SCS and RI](Theory.md#scs-and-ri).
The implementation-specific derivation is supplied with the requested update.

## Selected applications

- P. Szarek, E. Dyguda-Kazimierowicz, A. Tachibana and W. A. Sokalski,
  *Physical nature of intermolecular interactions within cAMP-dependent protein
  kinase active site: differential transition state stabilization in phosphoryl
  transfer reaction*, J. Phys. Chem. B **112**, 11819–11826 (2008).
  [DOI](https://doi.org/10.1021/jp8040633).
- E. Dyguda-Kazimierowicz, P. Kędzierski and W. A. Sokalski,
  *Interaction energy decomposition methods: comparison and application to
  covalent interaction assessment*, J. Mol. Model. **32**, 129 (2026).
  [DOI](https://doi.org/10.1007/s00894-026-06708-5).
- R. Zaleśny, M. Garcia-Borràs, R. W. Góra, M. Medveď and J. M. Luis,
  *On the physical origins of interaction-induced vibrational
  (hyper)polarizabilities*, Phys. Chem. Chem. Phys. **18**, 22467–22477 (2016).
  [DOI](https://doi.org/10.1039/C6CP02500E).
- R. Zaleśny, M. Medveď, R. W. Góra, H. Reis and J. M. Luis,
  *Partitioning of interaction-induced nonlinear optical properties of molecular
  complexes. I. Hydrogen-bonded systems*, Phys. Chem. Chem. Phys. **20**,
  19841–19849 (2018). [DOI](https://doi.org/10.1039/C8CP02967A).
- A. Iglesias-Reguant, H. Reis, M. Medveď, J. M. Luis and R. Zaleśny,
  *A new computational tool for interpreting the infrared spectra of molecular
  complexes*, Phys. Chem. Chem. Phys. **25**, 11658–11664 (2023).
  [DOI](https://doi.org/10.1039/D2CP03562F).
- J. Xu, V. Chmela, N. J. Green, D. A. Russell, M. J. Janicki, R. W. Góra,
  R. Szabla, A. D. Bond and J. D. Sutherland,
  *Selective prebiotic formation of RNA pyrimidine and DNA purine nucleosides*,
  Nature **582**, 60–66 (2020).
  [DOI](https://doi.org/10.1038/s41586-020-2330-9).
  EDS was used to analyse the stabilisation of encounter complexes in aqueous
  solution; see the article and its supplementary information.

See the [theory](Theory.md) for the component definitions and the
[manual](Manual.md) for calculation and reporting conventions.
