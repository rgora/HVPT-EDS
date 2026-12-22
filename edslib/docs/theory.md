# Theory and definitions

All EDS components are evaluated in the dimer-centred basis set (DCBS) and follow the definitions of the
EDS implementation in GAMESS. Monomers are described by HF (RHF or UHF) determinants; for open-shell
monomers E(HL) uses the high-spin coupling of the two determinants. All electrons are correlated in the
MP2-level terms.

HF level
--------

```math
\Delta E^{\mathrm{HF}} = E^{(10)}_{\mathrm{EL}} + E^{\mathrm{HL}}_{\mathrm{EX}} + \Delta E^{\mathrm{HF}}_{\mathrm{DEL}},
\qquad
\Delta E^{\mathrm{HL}} = E^{(10)}_{\mathrm{EL}} + E^{\mathrm{HL}}_{\mathrm{EX}}
```

| Component | Meaning |
|---|---|
| `E(EL,10)` | electrostatics of the unperturbed monomer HF charge distributions |
| `DE(HL)` | Heitler–London energy: antisymmetrised product of the monomer determinants (occupied orbitals of both monomers orthonormalised together) |
| `E(EX,HL)` | HL exchange, `DE(HL) − E(EL,10)` |
| `DE(DEL,HF)` | delocalisation, `DE(HF) − DE(HL)` (induction, charge transfer and their exchange) |
| `DE(HF)` | counterpoise-corrected supermolecular HF interaction energy |

`E(EX,HL)` is not the SAPT exchange energy E(10)exch: HF determinants are not eigenfunctions of the monomer
Hamiltonians, and the two differ by about 1% for the water dimer.

MP2 level
---------

```math
\Delta E^{\mathrm{MP2}} = \Delta E^{\mathrm{HF}} + E^{(2)}_{\mathrm{MP}},
\qquad
E^{(2)}_{\mathrm{MP}} = E^{(12)}_{\mathrm{EL,R}} + E^{(20)}_{\mathrm{DS}} + \Delta E^{(2)}_{\mathrm{EX\text{-}DEL}}
```

| Component | Meaning |
|---|---|
| `E(MP,2)` | MP2 correlation part of the interaction energy, `DE(MP2) − DE(HF)` |
| `E(EL,R,12)` | correlation correction to the electrostatics from the relaxed MP2 monomer densities (orbital relaxation included; this is not the unrelaxed SAPT Elst12, which can differ even in sign) |
| `E(DS,20)` | second-order dispersion from the monomer HF orbitals |
| `DE(EX-DEL,2)` | the remainder, `E(MP,2) − E(EL,R,12) − E(DS,20)` |

```math
E^{(12)}_{\mathrm{EL,R}} = \mathrm{Tr}\,\delta D_A \left(V_B + J[D_B]\right) + \mathrm{Tr}\,\delta D_B \left(V_A + J[D_A]\right)
```

with $\delta D_X$ the relaxed MP2 density correction of monomer X (from the Z-vector equations),
$V_X$ the nuclear potential and $J[D_X]$ the Coulomb potential of the HF density of X.

Spin components and SCS
-----------------------

Every MP2-level term is split into opposite-spin (`…OS`) and same-spin (`…SS`) parts. The relaxed densities
are obtained separately for the two parts (the Z-vector equations are linear), so any spin scaling of the
density is a linear combination of the two. The scaled value is

```math
X_{\mathrm{SCS}} = c_{\mathrm{OS}}\,X_{\mathrm{OS}} + c_{\mathrm{SS}}\,X_{\mathrm{SS}},
\qquad c_{\mathrm{OS}} = 6/5,\; c_{\mathrm{SS}} = 1/3 \text{ by default}
```

(Grimme's SCS-MP2 factors; the Psi4 options `MP2_OS_SCALE` and `MP2_SS_SCALE` change them). GAMESS EDS with `SCS=.T.` prints the SCS values.

Density fitting (RI)
--------------------

`SCF_TYPE DF` uses density fitting in the SCF (Psi4, `<basis>-jkfit`). `MP2_TYPE DF` uses three-index
factors with the `<basis>-ri` auxiliary basis (option `DF_BASIS_MP2`) for E(DS,20) and all MP2-level terms;
`MP2_TYPE CONV` uses exact four-index integrals (small systems): the full AO integral matrix, which needs
8 n⁴ bytes of memory for n basis functions, is factorised by pivoted Cholesky decomposition to 1e-12. The DF factors are built by psi4 DFHelper,
kept in core when they fit and on disk otherwise; (ia|jb) is never stored whole.

Multipole electrostatics and penetration
----------------------------------------

Cumulative atomic multipole moments (CAMM; Sokalski & Poirier, Chem. Phys. Lett. 98, 86 (1983); Sokalski &
Sawaryn, J. Chem. Phys. 87, 526 (1987)) are Cartesian, non-traceless moments of the charge density (nuclei
minus electrons) up to rank 4 on every atom, obtained from a Mulliken-type partition of the AO density.
The multipole electrostatic energy is grouped by the total rank $L = l_A + l_B$ (terms
$\sim R^{-(L+1)}$), and the table gives cumulative values. Two truncations can be chosen independently:

- `lmax`: the complete asymptotic series up to $R^{-(\mathrm{lmax}+1)}$, with atomic moments up to rank `lmax`
  (default `lmax = 4`, i.e. up to $R^{-5}$);
- `kmax`: atomic moments up to rank `kmax` (4 = hexadecapoles) and all their interactions, whatever their
  $R$ dependence ($L$ up to 2 `kmax`); terms with $L$ above `kmax` are then incomplete as an asymptotic order.

Given both, both limits apply. For the water dimer (HF, aug-cc-pVDZ) the penetration energy is −1.75 kcal/mol
with the default ($R^{-5}$), −1.80 kcal/mol with `lmax = 8` and −1.25 kcal/mol with `kmax = 4` alone, so the
truncation is part of the definition of $E_{\mathrm{pen}}$ and is printed with it.

```math
E_{\mathrm{pen}} = E_{\mathrm{el}}^{\mathrm{exact}} - \sum_{L=0}^{\mathrm{lmax}} E_{\mathrm{el,MTP}}^{(L)}
```

Both terms use the same charge distributions, those of the monomers in their own basis (MCBS), for the HF,
relaxed MP2 and relaxed SCS-MP2 densities. A Mulliken partition of a monomer density in the dimer basis would
assign density to ghost functions on the atoms of the partner, which makes a site expansion meaningless.
The exact MCBS electrostatics differs from `E(EL,10)` (DCBS) by the basis-set extension of the monomer
densities; both are printed. CAMM are implemented for closed-shell monomers.
