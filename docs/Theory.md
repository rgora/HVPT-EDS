# The interaction-energy partition

The hybrid variational–perturbational approach combines a variational HF
partition with correlation contributions identified through intermolecular
perturbation theory. Its foundations were developed independently by Gutowski
and co-workers [1](References.md#ref-1) and Sokalski and co-workers
[2](References.md#ref-2). The connection between supermolecular MP2 and
intermolecular perturbation theory is discussed in
[6](References.md#ref-6) and [7](References.md#ref-7).

The equations below describe the maintained EDS partition. The residual
correlation contribution is labelled consistently with the current output.

## HF interaction energy

For a dimer composed of monomers A and B,

$$
\Delta E^{\mathrm{HF}}=E_{AB}^{\mathrm{HF}}-E_A^{\mathrm{HF}}-E_B^{\mathrm{HF}}.
$$

The monomer wavefunctions are evaluated in the common dimer orbital basis.
An antisymmetrised product of the unperturbed monomer wavefunctions defines
the Heitler–London (HL) reference,

$$
\Psi_{\mathrm{HL}}=\mathcal A[\Phi_A\Phi_B],\qquad
E_{\mathrm{HL}}=
\frac{\langle\Psi_{\mathrm{HL}}|H_{AB}|\Psi_{\mathrm{HL}}\rangle}
{\langle\Psi_{\mathrm{HL}}|\Psi_{\mathrm{HL}}\rangle}.
$$

Here $H_{AB}=H_A+H_B+V_{AB}$ and $\mathcal A$ antisymmetrises the product.
Subtracting the monomer HF energies gives the HL interaction energy. EDS
partitions it into electrostatics between the unperturbed monomer charge
distributions and the remaining HL exchange contribution,

$$
\Delta E^{\mathrm{HL}}
=\epsilon_{\mathrm{el}}^{(10)}+\Delta E_{\mathrm{ex}}^{\mathrm{HL}}.
$$

The HF delocalisation contribution is the difference between the fully
relaxed HF and HL interaction energies,

$$
\Delta E_{\mathrm{del}}^{\mathrm{HF}}
=\Delta E^{\mathrm{HF}}-\Delta E^{\mathrm{HL}}.
$$

It contains induction and associated exchange effects. The present partition
does not identify separate, independent polarisation and charge-transfer
energies within that contribution. Thus

$$
\Delta E^{\mathrm{HF}}
=\epsilon_{\mathrm{el}}^{(10)}
+\Delta E_{\mathrm{ex}}^{\mathrm{HL}}
+\Delta E_{\mathrm{del}}^{\mathrm{HF}}.
$$

The `DDEC` option provides an additional approximate occupied-orbital analysis
of HF delocalisation; it does not change this total-energy identity.

## MP2 correlation contribution

At the MP2 level,

$$
\Delta E^{\mathrm{MP2}}
=\Delta E^{\mathrm{HF}}+\Delta E_{\mathrm{corr}}^{(2)}.
$$

For an RHF reference with `E2DEC=.T.`, EDS resolves the correlation correction as

$$
\Delta E_{\mathrm{corr}}^{(2)}
=\epsilon_{\mathrm{el,r}}^{(12)}
+\epsilon_{\mathrm{disp}}^{(20)}
+\Delta E_{\mathrm{ex-del}}^{(2)}.
$$

The indices denote perturbation orders in the intermolecular interaction and
intramonomer correlation operators, respectively. EL12 is the correlation
correction to electrostatics and uses the relaxed monomer correlation
densities, following the formulation in [8](References.md#ref-8).
DISP20 is the direct second-order dispersion contribution evaluated with
monomer orbitals in the dimer AO basis.

The residual is defined by subtraction. It contains the remaining second-order
exchange and delocalisation effects and should not be identified with a single
SAPT component. In the output, `DE(EX-DEL,2)` denotes this residual. Its
definition ensures closure, so closure alone cannot validate the independent
EL12 and DISP20 contractions.

Higher-level supermolecular correlation corrections, where supported, can be
used to examine effects beyond MP2. Their presence does not imply a separate
CC-level decomposition of every MP2 component. See the [manual](Manual.md) for the supported calculations.

## Many-body systems

For a set of monomers $S$, define the interaction energy

$$
\Delta E(S)=E(S)-\sum_{i\in S}E(i).
$$

Irreducible contributions are obtained recursively,

$$
\Delta^{|S|}E(S)=\Delta E(S)
-\sum_{\substack{T\subsetneq S\\ |T|\geq2}}\Delta^{|T|}E(T).
$$

Consequently, a trimer satisfies

$$
\Delta^3E(ABC)=E(ABC)-E(A)-E(B)-E(C)
-\Delta^2E(AB)-\Delta^2E(AC)-\Delta^2E(BC).
$$

The first-order electrostatic and direct second-order dispersion terms are
pairwise additive in this construction with fixed unperturbed monomer
references. Higher-body effects remain in the corresponding exchange,
delocalisation and residual correlation contributions. The generalisation
and applications are discussed in [9](References.md#ref-9),
[10](References.md#ref-10) and [12](References.md#ref-12).

`NBODY` controls the highest body order resolved individually. Higher unresolved
orders are collected together. The number of subsets grows rapidly even though
the implementation checks configuration limits before writing arrays.

## Basis and environment conventions

Monomers and required subsets use the common complex-centred orbital basis.
This applies counterpoise correction [13](References.md#ref-13), including
ghost functions on absent monomers. It does not remove ordinary orbital-basis
incompleteness or establish an exact complete-basis result. `BSCOR` adjusts the
frozen-core count for particular ion cases; it is not a switch for counterpoise.

In PCM/EFP calculations the output includes environment-dependent free-energy
terms. Read the `DG` tables as well as solute interaction-energy tables. The
correlation step retains the historical EDS frozen-SCF-environment definition;
new upstream correlated-environment response terms are not automatically
included. The solution formulation and applications are described in
[11](References.md#ref-11).

For validation and interpretation of numerical differences, see the
[manual](Manual.md#validation-and-troubleshooting).

## SCS and RI

These options preserve the existing EDS partition and leave conventional MP2
as the default. They require an EDS patch bundle containing the SCS/RI update and a rebuilt
executable. An earlier EDS 2.9.0 executable does not recognise the added keywords.
See [installation and patch access](Installation.md).

### Spin components and scaling

For an RHF reference,

$$
E_{\mathrm{corr}}^{(2)}=E_{\mathrm{OS}}^{(2)}+E_{\mathrm{SS}}^{(2)},\qquad
E_{\mathrm{corr}}^{(2),\mathrm{SCS}}
=c_{\mathrm{OS}}E_{\mathrm{OS}}^{(2)}+c_{\mathrm{SS}}E_{\mathrm{SS}}^{(2)}.
$$

Standard SCS-MP2 uses $c_{\mathrm{OS}}=1.2$ and $c_{\mathrm{SS}}=1/3$.

For real RHF spatial orbitals, let $i,j$ denote occupied orbitals, $a,b$ virtual
orbitals and $D_{ij}^{ab}=\varepsilon_i+\varepsilon_j-\varepsilon_a-\varepsilon_b$.
With chemists' two-electron integrals, the channel convention is

$$
E_{\mathrm{OS}}^{(2)}=\sum_{ijab}\frac{(ia|jb)^2}{D_{ij}^{ab}},\qquad
E_{\mathrm{SS}}^{(2)}=\sum_{ijab}
\frac{(ia|jb)[(ia|jb)-(ib|ja)]}{D_{ij}^{ab}}.
$$

Thus their sum recovers the ordinary restricted MP2 expression. The occupied
sums follow the selected frozen-core convention. The spin scaling is applied
to the supermolecular and monomer calculations consistently, including the
relaxed densities required for EL12. See the [SCS reference](References.md#spin-scaling-and-ri).

Monomer subtraction and many-body inclusion–exclusion are linear, so the same
weights apply to the corresponding interaction contributions.

```text
 $EDS SPIN=.T.
      MCH(1)=0,0 MMUL(1)=1,1 MNR(1)=3 $END
```

`SPIN` reports unscaled OS and SS contributions. `SCS` implies spin resolution
and selects their weighted sum:

```text
 $EDS SCS=.T. COS=1.2 CSS=0.3333333333333333
      MCH(1)=0,0 MMUL(1)=1,1 MNR(1)=3 $END
```

`COS=1 CSS=1` recovers conventional MP2. Either coefficient may be zero.
The existing `$MP2 SCSPT=SCS` selection is accepted as an alias. HF terms are
not scaled, and displayed OS/SS channel values remain unscaled.

EL12 uses relaxed correlation densities. The implementation therefore applies
the same weights to the densities and energies; scaling only the printed total
would not give a consistent EDS partition. For the direct RHF DISP20 term,
OS and SS contributions are equal, and standard SCS multiplies that term by
$23/30$. The residual EXDEL2 is determined separately in each spin channel.
It is not a purely same-spin term.

### RI-MP2

For an auxiliary basis with indices $P,Q$, Coulomb-metric fitting replaces

$$
(\mu\nu|\lambda\sigma)\simeq
\sum_{PQ}(\mu\nu|P)(V^{-1})_{PQ}(Q|\lambda\sigma),
\qquad V_{PQ}=(P|Q).
$$

Here $\mu,\nu,\lambda,\sigma$ label orbital-basis functions. Small metric
eigenvalues are removed before inversion. The same fitted factors are used in
the energy, relaxed-density and dispersion contractions; the EDS partition and
its residual definition are retained. The [RI references](References.md#spin-scaling-and-ri)
describe the fitting and native MP2 algorithms.

```text
 $EDS RI=.T. SCS=.T.
      MCH(1)=0,0 MMUL(1)=1,1 MNR(1)=3 $END
 $AUXBAS CABNAM=ACCT $END
 $RIMP2 IVMTD=2 VTOL=1D-10 GOSMP=.F. $END
```

Omit `SCS=.T.` for ordinary RI-MP2 weights. The auxiliary basis is required.
The example's ACCT basis is a tested choice for its small demonstration system,
not a universal auxiliary-basis recommendation.

RI fits correlation integrals in a common dimer auxiliary basis, including
ghost centres. The HF orbitals, HF response operator and electrostatic potential
remain based on ordinary four-centre integrals. RI-J and RI-JK are not added.

For full E2 decomposition, EDS uses a canonical Coulomb-metric decomposition
with `IVMTD=2` and an absolute eigenvalue cutoff (`VTOL`, default `1D-10`).
Its current storage scheme retains replicated AO/MO factors. In energy-only
calculations with `E2DEC=.F.` and `MP2PRP=.F.`, EDS instead uses the native
distributed occupied–virtual RI-MP2 backend.

The present spin/RI implementation requires RHF, `MPLEVL=2` and direct SCF.
Full RI E2 decomposition and RI relaxed properties with PCM/SCRF/EFP response
are explicitly unsupported. Conventional SCS was also checked for the existing
EFP/PCM examples; those checks do not imply that RI environment response exists.

### Memory and accuracy

Provide adequate replicated and distributed memory in `$SYSTEM`. `SPIN`/`SCS`
with conventional integrals uses the DDI response machinery even for one compute
process, so retain an adequate `MEMDDI` allocation. Memory requirements depend
on the orbital and auxiliary bases and the number of processes.

RI is never enabled automatically for electric-field derivatives. Explicit RI
field calculations need checks of field step, convergence and the differentiated
quantity. Agreement of zero-field energies alone does not establish accuracy of
hyperpolarizabilities. The initial qualification is insufficient to make RI a
general energy default.

The full-decomposition path requires `OTHAUX=.F. GOSMP=.F. USEDM=.T.`; these
are its defaults. Its metric convention and replicated storage differ from the
native energy-only backend, so compare like-for-like settings when testing.
The auxiliary basis must be retained on ghost centres for every configuration.

### Checks for spin scaling

Verify the conventional result against `SCS=.T. COS=1 CSS=1`. Separate runs with
`COS=1 CSS=0` and `COS=0 CSS=1` should reconstruct each unscaled correlation
component; HF contributions must remain unchanged. Apply the same coefficients
to the relaxed EL12 densities, direct dispersion and total correlation energy.
Check the residual independently in each spin channel before applying weights.

For RI, compare total and component energies with conventional integrals at the
same orbital basis and frozen-core settings. Compare native RI-MP2 total energies
using the same ghost-centred auxiliary basis and metric convention. A small
closure residual tests the algebraic partition; it does not bound the fitting
error or validate EL12 and DISP20 separately.

## Finite-field interaction-induced properties

At fixed geometry, differentiating the field-dependent interaction energy
gives the corresponding interaction-induced static electric properties:

$$
\Delta P^{(n)}=-\left.\frac{\partial^n\Delta E(\mathbf F)}
{\partial\mathbf F^n}\right|_{\mathbf F=0}.
$$

Here the first through fourth derivatives correspond to the dipole moment,
polarizability and first and second hyperpolarizabilities, respectively.
The same operation can be applied to each EDS component because differentiation
and component summation are linear. Use consistent monomer geometry, ghost
basis functions, fields and environment conventions throughout.

GAMESS provides native finite-field calculations. For independently submitted
field jobs, [FF.py](https://github.com/rgora/FF.py) generates inputs, aggregates
energies/dipoles and estimates derivatives, allowing individual unconverged
fields to be rerun before postprocessing. Its [theory page](https://github.com/rgora/FF.py/blob/master/Theory.md)
describes the formulas, extrapolation and density stencils, together with the
limitations of the current public script.
