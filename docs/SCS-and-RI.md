# Spin resolution, SCS-MP2 and RI-MP2

These options preserve the existing EDS partition and leave conventional MP2
as the default. They require an EDS patch bundle containing the SCS/RI update and a rebuilt
executable. An earlier EDS 2.9.0 executable does not recognise the added keywords.
See [installation and patch access](Installation.md).

## Spin components and scaling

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

## RI-MP2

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

## Memory and accuracy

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

## Checks for spin scaling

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
