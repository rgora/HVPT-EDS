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

See [SCS and RI](SCS-and-RI.md) for spin resolution and fitting of correlation
integrals, and the [manual](Manual.md#validation-and-troubleshooting) for validation
and interpretation of numerical differences.
