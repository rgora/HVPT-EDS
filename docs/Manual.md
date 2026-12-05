# EDS user manual

This manual describes the maintained EDS integration for GAMESS US 15 JUL 2024
R2 Patch 1, including optional SCS/RI controls when that update is installed.
The historical EDS definition is retained. Use the GAMESS input manual shipped
with the matching release for general SCF, MP2, PCM, EFP and finite-field input.
See [installation](Installation.md) for access and build instructions and the
[tutorial](Tutorial.md) for a complete workflow using the public examples.

## Fragment and method specification

Set `RUNTYP=EDS` in `$CONTRL` and provide an `$EDS` group. In `$DATA`, list all
atoms of monomer 1, then all atoms of monomer 2, and so on. `MNR` gives the final
atom index of each monomer except the last. The final monomer ends at the last
solute atom. EFP sites are defined separately in `$EFRAG`.

For a six-atom water dimer:

```text
 $CONTRL SCFTYP=RHF RUNTYP=EDS ICHARG=0 MULT=1
         MPLEVL=2 ISPHER=1 UNITS=ANGS MAXIT=100 $END
 $SYSTEM MWORDS=10 MEMDDI=100 $END
 $EDS MNR(1)=3 MCH(1)=0,0 MMUL(1)=1,1 $END
 $SCF DIRSCF=.T. DIIS=.T. SOSCF=.F. CONV=1D-11 $END
 $BASIS GBASIS=CCD $END
```

This is a method/fragment excerpt, not a complete input: append `$DATA` with the
geometry, and review the memory settings for the intended build. The tutorial
uses the complete supplied template. `ICHARG` and `MULT` describe the full
complex; `MCH` and `MMUL` describe its individual monomers. The group is
`$CONTRL`, despite the `$CONTROL` spelling in some historical descriptions.

Boundaries must be positive, strictly increasing and precede the final solute
atom. The current implementation supports **10 monomers and 1023 ordinary
configurations**. The historical statement about 30 monomers is not applicable
to this implementation. LBE needs an additional configuration slot. Work and
memory grow rapidly with monomer count even when the configuration limit is met.

## `$EDS` controls

| Keyword | Meaning and default behaviour |
|---|---|
| `MNR` | Required monomer boundaries, omitting the final monomer |
| `MCH` | Monomer charges; all zero by default |
| `MMUL` | Monomer spin multiplicities; all singlets by default |
| `FZCOR` | Freeze chemical-core orbitals in correlation calculations; `.TRUE.` |
| `BSCOR` | Reduce the frozen-core count for relevant group I/II ions when the usual count leaves no correlating electrons; `.FALSE.` |
| `DDEC` | Approximate occupied-orbital analysis of HF delocalisation; `.FALSE.` |
| `E2DEC` | Resolve MP2 correlation into EL12, DISP20 and residual EXDEL2; enabled by default for RHF MP2 and disabled for UHF |
| `MTP` | Request multipole electrostatics; initially `.TRUE.`, subject to calculation-path restrictions |
| `LBE` | Loosely bound-electron decomposition for dipole-bound anions; requires UHF; `.FALSE.` |
| `FFEDS` | Finite-field interaction-induced properties; requires `$FFCALC`; `.FALSE.` |
| `WAS` | Additional energy hierarchy and W. A. Sokalski notation; `.FALSE.` |
| `NBODY` | Highest individually resolved body order; default is the number of monomers |
| `UNITS` | Secondary printed energy unit: `KCAL/MOL` by default, or `KJ/MOL` or `MEV`; hartree is also printed |

`NBODY` must lie between 1 and the monomer count. For a pentamer, `NBODY=3`
resolves up to three-body terms and collects the remaining four- and five-body
contributions together. It avoids the separate four-body subsystem hierarchy.

Use direct SCF for parallel `E2DEC`. That decomposition is disabled for parallel
runs without `DIRSCF`. The current UHF path provides the HF partition and total
UMP2 correlation correction; **UHF EL12 and DISP20 are not implemented**.
The presence of unrestricted MP2 in GAMESS does not add those EDS components.

## Optional SCS/RI controls

These controls require the corresponding update; stock GAMESS and earlier EDS
executables do not provide this interface.

| Keyword | Meaning |
|---|---|
| `SPIN=.T.` | Report unscaled opposite-spin (OS) and same-spin (SS) correlation channels |
| `SCS=.T.` | Select their weighted sum; implies spin resolution |
| `COS`, `CSS` | OS and SS coefficients; defaults 1.2 and 1/3 for SCS; nonnegative, with either allowed to be zero |
| `RI=.T.` | Fit correlation integrals in the common complex auxiliary basis; implies spin resolution |

The new path requires `SCFTYP=RHF MPLEVL=2 DIRSCF=.T.`. HF terms are unchanged.
Conventional MP2 remains the default. Provide distributed memory even for a
single compute process when the conventional spin-resolved response path is
used. RI requires `$AUXBAS`; full RI E2 decomposition uses a Coulomb metric with
`IVMTD=2` and an absolute eigenvalue cutoff (`VTOL`, default `1D-10`).

Full RI E2 decomposition and RI relaxed properties with PCM/SCRF/EFP response
are unsupported. The energy-only path with `E2DEC=.F. MP2PRP=.F.` uses the native
distributed RI-MP2 backend. RI-J/RI-JK are not introduced. See
[SCS and RI](Theory.md#scs-and-ri) for examples, storage limitations and validation.

## Energies and component identities

The HF interaction energy is the sum of unperturbed electrostatics, HL exchange
and HF delocalisation. The last contribution contains induction and associated
exchange effects; it is not split into independent polarisation and
charge-transfer energies. With RHF E2 decomposition, the MP2 correlation
interaction correction is EL12 plus DISP20 plus residual EXDEL2.
The [theory](Theory.md) defines these terms and their many-body generalisation.

All required monomers/subsets use the full complex-centred orbital basis,
including ghost functions. This consistently applies counterpoise correction.
It does not eliminate basis incompleteness. `BSCOR` changes the frozen-core
count; it is not the counterpoise switch.

Check the total and body-resolved tables in hartree before converting units.
OS and SS diagnostics remain unscaled even when SCS is selected. Their weighted
sum, rather than their unweighted sum, reconstructs the selected SCS component.
A residual defined by subtraction guarantees an identity but does not independently
validate the two terms being subtracted.

## PCM, EFP and electric properties

For solvent calculations, retain the full environment input, including cavity,
tessellation, fragment definitions and fragment auxiliary data. Read the `DG`
tables as well as solute-energy tables. A solute interaction energy alone is
not the solution interaction free energy defined by the EDS calculation.

The correlation step retains the historical EDS frozen-SCF-environment definition.
Upstream correlated-environment response terms are not automatically included
in that partition. See the [solution paper](References.md#ref-11) for the
formulation and its application. Changes between GAMESS releases can alter
EFP/PCM operators, orbital processing and default settings even when the
underlying EDS definition is unchanged.

`FFEDS=.T.` with `$FFCALC` requests interaction-induced electric properties.
Use appropriate MP2 property settings when dipoles or relaxed densities are
required. Check integral, SCF and response convergence and compare at least two
field steps for the property of interest. For high derivatives, cancellation
can amplify small energy differences. RI remains explicitly optional: an
acceptable zero-field interaction-energy error does not establish an acceptable
polarizability or hyperpolarizability error.

An external workflow using [FF.py](https://github.com/rgora/FF.py) prepares
individual-field jobs and aggregates their energies/dipoles for differentiation.
It can help when individual fields need to be rerun for convergence. See the
[tutorial](Tutorial.md#independent-finite-field-calculations-with-ffpy) and the
[FF.py theory](https://github.com/rgora/FF.py/blob/master/Theory.md), including
its current implementation limitations.

## Validation and troubleshooting

Keep the original input, complete output, source/patch revision, executable
identity, compiler and libraries, DDI backend, process count and auxiliary-basis
settings. Run reference comparisons for the matching GAMESS/EDS release, then
check serial/parallel agreement and component closure. The supplied integration
suite includes gas-phase, PCM, EFP/PCM, many-body and finite-field examples.

Distinguish three kinds of difference:

- A regression in the port or build must be investigated against a matching
  reference with identical operators, inputs and numerical settings.
- An upstream GAMESS change requires a controlled comparison of the affected
  operator or algorithm. A difference from a 2008 result alone is insufficient
  to identify an EDS bug.
- A method approximation, such as RI fitting, needs its own error assessment
  against conventional integrals. EFP's approximate physical model does not
  explain an unexplained implementation-level discrepancy.

Compare thresholds explicitly rather than relying on release defaults. Tighten
SCF/integral/response thresholds, compare process counts, then isolate the
suspected change. A regression tolerance tests reproducibility of the chosen
model; it is distinct from the model's physical accuracy. Do not loosen a
regression tolerance merely because EFP or RI is approximate.

The public `geds.py` writes TXT/CSV/LaTeX tables in the current directory and
requires NumPy. Its help contains an old `ggms.py` program name; invoke the
actual `geds.py` file. It does not certify completion, checkpoint compatibility
or the new SCS/RI diagnostics. Use the current bundle's validation tools for those
checks. Older public example logs are illustrative and are not current-build
numerical references.

If the received bundle provides checkpoints, follow its compatibility checks.
Native state is build-specific; do not transfer it between different executables,
source revisions or process layouts unless the supplied tools explicitly support
that transfer. Retain the original logs and persistent checkpoint files separately
from disposable scratch.

For reporting and citation, see [References](References.md).
