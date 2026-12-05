# Installation and patch access

## Obtain GAMESS and request the EDS patch

The EDS integration patch for **GAMESS US 15 JUL 2024 R2 Patch 1** is available
on request from [Robert W. Góra](mailto:robert.gora@pwr.edu.pl) to users holding
a valid GAMESS licence. Obtain the matching GAMESS source independently through
the [official GAMESS registration and download process](https://www.msg.chem.iastate.edu/GAMESS/download/register/).
The [official source-download page](https://www.msg.chem.iastate.edu/GAMESS/download/dist.source.shtml)
identifies this distribution as `Jul152024R2P1`.

Request access using the name and email associated with your GAMESS registration,
and specify your GAMESS release and whether you need the optional SCS/RI update.
The patch modifies an existing source tree. It cannot be applied to a binary-only
installation and does not provide the underlying GAMESS distribution.

Public release of the integration patch is pending a response from the GAMESS
maintainers. This public repository contains documentation, helper scripts and
illustrative examples; it does not distribute the integration patch or GAMESS
source code. The helper scripts' licence does not grant rights to GAMESS.

## Prepare a clean source tree

Keep the original distribution and any working installation. Unpack a separate,
clean copy of the exact source release requested by the patch. Do not mix source,
objects, DDI libraries or executables from different GAMESS or EDS versions.
Read the README supplied with the patch bundle before applying it. It identifies
its prerequisites, patch order, path prefixes and any accompanying files.

The following example assumes that the received base patch uses paths such as
`a/source/eds.src` and `b/source/eds.src`. The filename is illustrative; substitute
the actual absolute path of the file supplied by the author.

```sh
export GAMESS_ROOT=/absolute/path/to/clean/Jul152024R2P1
export EDS_PATCH=/absolute/path/to/received/eds-integration.patch
cd "$GAMESS_ROOT"
patch --dry-run -p1 < "$EDS_PATCH"
```

Continue only if every change applies cleanly to the intended release:

```sh
patch -p1 < "$EDS_PATCH"
```

Here `-p1` removes the leading `a/` or `b/` so that `source/eds.src` is relative
to the GAMESS root. An incremental update with paths such as
`a/gamess/source/eds.src` requires `-p2` from that root, **and the prerequisite
EDS revision specified in its README**. Such an update is not a replacement
for the base integration patch. Do not apply it directly to stock GAMESS or
choose a strip level merely to bypass a failed dry run. Apply supplied updates
in order and repeat the dry run for each one. If a patch reports failed hunks,
unexpected fuzz or offsets, stop and check the release and prerequisites rather
than forcing it into a different version.

## Configure and compile

Use the installation instructions shipped with that GAMESS release and the
build notes supplied with EDS. Select the Fortran compiler, integer model,
BLAS/LAPACK and DDI communication backend consistently. In a 64-bit-integer
build the numerical libraries must expose the matching ILP64 interface.
An LP64 library cannot be substituted merely because the linker accepts it.

1. Run `./config` in the patched GAMESS root and review the generated settings.
2. Build DDI using the supplied `ddi/compddi` procedure. Install the resulting
   DDI library and launcher as directed by its output and the GAMESS instructions.
   For MPI, use a consistent compiler/MPI toolchain for both DDI and GAMESS.
3. Compile the patched sources with `./compall`, then link an executable with
   the patched link script, for example `./lked gamess eds`. This example uses
   `eds` as the executable version label (`gamess.eds.x`).
4. Configure `rungms` for this installation, executable label, DDI backend,
   scratch location and auxiliary data. Use the launcher supplied with the
   received bundle if its build notes require it.

The EDS module must be compiled before sources which use it. The integration
updates the build hooks for that dependency. Use a parallel Makefile build only
when its EDS module dependencies are included. When updating an existing tree,
rebuild all consumers identified in the update README and relink; replacing
`eds.o` alone is insufficient for the SCS/RI integration.

Sockets and MPI are alternative DDI backends. Their process and data-server
requirements depend on the configured launcher. The number of requested compute
processes is not necessarily the total number of operating-system processes.
Keep launcher settings consistent with the executable and available resources.

## Verify the installation

Run a standard GAMESS example and the regression cases supplied with the EDS
bundle before production calculations. Retain the input, complete output,
executable revision and build settings. Check normal termination, all requested
configurations, numerical reference comparisons and component identities.

The base integration includes representative cases `exam401` (gas-phase water
dimer), `exam561` (PCM), `exam521` (EFP/PCM) and `exam621` (three-body finite-field
properties), with compatible reference data. Follow the supplied test driver and
README for the actual bundle. If SCS/RI is included, also run its spin-weight,
RI energy/component, parallel and field-response checks.

The public repository's old example logs illustrate output and table extraction.
They are not numerical references for the current GAMESS integration. Do not
accept an installation solely because it reproduces their rounded energies.
See the [manual](Manual.md#validation-and-troubleshooting) for diagnosing differences.
