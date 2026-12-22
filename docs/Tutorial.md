# Tutorial: a water-dimer calculation

For the independent Psi4 implementation, see the
[edslib command-line and qjob tutorial](../edslib/docs/tutorial.md).

This tutorial uses the public helpers to prepare an input and export EDS tables.
Running the calculation requires GAMESS compiled with the EDS integration;
`RUNTYP=EDS` is not supplied by an unmodified GAMESS installation. See
[installation and patch access](Installation.md) first.

## Install the helpers

Use Python 3 and NumPy. For example, create a separate environment and clone
this public repository:

```sh
git clone https://github.com/rgora/edslib.git
cd edslib
export HVPT_EDS="$PWD"
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install numpy
python3 "$HVPT_EDS/xyz2eds.py" -h
python3 "$HVPT_EDS/geds.py" -h
```

Keep this environment active and retain `HVPT_EDS` as the absolute checkout path
in the commands below. The helper scripts do not install or compile GAMESS.

## Prepare the geometry and input

Work in a separate directory so that generated inputs and tables do not overwrite
the repository examples:

```sh
mkdir -p "$HOME/eds-water-example"
cd "$HOME/eds-water-example"
cp "$HVPT_EDS/examples/h2o-hoh.xyz" .
cp "$HVPT_EDS/examples/gamess.tmpl" .
python3 "$HVPT_EDS/xyz2eds.py" h2o-hoh.xyz
```

The script reads `gamess.tmpl` from the current directory and replaces its
`@data` placeholder with GAMESS coordinates. It writes `h2o-hoh.inp`. If the
template is absent, the script writes a default template and exits; review that
template and run the command again. Existing generated inputs can be overwritten.

The example contains two neutral singlet water monomers, with their atoms grouped
consecutively. Its fragment specification is:

```text
 $EDS MCH(1)=0,0 MMUL(1)=1,1 MNR(1)=3 $END
```

Atoms 1–3 belong to the first water and 4–6 to the second. `MNR` gives the last
atom of each monomer except the final one; it does not give a list of fragment
sizes. Inspect atom order, charges and multiplicities before every new system.
For fragments containing 3, 4 and 2 atoms, the boundaries would be `MNR(1)=3,7`.
The helper does not infer a chemically meaningful fragmentation from the XYZ file.

The supplied template requests RHF/MP2 EDS, the `CCD` orbital basis, direct SCF,
MP2 properties and tight integral/SCF thresholds. It is a starting example.
Review `$SYSTEM MWORDS` and `MEMDDI` for your build and process count, and check
orbital-basis convergence for the intended application. Keep input cards within
80 columns. The [manual](Manual.md) explains the EDS controls.

## Run with the configured EDS executable

After configuring the installation's `rungms`, a typical direct invocation is:

```sh
export GAMESS_ROOT=/absolute/path/to/your/patched/gamess
"$GAMESS_ROOT/rungms" h2o-hoh eds 2 > h2o-hoh.log 2>&1
```

Here `eds` is the executable version label used during linking and `2` is the
requested compute-process count in the usual `rungms` interface. Substitute the
values and launcher required by your installation. Run inside an appropriate
resource allocation when using a scheduler. A scheduler wrapper such as
[`qjob`](https://github.com/rgora/qjob) may provide a configured `Gamess` command;
its installation-specific profile is separate from the scientific input.

Use a separate scratch directory for concurrent calculations and enough space
for the chosen integral and MP2 paths. Verify normal termination and every
requested EDS configuration in the full output before analysing the tables.
A table printed before an interrupted calculation does not establish completion.

## Export the tables

Run the public parser in a fresh output directory:

```sh
mkdir tables
cd tables
python3 "$HVPT_EDS/geds.py" -o csv -e kJ ../h2o-hoh.log
```

The parser writes tables such as `energies.csv` in the current directory.
It accepts several log files for tabulation. Use `-o txt` or `-o tex` for text
or LaTeX output, and `-e au` for hartree. Consult its help for property units,
sorting and relative values. Use separate directories for alternative exports
because filenames are reused. The public parser is a historical table exporter;
it is not a completeness or SCS/RI validation tool. New spin-resolved diagnostics
should be read in the full log or with tools supplied with the current patch.

To try table extraction before compiling GAMESS, substitute
`"$HVPT_EDS/examples/h2o-hoh.log"` for the newly calculated log. That file is a
historical illustration, not a reference calculation for the current integration.

## Interpret the result

Read `DE(HL)` as electrostatics plus HL exchange, `DE(HF)` as `DE(HL)` plus HF
delocalisation, and `DE(MP2)` as `DE(HF)` plus the correlation interaction energy.
With RHF `E2DEC`, the latter is EL12 plus DISP20 plus the residual EXDEL2.
The residual contains several effects and is not a separate charge-transfer or
pure same-spin energy. See the [theory](Theory.md) for precise definitions.

For larger aggregates, examine the body-resolved tables as well as the total.
For solvent calculations, examine the `DG` tables and the complete environment
specification. Add [SCS/RI options](Theory.md#scs-and-ri) only to an executable containing
the corresponding update, and validate their effect for the chosen system.

## Independent finite-field calculations with FF.py

[FF.py](https://github.com/rgora/FF.py) generates separate input files for
individual static fields, aggregates the calculated energies/dipoles and
estimates derivatives. This is useful for interaction-induced properties when
the tight convergence required at every field makes a combined finite-field
run difficult to complete. A failed field can be rerun separately before the
complete set is analysed. GAMESS also has a native finite-field driver.

For EDS, differentiate each interaction-energy component using the same fields,
fragment definitions, complex-centred basis and response/environment convention.
Use sufficient energy print precision and check derivative convergence with the
field step. Separate jobs improve recovery from individual failures but do not
relax the required numerical accuracy. Keep the native multi-field output
separate from the independent-field collection.

Consult the [FF.py theory](https://github.com/rgora/FF.py/blob/master/Theory.md)
and [tutorial](https://github.com/rgora/FF.py/wiki/Tutorial) for formulas and
field generation. The public FF.py currently retains Python 2 syntax and has
specific mixed-component and density-export limitations documented there.
It has not been qualified against the current EDS output by this documentation
update. Check parser completeness and component identities before using it for
production derivatives.
