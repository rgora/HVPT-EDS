# Tutorial: edslib from the command line, Python and qjob

Run a water dimer with the command-line program, calculate HO₂···H₂O by importing
edslib in a Python script, and submit a benzene-stacking calculation with qjob.
All three examples read geometries from ordinary Psi4 molecule blocks.

## Install edslib and prepare the inputs

Use an existing Psi4/edslib installation, or create one:

```bash
conda create -n edslib -c conda-forge python=3.12 'psi4>=1.11' pip
conda activate edslib
python -m pip install 'git+https://github.com/rgora/edslib.git@v1.1.0#subdirectory=edslib'
git clone https://github.com/rgora/edslib.git edslib-source
mkdir edslib-example
cd edslib-example
edslib --help
```

Copy the molecule blocks below into files with the indicated names. The copy
button in each code block copies the complete input.

[water.psi4mol](https://github.com/rgora/edslib/blob/main/edslib/examples/water.psi4mol) contains two neutral singlets. Each
fragment starts with its charge and multiplicity (`0 1`); `--` separates the
fragments. Coordinates are in ångström. Keep atom order and fragment definitions
consistent when changing the geometry.

## Run the water dimer directly

Save as `water.psi4mol`:

```text
# water dimer (Angstrom)
0 1
O     0.1316968225   -0.0350975100   -0.0001441987
H     1.0872348658    0.1020705618   -0.0000402920
H    -0.2399098472    0.8479059355    0.0000086295
--
0 1
O     3.0160306958    0.1235572426    0.0001033225
H     3.3642874604   -0.3485690120    0.7598724371
H     3.3643840407   -0.3482833035   -0.7597998988
units angstrom
symmetry c1
no_reorient
no_com
```

On a workstation, or inside a compute allocation:

```bash
edslib water.psi4mol --basis aug-cc-pvdz --level mp2 \
  --scf-type df --mp2-type df --threads 2 --memory '4 GB' \
  --camm --json water.json --output water.out > water.table
```

The command writes the component table to `water.table`, the complete Psi4
output to `water.out`, and machine-readable results to `water.json`.
`--scf-type df --mp2-type df` selects density fitting for SCF and MP2.
`--camm` additionally evaluates distributed-multipole electrostatics and
penetration for this closed-shell example; it can be omitted.

Check that the command finishes successfully. Read `DE(HF)`, `DE(MP2)` and
`DE(MP2)SCS` as counterpoise interaction energies at the frozen monomer
geometries. These are electronic energies, without deformation, zero-point or
thermal corrections. JSON components are in hartree; the printed table also
contains kcal/mol. The [usage guide](usage.md) lists the component keys and
additional options. With the supplied geometry and edslib 1.1.0 / Psi4 1.11,
the command gives −3.5336, −4.3639 and −3.9069 kcal/mol, respectively.

## Calculate HO₂···H₂O from a Python script

[ho2_water.psi4mol](https://github.com/rgora/edslib/blob/main/edslib/examples/ho2_water.psi4mol) uses the idealised hydrogen-bond
geometry from the distance-scan lesson, with O···O = 3.0 Å. HO₂ is a neutral doublet
(`0 2`) and water a neutral singlet (`0 1`); edslib therefore selects UHF.
This is a fixed approach geometry, not an optimised atmospheric complex.

Save as `ho2_water.psi4mol`:

```text
# Idealised HO2...H2O hydrogen bond; O...O R = 3.0 angstrom
0 2
O 0.000000000000 0.000000000000 0.000000000000
O -1.330000000000 0.000000000000 0.000000000000
H 0.234664238732 0.941186854488 0.000000000000
--
0 1
O 0.725765686799 2.910887178828 0.000000000000
H 0.867535396566 3.479494427714 0.756848059988
H 0.867535396566 3.479494427714 -0.756848059988
units angstrom
symmetry c1
no_com
no_reorient
```

Save the following script as `ho2_water.py` in the same directory:

```python
"""Run UHF-based EDS for HO2...H2O from a Psi4 molecule file.

Run from the directory containing ho2_water.psi4mol: python ho2_water.py
"""
import psi4

import edslib

psi4.set_memory("4 GB")
psi4.set_num_threads(2)
psi4.core.set_output_file("ho2_water.out", False)
psi4.set_options({"basis": "aug-cc-pvdz", "scf_type": "df", "mp2_type": "df"})

molecule = edslib.read_geometry("ho2_water.psi4mol")
result = edslib.run(molecule, level="mp2")
print(result.table())
result.to_json("ho2_water.json")
```

Run it on a workstation or inside a compute allocation:

```bash
python ho2_water.py > ho2_water.table
```

The Python script is the calculation input; `ho2_water.psi4mol` supplies the
geometry. `edslib.read_geometry()` reads the two-fragment molecule, and
`edslib.run()` returns an `EDSResult` with the energy components. The script
writes the component table to `ho2_water.table`, the Psi4 log to `ho2_water.out`,
and the results in hartree to `ho2_water.json`.

The JSON `reference` should be `uhf`. Check that the SCF converged and that the
script completed successfully. The multipole extension is restricted to
closed-shell fragments, so this example uses the default `camm=False`.

## What is qjob?

[qjob](https://github.com/rgora/qjob) is a collection of command-line wrappers for
submitting computational-chemistry calculations to Slurm or running them
locally. It prepares the job script, selects a configured program environment,
and handles allocated resources and scratch. It does not install Psi4 or
edslib. Its `Edslib` command (capital **E**) runs the lowercase `edslib` CLI for
`.psi4mol` inputs; it also accepts Python and Psithon files.

Download the wrappers with `git clone https://github.com/rgora/qjob.git`, then
follow the [installation instructions](https://github.com/rgora/qjob#install)
and [edslib adapter guide](https://github.com/rgora/qjob/blob/main/README-EDSLIB.md).
On a managed cluster, use the installed `Edslib` command and site configuration.
The edslib environment must be available on the compute nodes; `-v 1.1.0`
selects its versioned installation. `--env /absolute/path/to/env.sh` can select
another configured environment. Keep personal allocation/account settings in
your private qjob configuration.

The filename extension selects how `Edslib` runs the input: `.psi4mol` invokes
the edslib CLI, while `.py` runs a Python script. For example, submit the script
from the previous section with:

```bash
Edslib -v 1.1.0 -c 4 -m 8 -t 1 -s local:8g ho2_water.py
```

Keep `ho2_water.psi4mol` in the same directory: the script reads it there.
With `.py`, `--args` passes arguments to your script; with `.psi4mol`, it passes
edslib CLI options. qjob sets Psi4 threads and memory from the allocation,
overriding the resource settings in the example script. The Python script
chooses its output filenames; its printed table goes into qjob's
`ho2_water-<jobid>.log`.

## Benzene stacking: MP2 and SCS from one job

[benzene_pd.psi4mol](https://github.com/rgora/edslib/blob/main/edslib/examples/benzene_pd.psi4mol) is the parallel-displaced
benzene dimer, S22 complex 11. Its interplane separation is 3.360813 Å.

Save as `benzene_pd.psi4mol`:

```text
# Parallel-displaced benzene: S22 complex 11; interplane R = 3.360813 angstrom
0 1
C -1.047825200000 -1.421673600000 0.000000000000
C -1.454503400000 -0.855445900000 1.206204800000
C -1.454503400000 -0.855445900000 -1.206204800000
C -2.266797000000 0.277161000000 1.206953900000
C -2.671478100000 0.845021100000 0.000000000000
C -2.266797000000 0.277161000000 -1.206953900000
H -1.133853400000 -1.292059300000 -2.142315000000
H -2.582494300000 0.716306600000 -2.143797700000
H -3.303042200000 1.723270000000 0.000000000000
H -2.582494300000 0.716306600000 2.143797700000
H -1.133853400000 -1.292059300000 2.142315000000
H -0.406025300000 -2.291904900000 0.000000000000
--
0 1
C 1.047825200000 1.421673600000 -0.000000000000
C 1.454503400000 0.855445900000 -1.206204800000
C 1.454503400000 0.855445900000 1.206204800000
C 2.266797000000 -0.277161000000 -1.206953900000
C 2.671478100000 -0.845021100000 -0.000000000000
C 2.266797000000 -0.277161000000 1.206953900000
H 0.406025300000 2.291904900000 -0.000000000000
H 1.133853400000 1.292059300000 2.142315000000
H 2.582494300000 -0.716306600000 2.143797700000
H 3.303042200000 -1.723270000000 -0.000000000000
H 2.582494300000 -0.716306600000 -2.143797700000
H 1.133853400000 1.292059300000 -2.142315000000
units angstrom
symmetry c1
no_com
no_reorient
```

Preview a Slurm script without submitting it:

```bash
Edslib --debug -v 1.1.0 -c 4 -m 8 -t 1 -s local:8g \
  --args '--basis aug-cc-pvdz --scf-type df --mp2-type df --level scs-mp2 --json benzene_pd.json' \
  benzene_pd.psi4mol > benzene-job.sh
```

`-c 4` requests four threads, `-m 8` reserves 8 GiB per node, `-t 1` is one hour,
and `-s local:8g` selects local-disk scratch through the site profile. The adapter
limits Psi4 to 90% of the memory reservation by default. Omit `--debug` to submit.
On WCSS, leave the partition unspecified so Slurm selects it from the walltime.

For a molecule input, qjob writes `<basename>.out`, `<basename>-<jobid>.log`
and the JSON file requested through `--args`. Work in a separate directory for
each concurrent calculation: the `.out` and JSON filenames are reused.

Submit it with the same orbital basis as the
[distance-scan lesson](https://rgora.github.io/eds-sapt_nb/):

```bash
Edslib -v 1.1.0 -c 4 -m 8 -t 1 -s local:8g \
  --args '--basis aug-cc-pvdz --scf-type df --mp2-type df --level scs-mp2 --json benzene_pd.json' \
  benzene_pd.psi4mol
squeue -u "$USER"
```

After the job leaves the queue, check
`sacct -j JOBID --format=JobID,State,ExitCode` and the calculation output.

`--level scs-mp2` selects the SCS interaction energy while retaining both the
unscaled and scaled components. Do not run MP2 a second time just to obtain
SCS-MP2. After successful completion, compare the two totals:

```bash
python3 - <<'PY'
import json
from math import isclose
with open('benzene_pd.json') as stream:
    data = json.load(stream)
e = data['components_hartree']
for key in ('DE(HF)', 'DE(MP2)', 'DE(MP2)SCS'):
    print(f'{key:14s} {e[key] * 627.5094740631: .6f} kcal/mol')
os, ss = data['details']['scs_scales']
assert isclose(e['DE(MP2)SCS'], e['DE(HF)'] +
               os * e['E(MP,2)OS'] + ss * e['E(MP,2)SS'], abs_tol=1e-10)
PY
```

Standard SCS-MP2 uses opposite-spin and same-spin factors of 6/5 and 1/3.
For this geometry, the all-electron aug-cc-pVDZ command above gives
CP-MP2 = −4.2741 and CP-SCS-MP2 = −2.2396 kcal/mol, compared with
the S22B CCSD(T)/CBS reference of −2.654 kcal/mol
([Marshall et al., JCP 135, 194102](https://doi.org/10.1063/1.3659142)).
Spin scaling reduces overbinding in this example; finite-basis effects remain,
and this is not a general guarantee of improved accuracy. The lesson also
compares SCS-MP2 with **SAPT(DFT) using coupled-response dispersion**.

![MP2 and SCS-MP2 interaction energies of the supplied benzene stack](images/benzene-scs.svg)

To draw the same comparison from your JSON file:

```bash
python -m pip install matplotlib
python ../edslib-source/edslib/examples/plot_stacking_scs.py benzene_pd.json \
  --reference -2.654 --output benzene-scs.svg
```

The dashed line is the S22B CCSD(T)/CBS value for the **supplied geometry**.
Omit `--reference` when changing the geometry unless you have a matching reference.
