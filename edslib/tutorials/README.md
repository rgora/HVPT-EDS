# EDS and SAPT distance scans

An English Jupyter tutorial for the **water dimer (RHF)** and **hydroperoxyl–water,
HO₂···H₂O (UHF)**, with Matplotlib figures, numerical checks and editable code.

- [Read the rendered tutorial and explore the component slider](https://rgora.github.io/HVPT-EDS/tutorials/eds-sapt/).
- [Open the notebook on GitHub](EDS_and_SAPT_distance_scans.ipynb).
- [Open in Google Colab](https://colab.research.google.com/github/rgora/HVPT-EDS/blob/main/edslib/tutorials/EDS_and_SAPT_distance_scans.ipynb).
- [Download the notebook, worker and data together](https://rgora.github.io/HVPT-EDS/tutorials/eds-sapt/eds-sapt-tutorial.zip).

Choose **Run all**. The default `reference` mode regenerates the figures from
18 calculated geometries without installing Psi4. It checks the asset hashes,
input settings, decomposition sums and agreement of the directly comparable
EDS/SAPT terms. No synthetic energies are substituted for calculations.

## Recompute

Change `MODE = "live"` in the first code cell. The notebook uses the Python named
by `CHEMISTRY_PYTHON`, or its own Python if Psi4 1.11 and edslib 1.1.0 are available.
In Linux x86-64 Colab it can install a separate chemistry environment using the
provided package lock. The notebook kernel is kept unchanged; the worker runs
in that environment as a subprocess. The first live Colab run downloads native
packages and needs more time and disk space than reference mode.

For a local chemistry environment:

```bash
conda create -n edslib-tutorial -c conda-forge python=3.12 psi4=1.11 pip
conda activate edslib-tutorial
pip install 'git+https://github.com/rgora/HVPT-EDS.git@v1.1.0#subdirectory=edslib'
pip install jupyterlab matplotlib pandas xyzrender==0.3.8
jupyter lab
```

The exact Linux environment used for the shipped calculations is recorded in
`conda-linux-64.lock` (explicit conda URLs and MD5 values). It can be installed
with `micromamba create -p /path/to/environment --file conda-linux-64.lock`;
install edslib from the pinned tag afterwards. The Python worker needs Psi4,
edslib and NumPy, not a running Jupyter server.

```bash
python -c 'import json,eds_sapt_scan; print(json.dumps(eds_sapt_scan.DEFAULT_SETTINGS))' > settings.json
python eds_sapt_scan.py settings.json results.json --threads 4 --memory-gb 4
```

An interrupted scan resumes from the output JSON only if both its settings and
worker checksum match. Edit the basis, distance grid or SCS weights in the
notebook and choose live mode. For another geometry, copy the worker, edit its
`geometry` function and set `CUSTOM_WORKER` to that file.

## Models and provenance

- 9 rigid O···O distances per complex: 2.4, 2.6, 2.8, 3.0, 3.2, 3.5, 4.0, 4.8 and 6.0 Å.
- jun-cc-pVDZ orbital basis; aug-cc-pVDZ-JKFIT for SCF/electrostatics and
  aug-cc-pVDZ-RI for MP2/SAPT dispersion; all electrons correlated.
- HF, MP2 and standard SCS-MP2 EDS, compared with SAPT0 at the same nuclear geometry.
- Psi4 1.11, edslib 1.1.0; 4 threads and 4 GB assigned to the reference worker on WCSS.
- Water geometry from the edslib validation example. The HO₂ geometry is an
  explicitly defined single-hydrogen-bond model, **not** the experimentally
  assigned cyclic complex or an optimised structure.
- All energy components, geometries, software versions, spin diagnostics and
  numerical residuals are in `eds_sapt_reference.json`.

The directly comparable quantities are ELST10 and unscaled direct DISP20.
The component bars show all seven terms of the SAPT0 equation, with separate
dispersion and exchange-dispersion. Symbols follow the edslib theory definitions
and Psi4 SAPT equations. The grouped SAPT induction used in sector comparisons
contains response induction, exchange-induction and the higher-order HF correction;
it is not interchangeable with EDS HF delocalisation.
The scan does not calculate atmospheric populations, equilibrium constants or
reaction rates. References for the HO₂ context and observed complex are in the notebook.

## Files and figures

The notebook exports CSV/JSON tables and SVG/PDF/PNG figures into
`eds-sapt-output/`. The public notebook includes executed output figures. Molecular structures use
xyzrender 0.3.8 with its Paton preset, from the exact scan coordinates, with
XYZ/SVG/PDF/PNG exports. The O···O separation is written in the caption, not
as a covalent-bond annotation.
`eds_sapt_scan.py` is the complete electronic-structure worker. The notebook
retrieves the small reference assets from an immutable Git commit if they are
not available beside it, and verifies their checksums.

`make_thumbnail.py` regenerates the teaching-card image from the same reference data.

`render_tutorial.py` converts the executed notebook into HTML and adds a
browser-side component inspector using the calculated data. Rendering does not
run quantum-chemistry calculations:

```bash
pip install nbconvert beautifulsoup4
python render_tutorial.py --output site
```

The project documentation workflow publishes this site under
`/HVPT-EDS/tutorials/eds-sapt/`. This tutorial, worker and reference data follow
the repository's LGPL-3.0-or-later licence.
