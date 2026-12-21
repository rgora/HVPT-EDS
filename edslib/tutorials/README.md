# EDS, SCS-MP2 and response SAPT(DFT)

An English Jupyter tutorial with three inline structures: the water dimer (RHF),
hydroperoxyl–water HO₂···H₂O (UHF), and parallel-displaced benzene (RHF).

- [Read the tutorial and use the component/range sliders](https://rgora.github.io/HVPT-EDS/tutorials/eds-sapt/).
- [Open the notebook](EDS_and_SAPT_distance_scans.ipynb).
- [Open in Google Colab](https://colab.research.google.com/github/rgora/HVPT-EDS/blob/main/edslib/tutorials/EDS_and_SAPT_distance_scans.ipynb).
- [Download the notebook, code and calculation records](https://rgora.github.io/HVPT-EDS/tutorials/eds-sapt/eds-sapt-tutorial.zip).

Choose **Run all**. Reference mode is self-contained: geometries, numerical results
and calculation code are embedded in the notebook. It does not retrieve external
reference data or require Psi4. It regenerates Matplotlib figures and interactive 3Dmol.js
structures. The HTML plots in sections 7–11, 14 and 15 have **From / To** sliders for
both axes. The x range applies to all panels; choose a panel to adjust its y range
independently. **Full range** resets both axes in every panel.
Static notebook viewers can display the same figures as PNG images.

## Comparisons

The component bars pair five corresponding sectors:

| EDS | SAPT0 |
|---|---|
| First-order electrostatics | First-order electrostatics |
| Heitler–London exchange | First-order exchange |
| HF delocalisation | Induction + exchange-induction + higher-order HF correction |
| Direct dispersion | Direct dispersion |
| Exchange–delocalisation residual | Exchange-dispersion |

The relaxed MP2 electrostatic correlation correction is omitted only in these
bars, since SAPT0 has no intramonomer correlation. Its value is reported; adding
it to the displayed EDS sectors recovers CP-MP2. Full EDS totals and the MP2
correction plots retain it. Sector correspondence does not imply identical
partitions: in particular the EDS exchange–delocalisation residual contains more
than isolated exchange-dispersion.

Water and benzene also have SAPT(DFT)/PBE0 scans. They use **coupled FDDS/CPKS
dispersion**, not the uncoupled dispersion as the comparator for SCS-MP2.
The electrostatic comparison retains EDS first-order electrostatics plus its
relaxed MP2 correction. GRAC shifts are estimated separately for each isolated
monomer from its PBE0 vertical Delta-SCF ionisation potential plus neutral HOMO
energy. The grid is 99 radial × 590 spherical points. Psi4 1.11 supports
SAPT(DFT) only for closed-shell singlet fragments, so HO₂···H₂O uses SAPT0.

Benzene is S22 complex 11. Its CCSD(T)/CBS S22B reference is shown only at the
published geometry, with the source citation in the notebook. This is a check
of the actual MP2/SCS errors, not an assumption that scaling always helps.
The finite aug-cc-pVDZ basis contributes to errors against the CBS reference.

## Live calculations

Set `MODE = "live"`. This recomputes the scans and is substantially more expensive
than displaying the reference results. The embedded workers are written to
`.edslib-tutorial` only when needed. The notebook uses `CHEMISTRY_PYTHON`, an
existing Psi4 1.11 / edslib 1.1.0 environment, or a separate micromamba environment
in Linux x86-64 Colab. The notebook kernel is kept unchanged.

```bash
conda create -n edslib-tutorial -c conda-forge python=3.12 psi4=1.11 pip
conda activate edslib-tutorial
pip install 'git+https://github.com/rgora/HVPT-EDS.git@v1.1.0#subdirectory=edslib'
pip install jupyterlab matplotlib pandas
jupyter lab
```

Water and HO₂ use jun-cc-pVDZ; benzene uses aug-cc-pVDZ. Fitting bases are
aug-cc-pVDZ-JKFIT for SCF/electrostatics and aug-cc-pVDZ-RI for MP2/SAPT dispersion.
All electrons are correlated. The monomers remain rigid: R is the O···O distance
for water/HO₂ and the interplane distance for benzene, with fixed lateral offset.
The hydroperoxyl example is an idealised single hydrogen bond, not the measured
cyclic minimum. No scan is an optimisation, equilibrium constant or reaction rate.

## Files and outputs

The separate `*_scan.py` and `*_reference.json` files provide readable copies of
the calculation sources and records embedded in the notebook. Records include
settings, software versions, source energies, GRAC shifts, spin diagnostics and
energy-sum residuals. `conda-linux-64.lock` records the Linux chemistry packages.
`zoom_plot.py` supplies the notebook's self-contained SVG range controls.

Outputs go to `eds-sapt-output`: CSV/JSON tables, XYZ coordinates and SVG/PDF/PNG
figures. The geometry annotations do not treat intermolecular O···O separations
as covalent bonds. `make_thumbnail.py` regenerates the teaching-card image.

To render the executed notebook:

```bash
pip install nbconvert beautifulsoup4
python render_tutorial.py --output site
```

The documentation workflow publishes it under `/HVPT-EDS/tutorials/eds-sapt/`.
The tutorial, source code and reference records follow the repository's
LGPL-3.0-or-later licence; the S22 source and reference are attributed in the lesson.

Section 2 embeds the calculation coordinates in three interactive 3Dmol.js viewers,
with rotation, zoom, reset and XYZ download. The pinned viewer library is loaded
from a CDN; WebGL is required. GitHub may suppress interactive notebook output,
so use the published HTML tutorial or execute the notebook in Jupyter/Colab.
