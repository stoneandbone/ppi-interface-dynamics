# ppi-interface-dynamics

Code and data for Kwan & Bahar, *Ability to mediate essential dynamics and resilience to
mechanical stress define the selection of interfaces* (PNAS). The repository contains per-residue data file and scripts to generate the output data.

Archive: [10.5281/zenodo.25294974](https://doi.org/10.5281/zenodo.25294974) (Zenodo, all versions)

The study covers 10 protein assemblies and 18 unbound structures of their constituents
(`data/systems.csv`, Table S1). Three structures not in the original list include PP2A heterotrimer 8U1X, the ferredoxin reductase monomer 8PXL and the
ferredoxin 2E4Q (role `extra` in `systems.csv`).

## Quick start

```bash
conda env create -f environment.yml
conda activate ppi-interface-dynamics
python scripts/compute.py     
python scripts/figures.py      # for figure generation.
```

`compute.py` takes PDB IDs to run selected structures (`python scripts/compute.py 1M10 1AUQ`) and
`--workers N` to set the number of parallel processes.

## Workflow

```
data/structures/*.pdb ─┐
data/interfaces.csv ───┼─> scripts/compute.py ─> results/*.npy ─> scripts/figures.py ─> figures/*.png
data/systems.csv ──────┘          │                                (plotted panels)
                                  └──────────> results/pdb/*.pdb ─> PyMOL ─> structure panels
data/consurf/ ──────────────────────────────────────────────────────┘
```

## Layout

| Path | Content |
|---|---|
| `data/structures/` | `<PDB>_complex.pdb` (10) and `<PDB>_unbound.pdb` (18), from Docking Benchmark 5.5 or the PDB |
| `data/interfaces.csv` | Interfacial residues per chain: residues with buried surface area > 0 in PDBePISA |
| `data/pisa/` | PDBePISA interface files (`<PDB>_residue<interface>.xml`) behind `interfaces.csv` |
| `data/systems.csv` | Each structure: its complex, role, label and plot colour, in figure order |
| `data/consurf/` | ConSurf grades and conservation-scored structures, per chain |
| `scripts/scan.py` | Per-residue ANM perturbation scan |
| `scripts/hinges.py` | Global hinge detection (Zhang, Gur & Bahar, PNAS 2024), as in the ProDy build used for the paper |
| `scripts/compute.py` | Computes `results/` |
| `scripts/interfaces.py` | Rebuilds the interfacial residues of `interfaces.csv` from `data/pisa/` |
| `scripts/figures.py` | Draws `figures/` |
| `results/` | `<PDB>_<complex|unbound>_<quantity>.npy`, one value per residue (CA order) |
| `results/pdb/` | Structures with essentiality or square fluctuations in the B-factor column |

## Quantities

Every array has one entry per residue, in CA order of the structure file.

| File suffix | Quantity | Method |
|---|---|---|
| `interface_residues` | CA indices of (pre-)interfacial residues | `interfaces.csv` mapped onto the structure |
| `essentiality` | ESSA z-score | ANM, 10 global modes, cutoff 15 Å |
| `spectral_overlap` | Overlap of perturbed and unperturbed mode spectra | ANM, 10 modes |
| `relative_stiffness` | Change in mean effective spring constant, Δκ<sub>i</sub><sup>c</sup> | ANM, 10 modes |
| `mean_stiffness` | Mean effective spring constant of the unperturbed structure | ANM, 10 modes |
| `square_fluctuations` | Square fluctuations | GNM, 3 slowest modes |
| `hinge_residues` | CA indices of global hinge residues (complexes only) | GNM, modes 1–3 |

Essentiality, spectral overlap and relative stiffness come from one scan. Each residue is
perturbed by adding its non-CA heavy atoms to the CA network, and the Hessian is reduced back onto
the CA atoms. One eigen-solve per residue gives all three quantities. The values equal those of the
ProDy 2.6.1 functions `ESSA`, `calcSpectralOverlap` and `calcMechStiff` to 1e-12.

## Figures

| Output | Paper panel |
|---|---|
| `fig2a_essentiality_assemblies.png`, `fig2b_essentiality_unbound.png` | Fig. 2a, 2b |
| `fig3a_spectral_overlap_assemblies.png`, `fig3b_spectral_overlap_unbound.png` | Fig. 3a, 3b |
| `fig5a_…`, `fig5b_essentiality_vs_stiffness_*.png` | Fig. 5a, 5b |
| `fig5c_…`, `fig5d_relative_stiffness_*.png` | Fig. 5c, 5d |
| `fig6a_hinge_fraction.png` | Fig. 6a |
| `figS2_fig2cde_essentiality_kde.png` | Fig. S2; first row is Fig. 2c–e |
| `figS3_fig3cde_spectral_overlap_kde.png` | Fig. S3; first row is Fig. 3c–e |
| `figS6_fig5efg_relative_stiffness_kde.png` | Fig. S6; first row is Fig. 5e–g |
| `figS7_square_fluctuations_profiles.png` | Fig. S7 |

Structure panels (Figs. 1, 3f–g, 4, 6b, S1, S4, S5) were rendered in PyMOL from `results/pdb/`
and `data/consurf/`.

## Hinge residues

Hinge residues follow the global hinge site definition of Zhang, Gur & Bahar (PNAS 2024,
121:e2414333121): residues at the crossovers of GNM modes 1–3 (`scripts/hinges.py`). Different
settings were tested per complex to ensure a proper selection of hinge residues. After computation,
the location of each hinge along the eigenvectors was inspected, to keep the selection consistent
with that definition.

## Evolutionary conservation

Conservation scores come from ConSurf with default settings, run through the ConSurf Colab notebook:
<https://colab.research.google.com/github/BenTalLab/consurf/blob/master/consurf.ipynb>.
`data/consurf/` holds the outputs used in Fig. 4 and Fig. S5.

## Citation and license

Cite the paper and the Zenodo archive (see `CITATION.cff`). Code (`scripts/`) is under the MIT
License (`LICENSE`); data, results and figures are under CC-BY-4.0 (`LICENSE-DATA`).
