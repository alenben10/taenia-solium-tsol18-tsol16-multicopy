# Figure-Replication Notebooks

These Jupyter notebooks replicate every figure in the manuscript:

> **Current *Taenia solium* genomes hide multiple copies of the vaccine antigen genes *TSOL18* and *TSOL16***

Each notebook executes the unmodified production figure script from [`workflow/18_figures/`](../workflow/18_figures/) inside an isolated shadow directory (`notebooks/_output/`, git-ignored) via [`notebook_helpers.py`](notebook_helpers.py), displays the freshly rendered figure inline, and checks exact replication of the exported plot-data table (`<FigID>_data.tsv`) against the committed reference in [`figures/final/`](../figures/final/) (or [`figures/graphical_abstract/`](../figures/graphical_abstract/)). Running any notebook never overwrites committed files under `figures/`.

## Main Figures

| Notebook | Figures | Source script(s) |
|---|---|---|
| [`Fig1_study_design.ipynb`](Fig1_study_design.ipynb) | **Fig 1** (study design, 28-species evidence matrix, *T. solium* material) & **Graphical Abstract** | `fig1_design.py`, `graphical_abstract.py` |
| [`Fig2_tsol18_locus.ipynb`](Fig2_tsol18_locus.ipynb) | **Fig 2** (*TSOL18* locus: assembled contigs, read depth, split-read junctions, compatible arrangement) | `fig2_tsol18_locus.py` |
| [`Fig3_18k_unit_species.ipynb`](Fig3_18k_unit_species.ipynb) | **Fig 3** (18K unit across *Taenia* species and the *T. multiceps* LG5 array in PacBio long reads) | `fig3_18k_unit_species.py` |
| [`Fig4_copy_number_and_variants.ipynb`](Fig4_copy_number_and_variants.ipynb) | **Fig 4** (haploid copy numbers of *TSOL18*, *TSOL16*, *Tso31*; Y69 & TSOL16B paralogous variants; cross-species 18K copies) | `fig4_copy_number.py` |
| [`Fig5_oaf_family_and_limits.ipynb`](Fig5_oaf_family_and_limits.ipynb) | **Fig 5** (distribution of the FnIII-like oncosphere-antigen family, simulated divergence recall, *H. microstoma* positional synteny) | `fig5_family.py` |
| [`Fig6_gene_models.ipynb`](Fig6_gene_models.ipynb) | **Fig 6** (curated *TSOL18* and OAF gene models, spliced-read support, split genes across contigs, evidence classes) | `fig6_gene_models.py` |
| [`Fig7_stage_transcription_tsol.ipynb`](Fig7_stage_transcription_tsol.ipynb) | **Fig 7** (*T. solium* egg spliced fragments and stage transcription across 33 RNA-seq libraries) | `fig7_stage_tsol.py` |
| [`Fig8_stage_transcription_taeniids.ipynb`](Fig8_stage_transcription_taeniids.ipynb) | **Fig 8** (stage-specific TPM sums of OAF types across *T. multiceps*, *E. multilocularis*, and *E. granulosus*) | `fig8_stage_taeniids.py` |

## Supplementary Figures

| Notebook | Figures | Focus |
|---|---|---|
| [`FigS01_S10_loci_copy_number_and_variants.ipynb`](FigS01_S10_loci_copy_number_and_variants.ipynb) | **Fig S1 – Fig S10** | Contigs (*TSOL16*, *Tso31*/*TSO45*), depth tracks, GC response & reproducibility, *T. multiceps* PacBio molecules & digest, per-locus OAF/oncA copy numbers, dosage ECDFs, genome collapse & 21-mer spectra, genotype & *TSO45* read variants, cross-species 18K copy number |
| [`FigS11_S16_family_boundary_structure_and_recall.ipynb`](FigS11_S16_family_boundary_structure_and_recall.ipynb) | **Fig S11 – Fig S16** | Single-linkage boundary band, floor × margin sensitivity grid, unit t-SNE embedding, ESMFold/TM-score structure test, 72 stable bipartition groups, held-out & simulated divergence recall |
| [`FigS17_S19_synteny_expansion_and_adhesion_census.ipynb`](FigS17_S19_synteny_expansion_and_adhesion_census.ipynb) | **Fig S17 – Fig S19** | Positional synteny arrays across taeniids & *H. microstoma*, family-agnostic taeniid expansion screen, genome-wide adhesion-domain & host-interface census |
| [`FigS20_S25_gene_models_and_expression.ipynb`](FigS20_S25_gene_models_and_expression.ipynb) | **Fig S20 – Fig S25** | Splice-arc structures of other OAF models, egg evidence calibration, *T. solium* RNA-seq PCA/QC, adhesion-domain expression, comparator per-gene OAF & oncA-like stage profiles |

## Running the notebooks

### Requirements

* Python 3 with `numpy`, `pandas`, `scipy`, `matplotlib >= 3.11`, `Pillow`, and `jupyter` (the repository's `adhesome` conda environment from [`envs/adhesome.yml`](../envs/adhesome.yml) pins all scientific packages; `notebook_helpers.py` automatically detects the `adhesome` environment when launched from another Jupyter kernel, or you can set `ADHESOME_FIGURE_PYTHON=/path/to/python`).

```bash
jupyter lab notebooks/
```

### Data availability on a fresh clone

* **29 of 34 figures** (Main Figures **Fig 1–5, Fig 7–8**, **Graphical Abstract**, and Supplementary Figures **Fig S1–S10, Fig S12, Fig S14–S17, Fig S19, Fig S21–S25**) have 100% of their inputs tracked directly in git and re-render live on a fresh clone with no extra downloads.
* **5 figures** (**Fig 6, Fig S11, Fig S13, Fig S18, Fig S20**) also read large raw annotation/junction/screen files (`>10 MB` deposit items listed in [`docs/DEPOSIT_PLAN.md`](../docs/DEPOSIT_PLAN.md)). All five notebooks were executed on the full dataset before committing so their rendered outputs are preserved inline; on a bare clone without those deposit files, `notebook_helpers.replicate_figure()` reports the missing paths cleanly and loads the git-tracked reference plot and `figures/final/<FigID>_data.tsv`.

### Legacy 2024 notebook

`01_taenia_solium_adhesome_pipeline_demo.ipynb` (with [`LEGACY.md`](LEGACY.md)) belongs to the superseded 2024 BLASTX pipeline (v1.0.0) and is kept solely for provenance ([`docs/LEGACY.md`](../docs/LEGACY.md)).
