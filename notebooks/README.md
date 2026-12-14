# Figure Walkthrough Notebooks

These interactive Jupyter notebooks provide a transparent, panel-by-panel walkthrough of the analysis parameters, source data tables, calculations, and `matplotlib` plotting code used for each main figure in:

> **Current *Taenia solium* genomes hide multiple copies of the vaccine antigen genes *TSOL18* and *TSOL16***

Each notebook corresponds to **one main figure** and breaks it down into **individual panels** (Panel A, Panel B, Panel C, ...). Every notebook:

* imports the actual production module (`workflow/18_figures/fig<N>_*.py`) and `figstyle` engine so every individual panel matches the published manuscript figure **pixel-for-pixel**;
* prints all production parameters, thresholds, library lists, and layout constants explicitly;
* runs the exact `data_*()` builders step by step and displays the intermediate DataFrames (e.g., filtered split-read junctions, joint-likelihood intervals, frozen OAF counts, egg spliced-fragment tables, and split/disrupted model proportions);
* renders **each panel individually** via the exact `draw_*()` and `key_*()` functions without overwriting any files under `figures/final/`.

## Main Figure Walkthroughs

| Notebook | Individual panels generated | Production script |
|---|---|---|
| [`Fig1_study_design.ipynb`](Fig1_study_design.ipynb) | **Panel A** (locus-collapse schematic), **Panel B** (28-species × 9 evidence-layer matrix), **Panel C** (*T. solium* genomic & 33 RNA-seq libraries) | `workflow/18_figures/fig1_design.py` |
| [`Fig2_tsol18_locus.ipynb`](Fig2_tsol18_locus.ipynb) | **Panel A** (*TSOL18* contigs across 4 assemblies), **Panel B** (read depth, GC, N/H69Y & gene track on `contig_01408`), **Panel C** (split-read junction census), **Panel D** (compatible vs excluded arrangements) | `workflow/18_figures/fig2_tsol18_locus.py` |
| [`Fig3_18k_unit_species.ipynb`](Fig3_18k_unit_species.ipynb) | **Panel A** (cross-species 18K unit & flank loci), **Panel B** (*T. multiceps* LG5 array & dot plot), **Panel C** (PacBio junction support), **Panel D** (units per PacBio read, *n* = 435), **Panels E & F** (J-sequence typing & interval-spanning reads) | `workflow/18_figures/fig3_18k_unit_species.py` |
| [`Fig4_copy_number_and_variants.ipynb`](Fig4_copy_number_and_variants.ipynb) | **Panel A** (haploid copy numbers & joint-likelihood CIs), **Panel B** (*TSOL18* H69Y read fractions & Clopper-Pearson CIs), **Panel C** (*TSOL16B* sites), **Panel D** (single-copy heterozygosity control), **Panel E** (cross-species 18K copies) | `workflow/18_figures/fig4_copy_number.py` |
| [`Fig5_oaf_family_and_limits.ipynb`](Fig5_oaf_family_and_limits.ipynb) | **Panel A** (frozen OAF/oncA-like species matrix & BUSCO completeness), **Panel B** (simulated-divergence recall curve & held-out specificity), **Panel C** (*T. multiceps* vs empty *H. microstoma* positional synteny) | `workflow/18_figures/fig5_family.py` |
| [`Fig6_gene_models.ipynb`](Fig6_gene_models.ipynb) | **Panel A & inset** (*TSOL18* curated vs WBPS19/GenBank models, splice arches & intron-2 acceptor choice), **Panel B** (split *Tsol15* gene joined by mRNA/EST), **Panel C** (evidence-class tile grid across all 42 OAF models) | `workflow/18_figures/fig6_gene_models.py` |
| [`Fig7_stage_transcription_tsol.ipynb`](Fig7_stage_transcription_tsol.ipynb) | **Panel A** (egg rep 1 vs rep 2 spliced fragments on coding & 3′-UTR introns), **Panel B** (spliced exon-fragment share: eggs vs metacestodes), **Panel C** (stage-group coding-intron spliced support across 33 libraries) | `workflow/18_figures/fig7_stage_tsol.py` |
| [`Fig8_stage_transcription_taeniids.ipynb`](Fig8_stage_transcription_taeniids.ipynb) | **Section 1–2** (cross-species per-type summed TPM heatmap & split/disrupted `k/n` counts), **Section 3** (total OAF TPM stage profiles across *T. multiceps*, *E. multilocularis*, and *E. granulosus*) | `workflow/18_figures/fig8_stage_taeniids.py` |

## Running the notebooks

All 8 notebooks run in ~1–2 seconds each on a fresh clone using only standard Python packages (`numpy`, `pandas`, `scipy`, `matplotlib`, `jupyter`):

```bash
jupyter lab notebooks/
```

To regenerate the journal-formatted composite multi-panel PDF/SVG/TIF files (including Supplementary Figures S1–S25 and Tables 1–3 / S1–S28), see [`workflow/18_figures/build_all.sh`](../workflow/18_figures/build_all.sh) and [`figures/README.md`](../figures/README.md).

### Legacy 2024 notebook

`01_taenia_solium_adhesome_pipeline_demo.ipynb` (with [`LEGACY.md`](LEGACY.md)) belongs to the superseded 2024 BLASTX pipeline (v1.0.0) and is kept solely for provenance ([`docs/LEGACY.md`](../docs/LEGACY.md)).
