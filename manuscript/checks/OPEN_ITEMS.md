# Open Items Requiring Action Before Submission

Compiled during manuscript assembly from section markers, drafting notes (`*_NOTES.md`), `results/integrated/WRITERS_BRIEF.md` (§6), `figures/README.md`, and `manuscript/final/references.tsv`.

---

## 1. Needs the Owner

### A. Manuscript metadata, authorship, funding, and DOIs (inline `[OWNER]` placeholders)
1. **Authors, affiliations, and corresponding author** — `[OWNER: authors]`, `[OWNER: affiliations]`, `[OWNER: corresponding author]` in `manuscript/final/manuscript.md` (title page) and `supplementary_information.md`.
2. **Acknowledgements and funding** — `[OWNER: acknowledgements]` and `[OWNER: funding statement]` in `manuscript/final/manuscript.md`.
3. **Repository and Zenodo deposit DOIs + data licence** — Upload Zenodo records Z1–Z5 per `docs/DEPOSIT_PLAN.md` (Z1 UniProtKB 2026_04 library first, irreplaceable), confirm the data-product licence (`LICENSE-DATA.md` proposal CC BY 4.0; `docs/DATA_LICENCES.md` rows to be confirmed), and replace `[OWNER: repository DOI]`, `[OWNER: deposit DOI]`, `[OWNER: Z1..Z5 DOIs]`, `[OWNER: GitHub repository URL and release tag]`, and `[OWNER: data-product licence]` in `02_methods.md` and `manuscript/final/manuscript.md`.

### B. Scientific & editorial sign-offs (`WRITERS_BRIEF.md` §6 and gated keys)
4. **Negative-control sign-off on WBPS19 loci without a gene model (`requires_negctrl_review`)** — GPU negative controls finished (`0` false high-confidence domain-confirmed loci in 20.0 Mb; one-sided 95% upper bound `18.3` per genome, `locval_negative_control_per_genome`, status `ok`). However, `loci__n_loci_domain_confirmed_set_novel__tsol_wbps` (`22`, and `11` passing TE filter) still carries status `requires_negctrl_review` in `results/integrated/key_numbers.tsv`. Owner review is required before deciding whether to quote those counts in the main text (`manuscript/final/manuscript.md` Results marker `[OWNER: sign off on requires_negctrl_review keys ...]`).
5. **TSOL18 vaccine construct residue 69** — Public records (`AF017788.1` Y69 vs `KY270461.2`, `AM774400.1`, `HQ318713.1` H69) do not establish which residue 69 the registered TSOL18 vaccine construct carries (`config/literature_facts.tsv` LF07). The manuscript currently makes no claim on which copy the vaccine represents.
6. **Queries to depositors and primary authors** (`reviews/round1/owner_decisions.md` §4; not sent by any agent):
   - Pairing of cysticercus scolex and bladder-wall RNA-seq libraries (`GEO GSE266860` / `PRJNA1108604`).
   - Provenance of the two Peruvian assemblies (`GCA_002082475.1`, `GCA_002221735.1`) and `PRJNA183343` reads (`SRR646564`, `SRR650708`, `SRR644531`); currently named as `genotype 1`/`genotype 2` rather than isolates.
   - Unexplained 28.7× *TSOL18* unit depth in Zambian genomic run `SRR14668031`.
   - Sequence accession for *T. ovis* `ToW3S` (Waterkeyn et al. 1997), primary publication for *E. multilocularis* `EM95` (`AY062920.1`/`AY062921.1`), and exact oncosphere activation time points in Jabbar et al. 2010 (abstract only).
7. **Reporting contaminated *Dipylidium caninum* assembly (`GCA_017562135.1`)** — 659 contigs (2,497,541 bp) of *T. multiceps* sequence removed before analysis; owner to decide whether to notify NCBI / submitters prior to submission.
8. **Open editorial preferences from `WRITERS_BRIEF.md` §6** (all three options or both readings are currently stated transparently in Results):
   - Canonical small antigens quoted as `33` annotated, `29` excluding proven/probable fragments, `31` including two completed models.
   - Egg classes: both coding+UTR (`5/41` strong, `2/41` replicated) and coding-only (`4/41` strong, `1/41` replicated) currently given together.
   - Published record retaining `TSO45-4B` (`AF267119.1` vs `AF267124.1`; `TsM_001089500` never called `TSO45-4B`).
   - Conservation-table rule sign-off (`results/conservation/conservation_definitions.tsv`).
   - `L084` (`TsM_000085200` + `TsM_000120000`) frame discrepancy (2-nt offset in shared exon; currently kept as limitation).
9. **Five unkeyed module-table result quantities marked `[CHECK: no key for ...]` in Results** (verified directly in repository result tables as requested by `WRITERS_BRIEF.md` §5.1, but lacking keys in `results/integrated/key_numbers.tsv`):
   - Single-copy heterozygous-looking SNV rates: `2.1–3.6 per Mb` (`results/read_based/diversity_genomewide.tsv`) vs `0.011–0.038 per kb` in less-filtered 0.8–1.2× windows (`figures/final/Fig4_data.tsv`, Fig 4D legend).
   - Random intergenic GT–AG control in egg libraries: `0 of 199,791` (`results/expression/egg_spliced_threshold.tsv`, `results/expression/SUMMARY.md`).
   - Per-gene egg spliced fragment counts for the other three strong OAF genes: `TsM_000406700` (`52/1,354` coding, `248/3,887` coding+UTR), `TsM_000085200`/`TsM_000120000` (`8/356` coding, `16/611` coding+UTR), `TsM_000621200` (`2/1` coding, `5/104` coding+UTR) (`results/expression/r2_egg_splice_selected_models_classes.tsv`).
   - Per-species GP50 counts in *T. saginata* (`83`), *T. asiatica* (`75`), and *T. multiceps* (`56`) (`results/host_interface/panel_counts_by_species.tsv`).
   - Family-agnostic screen OAF superfamily share (`186 of 333` OAF models) and root-OG / Taeniidae N7-HOG ranks (`9/331`, `7/338`) (`tables/TableS17.tsv`, `figures/final/FigS18_data.tsv`).
10. **Repository & legend housekeeping (outside `manuscript/` write scope)**:
    - `envs/environments.tsv` and `workflow/stages.tsv` (row `00_env`) list 8 Conda environments and omit `adhesome-structure` (even though `envs/adhesome-structure.yml` and `envs/adhesome-structure.explicit.txt` exist on disk; manuscript correctly states nine environments).
    - `results/read_based/SUMMARY.md` lines 155 & 419 report `4,585 bp` for the `L013` deletion whereas `results/integrated/key_numbers.tsv` (`read_l013_zero_coverage_block_bp`), `SYNTHESIS.md`, and `Fig S2` report `4,582 bp` (manuscript uses the key-table value `4,582 bp`).
    - `figures/legends.md` (Fig 6C legend) describes the 5 split-gene fragments as "5 are probable fragments of the same gene" rather than distinguishing `4` transcript-proven + `1` probable fragment as in `key_numbers.tsv` and Results.
    - `OG0000088` in `03_results.md` (see `CHECK_REPORT.md` §5): decide whether to qualify `OG0000088` in prose as repeat-masked / `probable repeat / TE-derived` (`0` spliced reads in `taeniid_restricted_secretory_families.tsv`).

---

## 2. Needs a Literature Check

All 75 non-complete entries in `manuscript/final/references.tsv` (3 unverified at source + 72 incomplete, printed with `[INCOMPLETE]` in the reference lists). No bibliographic field was invented.

### A. Unverified at source (3 entries — carried from earlier draft / unverified in `config/literature_facts.tsv`)
- **[1] `who2026_factsheet`** — WHO (2026) *Taeniasis and cysticercosis* fact sheet (`2.56–8.30 million` NCC cases): verify live URL, date, and figures before submission.
- **[2] `bustos2026_ncc`** — Bustos et al. (2026), *PLOS Negl Trop Dis* 20(2):e0013937: verify article existence, DOI, and exact citation details at source.
- **[5] `assana2010_field`** — Assana et al. (2010), *Int J Parasitol* 40(5):515–519: verify against primary record (distinct from PubMed-verified [4] `assana2010_epitopes`).

### B. Incomplete scientific and dataset papers (16 entries — exact missing fields)
- **[29] `korhonen2022_egran`** (`PMID 35241789`, `PMC8894454`, `DOI 10.1038/s42003-022-03125-1`): missing **full author list, title**.
- **[31] `tsai2013_genomes`** (`PMID 23485966`, `DOI 10.1038/nature12031`): missing **full author list**.
- **[32] `pajuelo2015_peru`** (`PMC4689449`, *PLoS NTD* 9:e0004316): missing **full author list, title** (and DOI/PMID).
- **[33] `wang2016_tsag`** (`PMC5036155`, *Nat Commun* 7:12845): missing **full author list, title** (and DOI/PMID).
- **[34] `aguilardiaz2006_cvalue`** (`DOI 10.1016/j.parint.2005.11.020`, *Parasitol Int* 55:S127): missing **full author list, title** (database record only; paper not read).
- **[35] `olson2012_review`** (`PMID 21793855`, *Parasite Immunol* 34:130): missing **full author list, title** (and full page range/DOI; check full text for prior family counts).
- **[45] `rnaseq_sadlowski2021`** (`DOI 10.1371/journal.pntd.0009787`, *PLoS Negl Trop Dis* 15:e0009787): missing **full author list, title**.
- **[46] `rnaseq_castaneda2025`** (`DOI 10.1038/s41597-025-05141-2`, *Sci Data* 12:808): missing **full author list, title**.
- **[47] `rnaseq_orrego2024`** (`DOI 10.1038/s41598-024-61973-9`, *Sci Rep* 14:11833): missing **full author list, title**.
- **[48] `rnaseq_wang2021`** (`DOI 10.1186/s41065-021-00195-9`, *Hereditas* 158:28): missing **full author list, title**.
- **[49] `xspecies_li2021`** (`PMID 34291101`, `DOI 10.3389/fvets.2021.677045`, *Front Vet Sci* 8:677045): missing **full author list**.
- **[50] `xspecies_huang2016`** (`PMID 27092774`, `DOI 10.1371/journal.pntd.0004634`, *PLoS Negl Trop Dis* 10:e0004634): missing **full author list, title**.
- **[51] `xspecies_preza2021`** (`PMID 33485950`, `DOI 10.1016/j.ygeno.2021.01.005`, *Genomics* 113:620): missing **full author list, title** (note: link to `PRJNA637398` inferred because BioProject lacks a PubMed link).
- **[98] `pajuelo2017_self`** (`PMC5746202`, *PLoS NTD* 11:e0006087): missing **full author list, title** (and DOI/PMID).
- **[100] `santivanez2010_prot`** (`PMID 20144663`): missing **full author list, title, journal, volume/pages** (and DOI). Inline `[CHECK]` marker retained in Discussion.
- **[101] `li2023_prot`** (`PMID 36699330`, *Front Vet Sci* 9:934197): missing **full author list, definitive publication year (2022 vs 2023), title** (and DOI). Inline `[CHECK]` marker retained in Discussion.

### C. Incomplete software, database, and genome-record citations (56 entries — primary publication details not stored in repository)
All 56 entries below are missing **authors, year, title, journal, volume/pages** (and **DOI/PMID/URL** except where an accession/release tag is stored):
- **Databases & genome records (8):** [36] `wbps19` (WormBase ParaSite 19), [37] `genbank`, [38] `sra_ena`, [39] `uniprot_2026_04`, [40] `tsol_wbps` (`PRJNA170813`, `TODO(owner)` in `public_data_accessions.tsv`), [41] `tsol_insdc` (`GCA_001870725.1`/`GCA_002082475.1`/`GCA_002221735.1`, `TODO(owner)`), [64] `alphafolddb` (AlphaFold DB v6), [73] `tsol_mt` (`NC_004022.1`), [75] `ensembl116`. *(9 items counting `alphafolddb`, `tsol_mt`, `ensembl116`.)*
- **Software & bioinformatic tools (47):** [42] `ncbi_fcs`, [43] `compleasm`, [44] `mmseqs2`, [52] `hmmer`, [53] `pfam39`, [54] `mafft`, [55] `mcl`, [56] `paml`, [57] `miniprot`, [58] `seqkit`, [59] `muscle5`, [60] `famsa`, [61] `trimal`, [62] `iqtree3`, [63] `esmfold`, [65] `tmalign`, [66] `foldseek`, [67] `hisat2`, [68] `minimap2`, [69] `blast`, [70] `pysam`, [71] `fastp`, [72] `bwamem2`, [74] `samtools`, [76] `mosdepth`, [77] `statsmodels`, [78] `jellyfish`, [79] `genomescope2`, [80] `bcftools`, [81] `freebayes`, [82] `biopython`, [83] `salmon`, [84] `tximport`, [85] `r_base`, [86] `deseq2`, [87] `ashr`, [88] `subread`, [89] `pyhmmer`, [90] `interproscan`, [91] `deepsig`, [92] `predgpi`, [93] `tmbed`, [94] `orthofinder`, [95] `diamond`, [96] `fasttree`, [97] `cafe5`, and SI-only [104] `stringtie`.

*(Note: 28 primary parasitology/antigen references enriched from `data/literature_r2/pubmed/pubmed_*.xml`—refs 3, 4, 6–28, 99, 102, 103—plus GenBank record [30] `genbank_ky270461` are `complete`, though those marked `abstract_read` or `bibliographic_record_checked` in `config/literature_facts.tsv` remain restricted to verified abstract/record facts.)*

---

## 3. Pending Analysis / Downstream Builds

- **Phase-B genome-wide translated search & locus layer:** **COMPLETE** (0 keys with `pending_phase_B` remain in `results/integrated/key_numbers.tsv`; `data/search_validation/post_driver/run.log` confirms `negctrl`, `rederive`, four-way `crossasm`, `migrate` to `workflow/04_loci/`, and `final` all succeeded on 2026-12-13).
- **`Table S12` (`ts_genome_search`) rebuild:** Still `PENDING` in `figures/README.md` (`tables/TableS12.*` not yet generated). Run `workflow/18_figures/build_all.sh --only TableS12` and update `figures/README.md` status table before submission.
- **`Table S1` (`ts_data_sources`) finalisation:** Currently `DRAFT` (`tables/draft/TableS1.*`) because 387 rows in `manifests/public_data_accessions.tsv` carry `TODO(owner)` citations. Populate citations and rebuild `TableS1` in strict mode before submission.
- **Submission-day SRA re-check (`WRITERS_BRIEF.md` §5.1 S2-17):** Re-verify NCBI SRA holdings for `taxid 6204` on the day of submission (last checked 12 December 2026: 28 genomic runs, 0 long-read runs; 61 total runs).
