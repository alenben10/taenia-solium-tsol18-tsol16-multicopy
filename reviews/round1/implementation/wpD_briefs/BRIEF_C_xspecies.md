# Brief C — cross-species stage evidence from oncosphere / other-stage RNA-seq of related cestodes (R2-50)

Read `COMMON.md` in this directory first; it is binding.

## Why
No *T. solium* oncosphere, activated-oncosphere or adult RNA-seq exists, and the two egg libraries are poor. Stage
of expression of antigen-family (OAF) members other than TSOL18 therefore has no defensible evidence in *T. solium*.
Public oncosphere/activated-oncosphere and other-stage RNA-seq exists for four cestodes whose WBPS19 genomes are
already in the study. Quantify it per species, then describe expression of each species' OAF / oncA-like members
and of the adhesome orthologues by stage, and map back to *T. solium* genes through orthogroups. The question to
answer with numbers: is oncosphere-enriched expression a property of the whole family, of particular subfamilies,
or of a few genes?

## Files you own
`workflow/13_xspecies_expression/` (scripts, README.md), `data/xspecies_expression/` (downloads, references,
indices, quantification; at most 70 GB at any time, at most 45 GB kept at the end), `results/xspecies_expression/`
(tables, figures, SUMMARY.md), `manifests/xspecies_*`. Nothing else. CPU: ask the slot wrapper for at most 2 slots
per job (1 where the tool is single-threaded); downloads need no slot.

## Runs (accessions as verified in the triage — RE-VERIFY each one before download)
| species (tag) | WBPS19 BioProject of the genome | runs | stage labels claimed by referee 2 (to be verified) |
|---|---|---|---|
| *Taenia multiceps* (tmul) | PRJNA307624 | SRR5032912–SRR5032918 (7) | SRR5032914 oncospheres (activated per Li et al. 2018); SRR5032913 adult; SRR5032912/15/17 scolex–neck, immature–mature, gravid proglottids; SRR5032916 protoscoleces; SRR5032918 cyst wall (Li et al. 2021 Front Vet Sci 8:677045) |
| *Echinococcus multilocularis* (emul) | PRJEB122 | DRR030365–DRR030369 (5; PRJDB3524 / DRA003058) | non-activated oncospheres (x2), activated oncospheres, 4-week metacestode, cultured metacestode (Huang et al. 2016, PMID 27092774) |
| *Echinococcus granulosus* (egra) | PRJNA754835 | SRR15522578, SRR15522579 | oncosphere, adult (n = 1 each) |
| *Hymenolepis microstoma* (hmic) | PRJEB124 | SRR11928941, SRR11928942, SRR11928949, SRR11928950 (PRJNA637398) | oncospheres x4 (check what the other runs of this BioProject are: if other stages of the same study exist and are small, list them and include a comparator stage; say what you did) |
Total about 97 GB as FASTQ. For every run verify from ENA (filereport API) AND NCBI/DDBJ (SRA run / BioSample
attributes, experiment title, library name) and from the paper where the archive is silent: organism, stage and
tissue, treatment (activated or not), library layout, strategy/selection, instrument, read length, read/spot
count, strandedness if stated, isolate (is the RNA from the isolate of the WBPS19 genome?), and the replicate
structure (biological replicate, technical re-run, or different sample). Record the SOURCE of each stage label
(archive field with its exact text, or paper with section/table) in the sample sheet
`manifests/xspecies_samples.tsv`, with a column `stage_verified` (`archive`, `paper_only`, `unverified`) and a
note. If a stage cannot be verified, flag it and carry the flag into every result table and figure; do not guess.
State n per stage and species everywhere. Also record the paper (doi/PMID) of each data set.

## Pipeline (same settings as the main module `workflow/06_expression`; read its `01_prepare_refs.sh`,
`02b_download_ncbi_fallback.sh`, `03_trim_quant.sh`, `04_tximport_deseq2.R` and mirror them)
1. References per species: WBPS19 `mRNA_transcripts.fa.gz`, `annotations.gff3.gz` and `genomic.fa.gz` of the
   BioProject in the table (genomes and GFF3 are already on disk read-only in `data/antigen_family/genomes/` and
   `data/annotation/raw/wbps/<species>.<bioproject>/`; fetch the transcript FASTA from the WBPS19 FTP as
   `01_prepare_refs.sh` does for *T. solium*, verify md5 against the WBPS checksum file, and check that the
   transcript ids map to the gene ids used in `data/proteomes/<tag>.gene_map.tsv`). tx2gene from the GFF3.
   Salmon decoy-aware index: transcripts + whole genome as decoys, `-k 31`.
2. Download through the NCBI SRA public bucket (`prefetch`, or the bucket URL as in `02b_download_ncbi_fallback.sh`),
   verify md5 (NCBI SDL) and spot count = ENA `read_count`. Process run by run and delete the `.sra` afterwards.
   Cap: use the first 30,000,000 read pairs of a run (runs with fewer pairs are used in full); the triage allowed
   this cap to save time and disk; record pairs available / pairs used per run. Mind the disk limit: do not
   expand a whole large run to uncompressed FASTQ if the transient size breaks the 70 GB limit (e.g. stream with
   `fastq-dump -Z --split-spot -X 30000000` or dump, truncate and compress immediately). Keep, per run, the gzipped
   FASTQ of the pairs used only if it fits the 45 GB end budget; otherwise keep the first 10 M pairs (needed for
   step 5) and say so.
3. fastp with the module's parameters (`--detect_adapter_for_pe --trim_poly_g --cut_tail --cut_tail_window_size 4
   --cut_tail_mean_quality 20 --length_required 31`), then `salmon quant -l A --validateMappings --gcBias
   --seqBias` (single-end runs, if any: equivalent settings, flagged). Record salmon mapping rate, inferred library
   type, and a QC table per run (`results/xspecies_expression/qc_summary.tsv`); a low mapping rate or a
   stage-inconsistent sample (e.g. correlation structure) must be reported, not hidden.
4. tximport to gene level (TPM and length-scaled counts) per species:
   `results/xspecies_expression/<tag>_gene_tpm.tsv`, `<tag>_gene_counts.tsv`, and a tidy genome-wide per-gene
   stage table `<tag>_gene_stage_summary.tsv` (mean TPM and n per stage; TPM per run; stage of maximum; a
   descriptive oncosphere-enrichment statistic such as log2((TPM_onc + 1) / (max TPM of the other stages + 1)), and
   the gene's expression percentile within each library). With n = 1 per stage (tmul, egra) no inferential test is
   possible: label these columns DESCRIPTIVE and do not compute p-values there. For emul (2 non-activated
   oncosphere libraries, if verified as replicates) say what can and cannot be tested.
5. Locus-level evidence in the comparators (their OAF gene models are as unreliable as those of *T. solium*):
   `results/antigen_family/family_loci.tsv` lists gene-model-independent OAF loci with coordinates on the WBPS19
   assemblies for `tmul` (183), `egra` (62) and `emul` (23) (columns `contig,start,end,strand,exons,intron_sites,
   existing_model,subfamily,model_tier`). Align the first 10 M pairs of each run of these three species to its
   genome with HISAT2 (`--max-intronlen 20000 --no-unal`, no annotation; index built by you) and report per locus
   and run: fragments overlapping the locus exons (all / MAPQ >= 10) per million genome-mapped fragments, and
   uniquely mapped spliced fragments on the locus' intron sites (junction convention: primary alignment, `N`
   CIGAR operation with exactly the intron coordinates, 1-based inclusive first/last intronic base, >= 8 aligned
   bases on each side, each pair counted once). This is the second priority after steps 1–4 and 6; if time or
   disk runs out, deliver steps 1–4 and 6 completely and say exactly what of step 5 is missing.
6. Gene sets and the mapping to *T. solium*:
   - OAF members and oncA-like genes of each species: `results/antigen_family/proteome_family_members.tsv` and
     `proteome_oncA_like.tsv` (columns `tag, gene_id, best_subfamily_hmm, confidence, ...`; tags egra, emul, tmul;
     *H. microstoma* has no row there — identify its oncA-like / family-related genes through the orthogroups of the
     *T. solium* oncA-like and OAF genes: `results/orthology/antigen_family_hogs.tsv`, `data/orthology/gene2hog.tsv`,
     `data/orthology/id_map.tsv`, `results/orthology/tsol_gene_orthology.tsv`). Membership is being revised by
     another team: take the membership tables as INPUT FILES (command-line arguments with these defaults) and keep
     every result joinable on gene id, so that a revised list can be applied by re-running one script.
   - Adhesome genes of each species: `data/interpro/adhesome_work/all_species_adhesome_genes.tsv`
     (`species_tag, gene_id, primary_family, ...`).
   - Per species: `results/xspecies_expression/family_members_by_stage.tsv` (every OAF / oncA-like member, its
     subfamily, TPM per run and per stage, oncosphere-enrichment statistic, percentile, the locus-level counts of
     step 5 where the member overlaps a locus, flags for unreliable models) and `adhesome_by_stage.tsv`.
   - Map back: `results/xspecies_expression/tsol_orthologue_stage_evidence.tsv`, one row per *T. solium* WBPS gene
     x comparator orthologue (via the HOGs / orthogroups; give the orthology type 1:1, 1:many, many:many and the
     HOG level used), and a per-*T. solium*-gene digest (`tsol_stage_evidence_digest.tsv`) for at least the OAF
     (34), oncA-like (18) and adhesome (356) genes, ideally all genes: number of orthologues with data per species,
     and a transparent descriptive call per species (`oncosphere_enriched`, `oncosphere_expressed_not_enriched`,
     `other_stage_max:<stage>`, `not_expressed`, `no_orthologue`, `unreliable_model`) with the rule written in a
     definitions table. Caveats to carry in the table: n per stage; comparator OAF models unreliable; outside the
     18-kDa and 16-kDa clades the relations are many-to-many, so a call transfers to a *T. solium* subfamily, not
     to a single gene; transfer through supported tree clades is planned for round 2.
7. Answer, with a table and one figure (script + tidy TSV; per species, members grouped by subfamily, stages as
   columns, flagged samples marked): how many members of each subfamily are oncosphere-enriched / expressed in
   metacestode or adult stages / silent, per species, and whether the published pattern is reproduced
   (Huang et al. 2016: EmuJ_000328500 and EmuJ_000710400 at 4,000–11,000 RPKM in oncospheres; EmuJ_000368620
   induced on activation; EmuJ_000368610 silent — a sanity check of your pipeline). Compare with the family's
   background: the same statistic for all genes of the genome (what fraction of ALL genes is oncosphere-enriched
   under the same rule?), so that "the family is enriched" is a statement against a baseline.
8. `results/xspecies_expression/SUMMARY.md` (numbers traceable to tables; n per stage; verified / unverified
   labels; limitations) and `workflow/13_xspecies_expression/README.md` (exact commands, versions, seeds, the
   cap, disk use), a `run_all.sh`, and `manifests/xspecies_fetch_log.tsv` (URL, md5 expected/observed, spots
   expected/observed, date).

## Final message
Follow the hand-back section of `COMMON.md`; numbers first (runs verified/downloaded/quantified, mapping rates,
n per stage, members by call per species and subfamily, the baseline), then schemas, commands, and everything
that failed, was substituted, capped or could not be verified.
