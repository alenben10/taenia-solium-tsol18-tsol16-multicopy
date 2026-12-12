# Module 10: the taeniid oncosphere-antigen (OAF) family

Focused study of the small secreted FnIII oncosphere vaccine antigens (TSOL18, TSOL16, TSOL45/TSO45,
Tso31 and their homologues To18/To16/45W, TSA-18/TSA-9, EG95/EM95, H. taeniaeformis oncB). Results,
headline numbers and limitations: `results/antigen_family/SUMMARY.md`.

## Environments

| env | used for | spec |
|---|---|---|
| `adhesome` (shared, not modified) | miniprot 0.18, HMMER 3.4, BLAST+ 2.17, MAFFT 7.526, trimAl 1.5, IQ-TREE 3.1.4, seqkit, biopython, pandas, matplotlib | repository `environment.yml` |
| `adhesome-antigen` (this module) | HISAT2 2.2.1, samtools 1.21, minimap2 2.28, StringTie 2.2.3, EMBOSS 6.6 (sigcleave), PAML 4.10.7 (installed, not used: see SUMMARY) | `environment.yml`, `environment.lock.yml`, `environment.explicit.txt` |
| `adhesome-deepsig` (created by module 08; used read-only) | DeepSig 1.2.5 signal peptides | `workflow/08_adhesome/env/` |

DeepSig could not be installed into `adhesome-antigen` (needs tensorflow 2.2 / python 3.8); SignalP 6 needs
a licence. The second signal-peptide method is therefore EMBOSS sigcleave (von Heijne weight matrix) plus an
N-terminal hydrophobicity check; UniProt SignalP annotations of the published sequences are a third source.
Exact tool versions: `VERSIONS.txt`.

## Re-run (from the repository root; every step is idempotent / re-runnable)

```bash
W=workflow/10_antigen_family
$W/01_fetch_genomes.sh                       # 9 WBPS19 genomes (FTP, md5 vs WBPS19 CHECKSUMS) -> manifests/antigen_genome_fetch.tsv   (~5 min)
$W/02_fetch_reference_sequences.sh           # UniProt (release 2026_04) + GenBank records                                           (<1 min)
python3 -I $W/02b_parse_published.py         # GenBank -> CDS/protein FASTA + metadata (manifests/antigen_published_sequences.tsv)
python3 -I $W/03_build_profiles.py           # seed component, subfamily HMMs, OAF_FN3 domain HMM, jackhmmer drift test           (~1 min)
python3 -I $W/04_search_proteomes.py         # 15 proteomes: hmmsearch + blastp/phmmer RBH vs generic FnIII background          (~5 min)
python3 -I $W/04b_family_members.py          # inclusion rule -> proteome_family_members.tsv, miniprot queries
$W/05_genome_search.sh 4                     # miniprot + 6-frame ORF hmmsearch on 13 genomes                                     (~20 min)
python3 -I $W/06_call_loci.py                # locus calling + classification (core / core_fragment / oncA-like / generic)      (~5 min)
python3 -I $W/08_curate_tsol.py              # rule-based curated models, 4 T. solium assemblies, vs WBPS/GenBank models
python3 -I $W/09_protein_features.py data/antigen_family/curation/tsol_curated.faa data/antigen_family/curation/tsol_protein_features.tsv
python3 -I $W/10_isolate_variation.py        # orthogroups across assemblies + variants
$W/11_genome_divergence_baseline.sh 3        # genome-wide minimap2 baseline (assembly vs WBPS)                                   (~20 min)
$W/07_rnaseq_align.sh 3                      # HISAT2: 2 egg libraries (full) + 3 cyst libraries (first 8 M pairs)                (~3-4 h on the shared host)
stringtie -p 2 -m 150 -c 2 -o data/antigen_family/rnaseq/<RUN>.stringtie.gtf data/antigen_family/rnaseq/<RUN>.tsol_wbps.bam   # egg runs (adhesome-antigen)
python3 -I $W/13_rnaseq_support.py           # exon RPM, intron support (curated vs annotated)
python3 -I $W/14_transcript_models.py        # egg StringTie transcripts -> ORFs vs curated models
python3 -I $W/12_phylogeny.py                # FnIII-domain alignment, trimAl, IQ-TREE (~1 h on the shared host)
python3 -I $W/15_compile_tables.py           # deliverable tables
python3 -I $W/fig_specificity.py; python3 -I $W/fig_maps.py; python3 -I $W/fig_tree.py
```
Protein features of the non-T. solium loci (FASTA written by 06):
`python3 -I $W/09_protein_features.py data/antigen_family/loci/core_loci_nontsol.faa data/antigen_family/loci/core_loci_nontsol.features.tsv`

Run with `nice -n 10`; at most 6 threads in total were used (host shared with other jobs).

## Design decisions (details in SUMMARY.md)

* **Seeds** = UniProt cestode entries single-linkage-connected (phmmer E < 1e-5) to the literature controls;
  subfamily labels only at >= 50 % identity to a named prototype. HMMs are built from cDNA-derived seeds.
* **Iterative jackhmmer was tested and rejected**: it includes human/pig FnIII proteins from iteration 2
  (`results/antigen_family/jackhmmer_drift.tsv`).
* **Inclusion rule** (proteins and genome loci): subfamily-HMM E <= 1e-5 AND best hit to a core seed scores higher
  than the best hit to the generic FnIII background (Pfam fn3-GA proteins of human, pig, S. mansoni,
  S. mediterranea, M. lignano); genome loci additionally >= 30 bits to a core seed and >= 5 bits margin.
* **Annotation independence**: when searching a genome, gene models of the same species are never used as
  queries (T. solium genomes are searched only with cDNA-derived seeds and other species' proteins).
* **The oncA-like group** (H. taeniaeformis oncosphere antigen A homologues, incl. the "Oncosphere antigen A"
  TSMEX proteins) is reported separately: its members are no more similar to the core seeds than to generic FnIII.
* **Curated models** are rule-based (cDNA alignment where available; otherwise best homology alignment with
  end completion) and graded `curated_cDNA_supported` / `complete_ORF_homology_model` / `partial_or_unresolved`;
  annotation comparisons are only interpreted for the first two grades.

## Runtimes (wall clock on the shared host, load 40-70 on 24 cores)
fetch 5 min; profiles 1 min; proteome search ~5 min (+ jackhmmer); genome search ~20 min; locus calling ~5 min;
curation + features + variation ~5 min; genome baseline ~20 min; HISAT2 ~70 min per egg library at 2-3 threads;
phylogeny ~1 h.
