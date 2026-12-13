# 04_loci_next — HSPs → chains → non-redundant genomic loci (revision copy of `workflow/04_loci`)

> **Revision copy.** Same algorithm as `workflow/04_loci` plus the changes requested in review round 1
> (R3-04 bit-score anchors, R3-10 validation/sweeps, R3-11 independent-support counting). With
> `--anchor-mode evalue --output-columns legacy` (and no `--support-clusters`) `hsp_to_loci.py` reproduces the
> original output byte-for-byte (tested: `tests/v2/test_next_e2e.py`; real pilot and partial genome:
> `results/loci_validation/thresholds_legacy_equivalence_*.tsv`). Replacement plan: `MIGRATION.md`.
> New scripts: `derive_bitscore_thresholds.py`, `build_support_clusters.py`, `compare_loci_runs.py`,
> `support_report.py`, `threshold_sweep.py`, `rerun_dataset.sh` (one command per dataset), and (12 Dec)
> `validation/production_equivalence.py` (acceptance test vs the production `loci_final`) and
> `validation/confidence_classes.py` (class table production vs bits v0/v1/v2).

The unit reported in the paper is a **locus**: a non-redundant genomic region (candidate gene) on one
strand of one contig, supported by one or more library proteins, with a family assigned by a
documented rule and QC flags. HSPs are never counted.

Dependencies: Python ≥ 3.10, `numpy`, `pandas` (present in the `adhesome` conda env and in the legacy
`.venv`). No bedtools/seg/tantan needed (self-contained implementations).

## Commands

```bash
# 1. HSP table(s) -> chains -> loci  (one run per genome; ~4 s for 1e5 HSPs, streaming by contig)
python workflow/04_loci/hsp_to_loci.py \
    --hits data/search/mexico/mexico.hits.tsv.gz \
    --hits self=data/search/mexico_self/mexico_self.hits.tsv.gz \
    --metadata data/library/library_metadata.tsv.gz --metadata data/library/self_set_metadata.tsv \
    --genome data/raw/genomes/mexico_GCA_001870725.1.fna \
    --mito-contigs data/search/mexico.mito_contigs.txt \
    --outdir data/loci/mexico --prefix mexico

# 2. loci vs gene models -> annotated / partially_annotated / novel  (+ reverse table: genes hit)
python workflow/04_loci/annotate_loci.py --loci data/loci/mexico/mexico.loci.tsv \
    --gff3 taenia_solium.PRJNA170813.WBPS19.annotations.gff3.gz --out-prefix data/loci/mexico/mexico

# 3. validation on the synthetic truth set (see tests/v2)
python tests/v2/synth/make_synth_v2.py /tmp/synth
python workflow/04_loci/validate_synth.py --loci <loci.tsv> --truth /tmp/synth/truth.json --out-prefix /tmp/val
```

`--hits` is repeatable; `self=<file>` marks the search against the small "self/controls" FASTA
(T. solium entries). Self status can also come from the metadata (`is_self` column, or
`taxid == --self-taxid 6204`, or organism matching `^Taenia solium`). Every threshold below is a CLI
option (`hsp_to_loci.py -h`); the values used are written to `<prefix>.params.json`.

Metadata interface (`--metadata` repeatable; `--meta-cols` renames; `a|b` = first column present):
`accession` (= MMseqs2 target id, i.e. the UniProt accession for `sp|ACC|NAME` headers),
`primary_family`, `taxon_group`, `organism_name|organism`, `protein_name|description`, `is_self`,
`taxid` — matching `workflow/02_library` (`library_metadata.tsv.gz`, `self_set_metadata.tsv`).
Missing columns degrade gracefully (family `UNASSIGNED`, organism/description from the FASTA header).

## Method (what each step does and why)

1. **Normalise HSPs.** strand from `qstart>qend`; start<end genomic and ORF coordinates; frame.
   *Anchor* HSP (default `--anchor-mode bits`): **bit score ≥ 63**, identity ≥ 30 %, alignment length ≥ 50 aa
   (`--min-bits --min-pident --min-alnlen`), for hits from any database (c50 library or self set).
   *Member* HSP: bit score ≥ 43 (`--member-min-bits`). Weak exons may join a chain but **a chain needs ≥ 1
   anchor** (`--strict-members true` restores HSP-level filtering only).
   Why bits: MMseqs2 E-values are **per ORF and per database** (each stop-to-stop ORF is a query; E = N_db ×
   m_eff(ORF length, score) × 2^-bits with the ALP finite-size correction; fitted on the real tables, residual
   sd 0.34 bits). The same alignment is therefore 10.1 bits "cheaper" against the 0.24 M-residue self set
   than against c50 (268.9 M residues), and its E-value also depends on how far the ORF runs into introns.
   63 bits = per-ORF E 1.4e-10 against c50 for a 150-codon ORF (the median ORF length of anchor HSPs;
   2e-12 for 50 codons, 2e-8 for 1000 codons), 1.2e-13 against the self set, and ≈ 4e-6 in the per-contig
   BLASTX search space of the 2024 pipeline (68-kb contig, 2024 library). **These are not the 2024
   "published thresholds"**: E ≤ 1e-10 per contig in 2024 corresponded to ≈ 78.5 MMseqs2 bits; E ≤ 1e-10
   per ORF here corresponds to 58–71 bits (7.7–20 bits more permissive). Derivation, fit and table:
   `results/loci_validation/thresholds_bitscore_derivation.md` (`derive_bitscore_thresholds.py`).
   `--anchor-mode evalue` keeps the original rule (per-ORF E ≤ `--evalue` 1e-10, member E ≤ 1e-3, optional
   extra bit filter `--evalue-mode-min-bits`, = the old `--min-bits`) for comparisons.
   E-values in the outputs are labelled: `best_chain_evalue` = per-ORF E in the search space of the
   database the best chain came from (`best_chain_evalue_db`); `best_chain_evalue_std` = the same rescaled
   to the c50 search space (× 268,904,741 / N_db; exact because N_db enters only as a factor; `--db-residues`,
   `--ref-db-residues`). Bit scores are primary: `best_chain_bits` (summed over the chain) and
   `best_chain_best_hsp_bits`. No query-coverage filter (HSP length / contig length is
   meaningless for genomic queries); the per-HSP subject-coverage filter is replaced by chained
   target coverage.
2. **Chain HSPs per (contig, strand, target)** = gene-like spliced alignment. DP maximising summed
   bits over collinear HSPs: downstream on the genome *and* on the target, intron ≤ `--max-intron`
   (default **10 kb**: T. solium WBPS19 gene models have 56,385 introns, median 245 nt, 99th pct
   4.3 kb, 99.9th pct 8.0 kb, max 19.3 kb; 0.03 % > 10 kb), genomic overlap ≤ 30 nt, target overlap
   ≤ max(15 aa, 30 % of the shorter HSP). **Restart guard:** a link i→j is forbidden if another HSP of
   the same target lies between them whose target start is inconsistent with the link (the target
   coordinates restart = a new gene copy begins) — without it the DP chains exon 1–2 of one tandem
   copy to exon 3 of the next (observed on the synthetic tandem paralogues). Chains are extracted
   best-first. Per chain: footprint, exon segments, target segments, **chained target coverage**
   (union of target intervals / target length), aligned length, summed and best bits, best E,
   length-weighted identity, longest intron, and frameshift/stop evidence.
3. **Chains → loci.** Sweep along each (contig, strand): a chain joins a cluster when it shares ≥ 20 %
   of its aligned (exon) bases with the cluster's exon segments — exon overlap, not footprint
   overlap, so a gene nested in another gene's intron on the same strand stays separate; strands
   never merge. **Over-merge guard (tandem paralogues):** inside a cluster, tiles = greedy best set of
   mutually non-overlapping *complete* chains (chained target coverage ≥ 0.5), skipping chains that
   overlap ≥ 2 disjoint complete chains (bridges, e.g. a fused two-copy protein). The cluster is split
   into one locus per tile iff (i) ≥ 2 tiles, (ii) **copy evidence**: every tile shares a target with
   another tile through separate chains (target-coordinate restart), and (iii) the tiles together
   score more than the best single chain (no single collinear alignment explains the region as well
   as separate copies). (ii) keeps multidomain genes whole when different targets hit different
   parts; (iii) keeps one gene with exon-encoded repeats of a domain whole when a same-architecture
   homologue exists. Chains overlapping several tiles are *bridging* (counted, never define boundaries).
4. **Per-locus annotation** (`loci.tsv`): contig, start, end, strand, exon segments (union of the
   defining chains' HSP segments), n exons of the best chain, n chains, n supporting targets (all /
   non-self), best target (by chained bits) + description/organism, best chained target coverage,
   identities, and:
   * **family** — score-weighted vote: one chain per target; among the **top-10 non-self targets** by
     chained bits, family = argmax of summed chained bits per `primary_family` (tie → family of the best
     non-self target). `best_target_family` (primary family of the best non-self target),
     `family_vote_frac`, `family_distribution_topk` and `family_distribution_all` (all non-self
     targets) are reported alongside. Self-only loci: same vote over self targets,
     `family_basis=self_only`.
   * `taxon_group_best` — taxon group of the best non-self target.
   * **Independent support** (`--support-clusters`, R3-11): 02_library keeps all 15,269 Platyhelminthes /
     control sequences as singleton c50 representatives, so counts of *targets* are dominated by redundant
     flatworm orthologues. `build_support_clusters.py` groups them at 50 % identity / 0.8 coverage (same
     definition as 05_cluster.py; counting only, library unchanged): 15,269 protected → 8,858 support
     clusters (8,679 no longer singletons). Per locus: `n_nonself_clusters`, `n_nonself_taxon_groups`
     (library taxon groups), `n_nonself_taxon_groups_platy_merged`, `n_nonself_platy_targets`,
     `n_nonself_nonplaty_targets`, `best_nonplaty_target/bits/taxon_group`, and the cluster-level vote
     `family_cluster`, `family_vote_frac_cluster`, `family_distribution_topk_cluster` (same rule as `family`
     but one chain per support cluster). The old columns are kept.
   * `region` — `pilot` / `rest` (`--pilot-contigs`): the `repeat_like` flag and the high-confidence
     thresholds were chosen while inspecting the 15-contig pilot slice, so every summary can be split.
   * flags: `low_complexity` (≥ 40 % of the best chain's aligned query residues, translated from the
     genome, in low-complexity windows: SEG-like Shannon entropy < 2.2 bits in 12-aa windows, or top-3
     residues ≥ 75 % of a 20-aa window; `lc_fraction` reported), `mito_contig` (header regex or
     `--mito-contigs`, see `03_search/identify_mito_contigs.py`), `self_only`, `frame_shift_or_stop`
     (two consecutive HSPs of a chain with score ≥ 50 % of the best, ≤ 60 nt apart, whose genomic gap
     ≈ 3 × target gap: the skipped codons are present but untranslated → frameshift or in-frame stop),
     `partial_at_contig_edge` (locus within 2 kb of a contig end and the best target misses > 10 % on
     that side), `repeat_like` (the locus's best target is the best target of ≥ 10 loci genome-wide and
     the locus covers < 20 % of it — a repeat/TE-derived segment of a library protein; found on real
     data, see below), plus distances to the neighbouring same-strand loci. "Clean" loci in the
     summaries = not low_complexity / mito_contig / self_only / repeat_like.
5. **Outputs**: `<prefix>.loci.tsv`, `.loci.bed` (BED6+family), `.loci.gff3` (`protein_match` +
   `match_part` segments), `.chains.tsv` (every chain with its `locus_id`, `bridging`),
   `.summary_family.tsv`, `.summary_taxon.tsv`, `.summary_family_taxon.tsv`, `.qc.tsv`
   (HSPs per source → anchors/members → chains → loci, failures per threshold, flag counts, timings),
   `.params.json`.
6. **`annotate_loci.py`**: locus aligned bases vs same-strand gene CDS (GFF3 CDS→mRNA→gene):
   `annotated` (≥ 50 % in CDS), `partially_annotated` (some CDS, or only intron/UTR of a gene),
   `novel`; `antisense_genes` listed separately. Reverse table `genes_hit.tsv` (gene → loci, families,
   CDS fraction covered) exposes split loci (one gene, several loci) and merges (one locus, several
   genes).

## Revision results (review round 1; all numbers from files in `results/loci_validation/`)

One command per dataset: `rerun_dataset.sh <id> <main_hits> <self_hits|none> <genome> <gff3|none> <outdir>`
(see its header; `MIGRATION.md` for the production run). Measured: pilot slice 158–197 s, peak RSS 1.8 GB;
partial WBPS genome (2.19 M HSPs) 954 s (of which the 16-setting anchor sweep 697 s), peak RSS 3.9 GB; one thread.

* **E-value model** (`thresholds_bitscore_derivation*.md`): MMseqs2 E = N_db × m_eff(ORF, score) × 2^-bits; the
  fit on the pilot c50 table predicts the self-set table with only N changed (mean residual ≤ 0.07 bits, sd 0.34);
  the independent partial-genome table gives the same parameters. E ≤ 1e-10 per ORF = 58–71 bits vs c50, 50–61
  bits vs the self set, ≈ 78.5 bits per contig in the 2024 BLASTX setting. Chosen: anchor ≥ 63 bits, member ≥ 43.
* **Legacy equivalence**: `--anchor-mode evalue --output-columns legacy` reproduces the original loci, chains,
  BED, GFF3, summaries and QC (except timing lines) byte-for-byte on the real pilot and on the partial genome
  (`thresholds_legacy_equivalence_{pilot,wbps_partial}.tsv`) and on the synthetic fixtures (test).
* **Bits vs E anchors** (`thresholds_effect_*.tsv`, per-locus reasons in `*_loci.tsv`):
  pilot (c50 + self): 267 → 254 loci, clean 183 → 185, **self-only 75 → 60**, repeat_like 63 → 52 (all
  self-only), novel 81 → 67; 18 loci disappear (12 self-only, 10 of them fragments of the T. solium Talin-like
  repeat segment A0ACN2YUG3 at 56–62 bits; 5 library loci at 61–62 bits), 6 appear (library hits of 63–70 bits
  whose per-ORF E is 1e-10–8e-9 because the ORF is long). The self-only/repeat-like pilot loci are therefore
  only partly a database-size artefact: 52 of 60 remaining self-only loci are ≥ 63-bit hits of the same repeat
  segment and stay flagged `repeat_like`.
  Partial genome (c50 only): 3,379 → 3,370 loci, clean 3,149 → 3,165, repeat_like 124 → 104, novel 318 → 306;
  83 disappear (79: best HSP < 63 bits, i.e. short-ORF hits with E ≤ 1e-10 at 58–62 bits; incl. one clean
  single-hit `taeniid_onco_antigen` locus, P19617 45W antigen, 62 bits, tcov 0.24), 69 appear (68: ≥ 63 bits
  but per-ORF E > 1e-10 on long ORFs). Member threshold effect (anchor-only run with members as before:
  `thresholds_effect_wbps_partial_anchor_only.tsv`): high_confidence 912 (old) → 914 (bits anchors, old members)
  → 894 (bits anchors + members ≥ 43 bits: weak 38–42-bit exons no longer join chains, lower chained coverage).
* **Support clusters** (`support_cluster_stats.tsv`): 15,269 protected → 8,858 support clusters; 8,679
  protected sequences are no longer singletons (largest cluster 37); only 102 join an unprotected c50 cluster.
  On loci the redundancy is modest: partial genome, clean loci: 217,881 non-self targets = 206,885 support
  clusters (21,927 flatworm targets); 25 clean loci have ≥ 3 targets but < 3 clusters; 163 have ≥ 3 targets
  that are all flatworm. Clean novel loci with novel support: v0 78, v1 74, v2 100 (of 151); high-confidence
  novel: v0 17, **v1 17**, v2 13 (all outside the pilot contigs; the pilot slice contains 0). Cluster-level
  family vote changes 12/3,370 loci (4 protocadherin → cadherin, 3 cadherin → egf, 1 taeniid_onco_antigen → fn3, …;
  `support_class_changes_*.tsv`).
* **high_confidence definition (rebased 12 Dec on the production operator's change of 02:18; MIGRATION §5).**
  Not mito/self_only/repeat_like; not low_complexity unless the family is domain-confirmed on the translated
  locus (`locus_domains.py`, run by `rerun_dataset.sh` step 3b before validation); best chain E ≤ 1e-20;
  `best_tcov` (best chained coverage over all targets) ≥ 0.30; novel loci additionally: support rule (v0/v1/v2),
  no transposon Pfam domain, not antisense to a gene model. `adhesome_set` = hc AND (family domain-confirmed OR
  family without Pfam signature); written per rule (`adhesome_set_v0/v1/v2`). With rule v0 and the per-ORF E
  column the `_next` code reproduces production exactly (5,912 WBPS loci, 0 mismatches;
  `classes_production_equivalence_tsol_wbps.tsv`). WBPS full genome, hc / novel hc / adhesome / novel adhesome:
  production (E anchors, v0) 1,467 / 50 / 281 / 15; bits anchors v0 1,453 / 50 / 278 / 14; **v1 1,450 / 47 / 277 /
  13**; v2 1,427 / 24 / 268 / 4 (pilot contigs: 0 novel hc in every setting). Of the production's 50 novel hc loci,
  v1 keeps 45 (4 lost for < 3 support clusters — their 17 non-self targets are all protected flatworm sequences
  that collapse to 7 clusters at 50 % identity; one of the 4 also fails E — and 1 lost as repeat_like on the bits
  loci), v2 keeps 23 (all 27 lost have flatworm-only support). Classes per anchor mode and rule:
  `classes_confidence_tsol_wbps.{tsv,md}`, transitions `classes_transitions_tsol_wbps.tsv`,
  `classes_novel_hc_tsol_wbps.tsv`. The pilot / partial-genome hc numbers in the bullets below predate the
  rebase (old definition: clean, best_chain_tcov, no TE/antisense block) and are kept as the record of that run.
* **Default hc rule = v1** (≥ 3 support clusters): it removes exactly the redundancy the review identified
  without requiring a homologue outside flatworms; v2 (≥ 2 taxon groups or ≥ 1 non-flatworm target) would by
  construction deny high confidence to lineage-specific genes (51 of 151 clean novel loci have flatworm-only
  support), which are the study's candidates (e.g. taeniid oncosphere antigens). All three flags are reported.
* **Sweeps** (`sweep_anchor_*.tsv`, `sweep_hc_*.tsv`; per-setting loci tables under
  `<outdir>/sweep_anchor/<setting>/`): partial genome, anchors 40 → 110 bits: loci 5,923 → 1,446, clean novel
  602 → 40, but high_confidence 922 → 766 and stable (890–903) from 45 to 90 bits. Novel high-confidence loci
  (tcov ≥ 0.3, ≥ 3 clusters) for best-chain E (c50-standardised) 1e-10/1e-15/1e-20/1e-25/1e-30: 27/21/17/16/9,
  all on non-pilot contigs.

## Validation (synthetic truth, `tests/v2/test_synth_validation.py`)

Synthetic set (`tests/v2/synth/make_synth_v2.py`): 28 genes + 1 low-complexity decoy on 16 contigs —
multi-exon ± strand genes, short exons, a 300 kb contig, tandem domains in one ORF, in-frame-stop and
frameshift pseudogenes, 3 single-exon and 3 multi-exon tandem paralogues (+ a fused two-copy protein
in the library), opposite-strand nested genes, a gene split across two contigs, two multidomain genes
(FN3+CAD with a fused library protein; LEC+INT without), a self-only gene, a mito-code gene on a
mitochondrial contig, a 601- and a 3001-homologue family, and a gene with 4 exon-encoded repeats.

Results with the MMseqs2-GPU hits (pass-1 cap 100 + pass 2):

| metric | value |
|---|---|
| locus recall (genes found) | 28/28 = 1.00 |
| locus precision | 29/29 = 1.00 (decoy not called) |
| merge errors | 0 |
| split errors | 1 — `multidomain_LEC_INT_nofused` (known-hard, see below) |
| boundaries within 30 nt (both ends, 1:1 matches) | 23/27 = 0.85; median error 0 nt |
| family correct | 28/28 |
| flags | all expected flags set (LC 1/1, mito 1/1, self-only 1/1, frameshift/stop 3/3, contig edge 2/2), no false flags |
| annotate_loci status vs truth | 29/29 |

Known failures / limitations (not fixed):
* **Multidomain gene whose parts are hit only by different proteins** (no library protein spans both
  domains) → 2 adjacent loci. Indistinguishable from two adjacent genes without gene models;
  `annotate_loci` reports both loci on the same gene and `dist_next_same_strand` is small.
* **Tandem domain copies within one ORF**: MMseqs2 reports one alignment per (ORF, target), so the locus
  covers only the best-scoring copy unless a multi-copy target exists (boundary error 420 nt).
* Alignment over-extension into flanking ORF sequence (≤ 63 nt here: collagen, repeat-domain gene);
  mis-translated mito genes (boundaries off; flagged).
* Real 5 Mb slice (WBPS T. solium, Swiss-Prot proxy library): 256 loci; 17 loci overlap the CDS of ≥ 2
  WBPS gene models (inspected cases are long genes fragmented in the annotation, e.g. a 25-exon
  voltage-gated Ca²⁺ channel chain over 7 WBPS models) and 6 genes are covered by ≥ 2 loci (collagen-like
  repetitive genes: target restarts inside one gene break the chains; flagged `low_complexity`).
  Repetitive genes can therefore be split; the reverse table quantifies it per genome.

Smoke test with the **real library interface** (`data/library/library_metadata.tsv.gz` +
`self_set_metadata.tsv` of 02_library; main hits still from the Swiss-Prot proxy because the clustered
library FASTAs did not exist yet; self hits from a real search of the 5.1 Mb slice vs the 318-protein
`self_set.fasta`): 99,035 HSPs → 22,312 chains → 345 loci in 11.7 s (1.7 GB RAM, mostly the 168 MB
metadata table); 95 self-only loci, of which 63 are `repeat_like` — one T. solium TrEMBL "Talin-1"
entry (A0ACN2YUG3) whose ~60-aa segment hits ~180-nt elements genome-wide (mostly outside WBPS gene
models), i.e. a repeat-derived segment in a self protein; this motivated the `repeat_like` flag.
annotate_loci: 252 annotated / 17 partially annotated / 76 novel; TSOL16B (Q868Z6) and the FnIII
oncosphere-antigen contigs are recovered as self-only `taeniid_onco_antigen` / `fn3` loci.
Scale: 1.94 M HSPs (slice hits ×20) → 440,840 chains → 5,040 loci in 182 s, 1.1 GB RAM.

## Round 2 (12 Dec): fixed rule, family from the domain on the locus, re-derivation per assembly

The locus layer is a supplementary resource (recall of known domain-bearing genes, bounded false-locus rate, a list of
domain-confirmed loci without gene models). **Loci are not genes; no number below is a gene count.**

**Fixed rule** `bits63_43_supportv1_domainfamily_r2` (`FIXED_RULE.md`, `fixed_rule.json`; frozen 14:14 on 12 Dec after
WBPS, before Mexico; one post-freeze bug fix, recorded there): anchors >= 63 bits / members >= 43 bits / identity
>= 30 % / length >= 50 aa, support rule v1, `high_confidence` = `validate_loci.hc_versions()` v1 unchanged.

**Family assignment** (`locus_family.py`, R1-32 / S3-07): the old score-vote label is replaced by `family_locus`, the
highest-precedence family CONFIRMED on the locus's own translated sequence: Pfam GA domains of route-B families
(the gene-level truth-set families; legacy rows only informational) or, for the family without a Pfam signature, the
frozen module-10 unit rule run on the locus proteins with `--tag <dataset>` (>= 1 OAF unit -> `taeniid_onco_antigen`;
oncA-like units and no OAF unit -> `oncA_like_fn3`, precedence just before `fn3`). Otherwise `family_unconfirmed`.
InterPro-/name-only families (selectin, catenin, alpha_catulin, cam_named, lectin_other) cannot be confirmed on a
locus. Column contract: `locus_family.py` docstring. Old columns survive only as `library_vote_*`; the final tables
contain no `family`, `family_vote_frac`, `best_target_family`, `family_cluster`, `adhesome_set*`, `family_confirmed`,
`family_domain_status` (tested). `domain_confirmed_set` = `high_confidence` AND `domain_confirmed`.

**Commands** (env `adhesome`; one thread, nice 10, CPU only; never writes under `data/search` or `data/loci`):
```bash
workflow/04_loci_next/rederive_fixed_rule.sh tsol_wbps     # then tsol_mex; tsol_hua / tsol_pun once data/search/<ds>.done exists
DRY_RUN=1 workflow/04_loci_next/rederive_fixed_rule.sh tsol_hua   # print the commands
python -B workflow/04_loci_next/rule_manifest.py check     # rule-defining files vs fixed_rule.json
python -B workflow/04_loci_next/key_numbers.py upsert --name <n> --value <v> --definition <d> --source <file>
```
Registry: `assemblies_r2.tsv`. Steps: `rerun_dataset.sh` (`SWEEP=0`, side tables to `data/loci_next/<ds>/rerun_tables`;
bits loci = fixed rule, E-value loci = sensitivity) -> `22_classify_units.py` on the locus proteins (both modes) ->
`locus_family.py assign` -> `te_repeat_filter.py` prep/run (`--chunk-size 250`)/filter (`--family-column
family_locus --max-copies 3`) -> `export_fixed_rule.py` -> (WBPS only) `validation/benchmark_family.py` ->
`rule_manifest.py dataset` (RULE.json). Idempotent (step markers in `data/loci_next/<ds>/.ok/`; `FORCE=1` redoes).
Tools: MMseqs2 CPU build 20.ae60e (module-10 sweep), HMMER 3.4 / pyhmmer, BLAST+ 2.17.0, Pfam-A 39.0, Python 3.11.
Runtimes (sum of steps; `assembly_summary.tsv`): WBPS 1,445 s, peak RSS 3.8 GB; Mexico 1,664 s, 4.6 GB (the first WBPS
TE run without query chunks peaked at 10.2 GB; chunking gives an identical blastn table at 1.3 GB).

**Outputs.** `data/loci_next/<ds>/`: `rerun/` (loci, chains, locus proteins, locus Pfam, validation of both modes),
`units_{bits,evalue}/` (module-10 tables), `family_{bits,evalue}/` (family columns, pre-TE final table,
`locus_family.json` incl. the hc-excuse sensitivity), `te_filter/`, `logs/`, `RULE.json`.
`results/loci_next/<ds>/`: `<ds>.loci_final.tsv`, `.domain_confirmed_loci.tsv`, `.novel_loci.tsv`,
`.class_counts.tsv`, `.family_counts.tsv`, `.sensitivity_rules.tsv`, `.saturation.tsv`, `.positive_controls.tsv`;
`results/loci_next/assembly_summary.tsv` (one row per assembly, replaced on re-run), `r2_key_numbers.tsv` (keyed by
`name`; other writers' rows are kept), `benchmark/` (WBPS).

**WBPS benchmarks** (`results/loci_next/benchmark/`):
* Family-label precision, clean annotated loci in Pfam-defined families: old vote 196/3,108 = 6.3 % (production-rule
  loci; 196/3,117 on the fixed-rule loci) -> `family_locus` 155/161 = 96.3 %. The denominator collapses because most
  vote labels are not supported by any domain on the locus (those loci are now `family_unconfirmed`); and for the new
  label the measure is Pfam-on-locus vs Pfam-on-gene-model concordance, not independent truth.
* Recall of the 249 Pfam-GA genes (clean loci): any locus 240 (96.4 %); a locus confirming one of the gene's families
  215 (86.3 %); `family_locus` = the gene's primary family 173 (69.5 %) vs old vote strict 213 (85.5 %) / lenient 233
  (93.6 %). The primary-family loss is mostly fn3 genes whose loci carry OAF (14) or oncA-like (12) units
  (`bench_family_confusion_domain_tsol_wbps.tsv`) — a consequence of the unit route's precedence, in agreement with
  module 10's gene classes for 50 of the 51 OAF/oncA-like genes with a locus (`bench_module10_genes_tsol_wbps.tsv`;
one module-10 oncA-like gene has an OAF-unit locus).
* Curated OAF loci (71 rows of module 10): 50 found (unchanged); `family_locus` = `taeniid_onco_antigen` (OAF unit)
  for 50/50 (old vote: fn3 38, taeniid_onco_antigen 12). Not independent of module 10: the curated set was defined by
  the same unit rule on the full models; the result shows that the partial locus proteins still carry a callable unit.
* hc-excuse sensitivity (report only): 0 WBPS loci (0 Mexico) would change `high_confidence` if the LC excuse used
  `domain_confirmed`.

**Per assembly** (`assembly_summary.tsv`): WBPS 5,715 loci / 3,771 clean / 1,450 hc / 293 domain-confirmed /
244 domain_confirmed_set; Mexico 6,253 / 3,818 / 1,485 / 301 / 241. Loci without a gene model (WBPS19 / GenBank
models): WBPS 1,957 (hc 47; domain_confirmed_set 22; after the TE filter 74 / 22 / 11); Mexico 2,731 (hc 128;
39; after the TE filter 237 / 63 / 22). The Mexico excess probably reflects its sparser GenBank annotation (11,854
gene features; not checked locus by locus). Unit-route loci (OAF / oncA-like) without any non-TE Pfam domain on the locus always fail the TE filter's
intact-Pfam criterion (`no_pfam_domain`; known limitation inherited from R1-30); those that also carry e.g. PF00041 can pass.

**oncA-like naming vs the gene-level tables** (not changed here; for the integration team): module 11 gives
oncA-like-only genes no family label (they enter the adhesome only through their own Pfam domain, typically `fn3`) and
counts the `oncA_like_FnIII_group` (oncA-like unit-bearing genes, incl. the 3 mixed genes) separately; here
`oncA_like_fn3` is a locus family that outranks `fn3`, and mixed loci are `taeniid_onco_antigen` only.
