# 04_loci — HSPs → chains → non-redundant genomic loci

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
   *Anchor* HSP = published thresholds: E ≤ 1e-10, identity ≥ 30 %, alignment length ≥ 50 aa
   (`--evalue --min-pident --min-alnlen`). E-values are **per-ORF MMseqs2 E-values** (search space =
   ORF length × library size), so a database-size-independent `--min-bits` threshold is also
   available and the bit score is carried everywhere. *Member* HSP = anything the search reported
   (E ≤ 1e-3): weak exons may join a chain but **a chain needs ≥ 1 anchor** (`--strict-members true`
   restores HSP-level filtering only). No query-coverage filter (HSP length / contig length is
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
