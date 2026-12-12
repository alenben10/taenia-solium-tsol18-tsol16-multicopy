# Brief B — spliced-read and EST evidence at antigen-family and oncA-like loci (R2-13; evidence for R2-11, R2-12)

Read `COMMON.md` in this directory first; it is binding.

## Why
Two "curated" antigen-family gene models contradict the RNA-seq: at TsM_000120000 (locus `tsol_wbps:L084`) and
TsM_000334200 (`tsol_wbps:L060`) the egg libraries give 436 and 336 spliced reads on the existing WBPS intron
versus 1 and 0 on the curated introns (`results/antigen_family/rnaseq_intron_support.tsv`). So far spliced
alignments exist only for the two egg libraries (full depth) and the first 8 M pairs of three cyst libraries,
although several family members are cyst-expressed (e.g. TsM_001033600, 160–240 TPM in cyst/scolex libraries).
Another team (gene models, WP-E) will re-grade every model. YOUR job is to produce the evidence tables they need.
Family membership is being revised concurrently by a third team, so everything must be keyed on genomic
coordinates (contig, start, end; intron start/end) on the WBPS19 assembly, with locus/gene ids as annotation only,
and a genome-wide junction table must exist so that any future locus can be looked up without re-alignment.

## Files you own
- `workflow/06_expression/` new scripts numbered `20_`–`29_` and `README_splice_evidence.md` (your README section;
  the main `README.md` belongs to agent A — do not edit it). Do not touch `slots.py`, `environment*`, `VERSIONS.txt`.
- `data/rnaseq/hisat2/` (BAMs, logs), `data/rnaseq/est/`, `data/rnaseq/index/hisat2_wbps19*` if you build an index.
  Disk: at most 25 GB at any time (33 genome-wide BAMs of 10 M pairs are expected to be ~0.4–0.6 GB each).
- `results/expression/splice_evidence/` (all your result tables, figures, SUMMARY).
- `manifests/rnaseq_hisat2_runs.tsv`, `manifests/rnaseq_est_records.tsv`, `manifests/rnaseq_est_fetch_log.tsv`.
CPU: request 2 slots for HISAT2 (`hisat2 -p 2` piped into a single-threaded `samtools sort`), 1 slot for
everything else. Start the alignment loop first (detached, resumable, one library at a time), then write the
downstream code while it runs.

## Inputs
- 33 included *T. solium* RNA-seq runs: `manifests/rnaseq_samples.tsv` (`included == yes`; `stage_group`, `study`,
  `condition`, `replicate`, `salmon_libtype`: the 21 activation libraries are stranded `ISR`, all others unstranded
  `IU`); FASTQs in `data/rnaseq/fastq/<run>/<run>_{1,2}.fastq.gz` (raw, untrimmed; do not modify or delete).
- Genome and annotation: `data/rnaseq/ref/taenia_solium.PRJNA170813.WBPS19.genomic.fa.gz` and
  `...annotations.gff3.gz` (CDS-only models). A HISAT2 index built with 2.2.1 exists read-only at
  `data/antigen_family/rnaseq/idx/tsol_wbps` (genome `data/antigen_family/genomes_tsol/tsol_wbps.fa`, same contig
  names); use it if hisat2 2.2.3 reads it and the genome is byte-identical in sequence, otherwise build your own
  under `data/rnaseq/index/` (state which).
- Existing full-depth egg alignments (read-only; HISAT2 2.2.1, `--no-unal --max-intronlen 20000`, no annotation):
  `data/antigen_family/rnaseq/SRR1466803{2,3}.tsol_wbps.bam`. Include them as two extra "libraries" at full depth
  (the egg libraries have only ~1.5 % parasite mRNA reads, so the first 10 M pairs alone are thin).
- Loci: `results/antigen_family/family_loci.tsv` rows with `assembly_tag == tsol_wbps` (71 OAF loci with contig,
  start, end, strand, `exons`, `intron_sites`, `existing_model`); curated models
  `results/antigen_family/tsol_curated.gff3`; WBPS OAF genes (34) and oncA-like genes (18) with tag `tsol_wbps` in
  `results/antigen_family/proteome_family_members.tsv` and `proteome_oncA_like.tsv` (take their coordinates and
  introns from the WBPS GFF3). Build ONE locus list = union of all of these, merged by coordinate overlap, with
  the source(s) of each locus; save it (`results/expression/splice_evidence/loci.tsv`, BED-like + ids).

## What to produce
1. **Alignment** of the first 10,000,000 read pairs of each of the 33 libraries (exactly the first 40,000,000
   FASTQ lines of each mate; record pairs in / aligned / uniquely aligned per library in
   `manifests/rnaseq_hisat2_runs.tsv`, with the input rule, tool versions and full command line), splice-aware,
   HISAT2 2.2.3. Parameters must be stated and justified in the README: `--max-intronlen 20000 --no-unal`;
   `--rna-strandness RF` for the ISR libraries only; pass 1 WITHOUT any annotation or known splice sites, so that
   WBPS and curated models are treated symmetrically and the result is comparable with the existing egg BAMs
   (write `--novel-splicesite-outfile`). Then a cheap second pass restricted to the loci: pool the pass-1 novel
   splice sites of all libraries with the introns of the WBPS and the curated models, extract every read pair with
   an alignment within a locus +- 5 kb, and re-align those pairs to the whole genome with
   `--novel-splicesite-infile`/`--known-splicesite-infile` so that reads with short overhangs can cross introns;
   report pass-1 (de novo, primary) and pass-2 counts side by side. If you choose another known-junction/2-pass
   design, state why; it must not favour one model set over the other.
2. **Genome-wide junction table per library** (pass 1): contig, intron start, intron end (1-based inclusive first
   and last intronic base — the convention of `results/antigen_family/rnaseq_intron_support.tsv`), strand from XS,
   donor/acceptor dinucleotides, fragments (all) and uniquely mapped fragments (`NH:i:1`), max anchor.
   Counting convention (identical to agent A's, results must agree at the egg libraries): a fragment supports an
   intron when a primary alignment (mapped, not secondary/supplementary) has an `N` CIGAR operation with exactly
   these intron coordinates and at least 8 aligned bases on each side of that `N`; each read pair is counted once
   per intron. One compressed long table for all libraries (`junctions_genomewide.tsv.gz`) is fine.
3. **Intron-support table for the gene-model team**: for every locus of the union list, every intron of BOTH the
   WBPS model(s) overlapping the locus and the curated model, and every other junction with >= 2 unique fragments
   in any library (or any EST) lying within the locus +- 2 kb ("novel"; say which annotated splice site, if any,
   it shares), with spliced-fragment counts (all / unique; pass 1 and pass 2) per library and pooled by
   `stage_group` (and by study). Long format `intron_support_by_library.tsv`, wide summary
   `intron_support_by_stage.tsv`; each row carries contig, intron start/end, strand, the locus coordinates and id,
   model source (`WBPS:<gene>`, `curated:<locus>`, `novel`), intron index within the model, splice dinucleotides,
   and whether the intron is shared between the two models. Note multi-mapping between near-identical paralogues:
   classes must rest on unique fragments, but give both.
4. **Exon-coverage table** per locus x model x library: fragments overlapping the model's exons (all / MAPQ >= 10),
   reads per million parasite-mapped fragments, for the stranded libraries sense and antisense separately, plus
   fragments in introns and in 500-bp flanks, so that "expressed in cysts with spliced reads" can be shown or
   refuted for each member (R2-13 asks this explicitly for TsM_001033600).
5. **ESTs**: download all *T. solium* EST records from NCBI nucleotide (the triage found 74,730; e.g.
   `txid6204[Organism:exp] AND is_est[filter]` — verify the count and say which query you used) with E-utilities
   (history server, batches, <= 3 requests/s, generic user agent, no e-mail/tool name that identifies a person or
   project), as FASTA plus the GenBank/GBSeq metadata needed to record, per EST: accession, length, clone library,
   `dev_stage`/`tissue_type`/strain/note where given, and the library's stage as stated by dbEST
   (`manifests/rnaseq_est_records.tsv`; a library-level summary table too). Verify the number of sequences against
   the search count. Align with `minimap2 -x splice` (state the exact options; ESTs are unoriented and error-prone)
   to the WBPS19 genome; report ESTs aligned / with >= 1 intron; then per locus: ESTs overlapping it, and per intron
   (same three sources as item 3) the number of ESTs that splice it exactly, by EST library/stage
   (`est_intron_support.tsv`, `est_locus_hits.tsv` with EST accession, library, stage, alignment identity and
   coverage). ESTs are expected to come from cysticercus and adult-worm libraries, not from eggs: verify and state.
6. **Checks you must run and report**: (i) at the two full-depth egg libraries your counts for the introns in
   `results/antigen_family/rnaseq_intron_support.tsv` (column `spliced_reads`) agree with that table or the
   difference is explained by the counting convention; (ii) L084/TsM_000120000 and L060/TsM_000334200: counts for
   the WBPS versus the curated introns in every library and in the ESTs; (iii) TSOL18 (L050, TsM_000390400);
   (iv) TsM_001033600 in the cyst/scolex libraries; (v) a sanity check of the pipeline on 20 highly expressed
   multi-exon housekeeping genes (annotated introns should be supported in nearly every library).
7. **Summary for the gene-model team**: `results/expression/splice_evidence/SUMMARY.md` with the schema of every
   table, n libraries per stage group, a per-locus digest table (`locus_evidence_digest.tsv`: for each locus and
   each model, introns total / supported by >= 2 unique spliced fragments in >= 1 library / contradicted (a
   competing junction sharing one splice site has >= 10x more unique fragments), best-supported library and stage
   group, EST support) and a short list of loci where the WBPS model, the curated model, or neither is supported.
   Do NOT re-grade or edit the models (WP-E does); do not write into `results/antigen_family/`.
   An optional figure (junction support per locus by stage group; script + tidy TSV) is welcome but second priority.

## Final message
Follow the hand-back section of `COMMON.md`; numbers first (libraries aligned, alignment rates, loci, introns
tested, how many loci have spliced support for which model, EST counts), then schemas, commands, and problems.
