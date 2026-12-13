# E: triage S1-14, the 24 gene models that combine an OAF unit with oncA-like units

## Result

| species (gene set) | models | verified_single_transcript | contradicted_fused_models | partly_supported | untested_no_expression | untested_no_transcript_data |
|---|---|---|---|---|---|---|
| T. solium (tsol_wbps 3 + tsol_gb 3, which are the same 3 loci) | 6 | 0 | 0 | 4 | 2 | 0 |
| T. saginata | 6 | 0 | 0 | 0 | 0 | 6 |
| T. asiatica | 6 | 0 | 0 | 0 | 0 | 6 |
| T. multiceps | 5 | 4 | 0 | 0 | 1 | 0 |
| E. multilocularis | 1 | 1 | 0 | 0 | 0 | 0 |
| **overall, 24 models** | 24 | **5** | **0** | **4** | **3** | **12** |
| overall, 21 distinct loci | 21 | 5 | 0 | 2 | 2 | 12 |

**Allowed wording.** Verified models exist in two species: T. multiceps (Tm4G010476, Tm4G010477, Tm4G010478, Tm4G010480) and E. multilocularis (EmuJ_000411000). The reciprocal best-hit pair EmuJ_000411000 = Tm4G010480 is verified in both. So "linked by architecture" meets the triage rule under both readings: (i) verified models in at least 2 species; (ii) one orthologous pair verified in both. The claim is limited to those two species.

Suggested sentence: "In T. multiceps and E. multilocularis, spliced RNA-seq reads join an OAF-unit exon to an oncA-unit exon in 5 gene models that combine both unit types, so these are single transcripts. In T. solium the three such loci are not verified (partly supported or not expressed), and the T. saginata and T. asiatica models are untested (no transcript data)."

For T. solium, T. saginata and T. asiatica keep "gene models that combine both unit types (unverified; adjacent genes in arrays may be fused by annotation)". Use "predicted" before any topology term.

**Dependence on amendment A1.** Amendment A1 was written after I first looked at the bundle tables and before any class was assigned. It counts a bridge intron as supported when the bridge is re-routed through an unannotated exon. Only Tm4G010476 depends on it:
- Without A1, Tm4G010476 would be `contradicted_fused_models` (rule C1: both sides are expressed in SRR5032914 but the model's bridge intron has 0 reads).
- With or without A1, the conclusion is the same: 4 verified models without it (Tm4G010477, Tm4G010478, Tm4G010480 and EmuJ_000411000), still in 2 species.

## Counts that decide each class (for recounting)

Counting convention is the one in `workflow/06_expression/22_junctions.py`:
- primary alignments only;
- CIGAR N gives the intron as its first and last intronic base, 1-based;
- both anchors must be at least 8 aligned bases;
- each read pair (fragment) counts once per intron, after removing a trailing /1 or /2 from the name;
- "unique" means every supporting mate has NH:i:1.

MAPQ >= 10 counts are identical in every bridge cell. A plain `samtools view | grep N` count can be higher, because it ignores the anchor rule.

BAM paths:
- T. solium: `data/rnaseq/hisat2/pass1/<lib>.bam`, plus `data/antigen_family/rnaseq/SRR1466803{2,3}.tsol_wbps.bam` for the two `<run>_full` libraries.
- T. multiceps and E. multilocularis: `data/xspecies_expression/hisat2/<run>.genome.bam`.

T. multiceps libraries:
- SRR5032912 adult scolex/neck
- SRR5032913 whole adult
- SRR5032914 oncosphere
- SRR5032915 immature/mature proglottids
- SRR5032916 protoscolex
- SRR5032917 gravid proglottids
- SRR5032918 cyst wall

E. multilocularis libraries:
- DRR030365 and DRR030368: non-activated oncosphere
- DRR030369: activated oncosphere
- DRR030366 and DRR030367: metacestode

| model | contig | bridge intron(s) | unique spliced fragments per library (non-zero) | class, basis |
|---|---|---|---|---|
| tmul Tm4G010478 | LG4 (-) | 17801358-17801536 | SRR5032914 1037; SRR5032917 21; SRR5032913 1; SRR5032915 1 | verified. One-intron bridge, so every such read joins the OAF exon (17801537-17801839) to the oncA exon (17801055-17801357). 1042 tie fragments; 85 unspliced pairs (not counted as ties). |
| tmul Tm4G010480 | LG4 (+) | 17822197-17822852 | SRR5032914 26; SRR5032913 1; SRR5032917 1 | verified. 23 tie fragments. |
| tmul Tm4G010477 | LG4 (-) | 17780022-17780188 and 17779590-17779703 (generic FnIII exon 17779704-17780021 between) | i2: SRR5032914 87, SRR5032917 4, SRR5032916 3, SRR5032915 1. i3: SRR5032914 163, SRR5032917 5, SRR5032915 1 | verified. 9 single fragments span OAF exon to oncA exon through a bridge intron (SRR5032914 8, SRR5032915 1). Same-library continuity in SRR5032914 (87/163). Caveat: model intron 5 (17758436-17778799, 20 kb) has 0 reads against 501 for the competing junction 17778524-17778799. The 3' part of the model (oncA units 5-7) is therefore probably a separate gene; only the OAF-generic-oncA(3,4) part is verified. |
| tmul Tm4G010476 | LG4 (-) | 17731837-17732427 | 0 in all 7 libraries. Instead, in SRR5032914: 17731837-17731920 = 261 and 17732239-17732427 = 236 (SRR5032917: 3 and 8), around an **unannotated 318-bp exon LG4:17731921-17732238** (in frame, no stop) | verified via A1. 14 fragments in SRR5032914 join the OAF and oncA exons through that exon. The model needs correcting: the bridge has an extra exon, and model intron 3 (17717399-17731046) is also not used. Signal C4 listed: in SRR5032915 the oncA side has 13 spliced reads and the OAF side has 0 reads. |
| tmul Tm4G010475 | LG4 (+) | 17665306-17665953 | 0 everywhere; no read on any exon | untested_no_expression |
| emul EmuJ_000411000 | pathogen_EmW_scaffold_07 (-) | 6755594-6756162 | DRR030365 18; DRR030368 11 | verified. 29 tie fragments. Caveat: its OAF units are weak (70 and 47.7 bits; tips are "OAF_divergent"). Last model intron 6753162-6753331 has 0 reads against 13/18 for a competitor (3' end of the model). |
| T. solium TsM_000495600 = TSMEX_010089 | pathogen_TSM_contig_01319 (-) | 14620-14837 and 14188-14301 | i1: SRR32203147 2; one read each in SRR28957000, SRR32203145, SRR32203146, SRR32203148, SRR32203150. i2: SRR32203141 3, SRR32203147 1 | partly_supported. Both bridge introns reach >= 2, but never both in the same library, and no fragment or EST ties the two sides. Other ESTs: GT890260.1 splices non-bridge intron 13832-13884; GT892775.1 retains it. |
| T. solium TsM_001105300 = TSMEX_000953 | pathogen_TSM_contig_03149 (+) | 946-1152 and 1471-1588 | i1: SRR32203143 3. i2: SRR32203143 1 | partly_supported. 1 of 2 bridge introns supported; continuous exon coverage of 3-6x in SRR32203143, but i2 is below 2. |
| T. solium TsM_000855200 = TSMEX_011006 | pathogen_TSM_contig_01698 (+) | 4600-4815 and 5134-5247 | 0 in all 35 libraries | untested_no_expression |

**Other checks:**
- **No contradictions anywhere.** No model meets C1, C2 or C3. The only C4 signal is the one listed for Tm4G010476, which is verified.
- **Soft clips.** 29 groups of >= 3 reads; none is polyA or a leader candidate inside a bridge region. The test for a spliced-leader start has no reference leader sequence: it looks for a recurring 5' clip at an AG acceptor.
- **T. solium recount.** My pysam recount equals `junctions_genomewide.tsv.gz` in 910 of 910 cells (26 model introns x 35 libraries).

**T. solium annotations and assemblies.**
- The 3 WBPS and 3 tsol_gb models are the same 3 loci. They have identical proteins (crosswalk "identical", 100 %), identical exons after the lift to tsol_wbps, and GenBank transcript ids geneTsM_*. The GenBank annotation is a lift of the WBPS models, not an independent annotation, and it does not split any locus.
- Every model span lies on one contig of tsol_mex, tsol_hua and tsol_pun, with one exception: TsM_000855200 is split across 2 tsol_hua contigs. That is an assembly break inside exon 1, not evidence of two genes.
- Comparators have one assembly each. The second T. asiatica GFF3 on disk (PRJEB532) was not compared because its genome is not on disk.

**T. saginata and T. asiatica.** No RNA-seq or EST is on disk; their only reads are genomic. One ENA query (read_run, TRANSCRIPTOMIC, tax_tree 6206 / 60517) found public RNA-seq: SRR2895139 and SRR1563157 (T. saginata) and SRR2895068 (T. asiatica). I did not download them, so these 12 models stay `untested_no_transcript_data`.

## UniProt A0ACN2YQD6

- TrEMBL (unreviewed), protein existence 4 "Predicted", annotation score 1.0.
- Taenia solium, 499 aa, submission name "Oncosphere antigen A".
- ORF name TSMEX_010089, from EMBL KAL5962180.1 on WGS contig MIEF01009193 (genomic DNA; proteome UP001732900).
- Its sequence is identical to tsol_gb KAL5962180.1, which is mixed model TSMEX_010089 = WBPS TsM_000495600 (`partly_supported` here).
- Features are automatic only: Phobius TM helix 471-498 and PROSITE FN3 domains 100-196 and 309-406.
- It carries no transcript or protein evidence; it is the translation of a gene prediction.
- JSON: `data/gene_models_r2/uniprot/A0ACN2YQD6.json` (frozen copy in the bundle).

## Stable clades of the OAF units of verified models (`r2_mixed_architecture_clades.tsv`)

| model | OAF unit tip | smallest stable bipartition | stable bipartitions containing the tip |
|---|---|---|---|
| Tm4G010476 | Tmul__Tm4G010476_2-96 | S039 (5 tips; tasi 1, tmul 2, tsag 1, tsol 1; within Taenia) | S039, S005 |
| Tm4G010477 | Tmul__Tm4G010477_28-123 | S039 | S039, S005 |
| Tm4G010478 | Tmul__Tm4G010478_27-122 | S038 (5 tips; tasi 1, tmul 1, tsag 2, tsol 1) | S038, S005 |
| Tm4G010480 | the same tip as Tm4G010478 (identical OAF unit) | S038 | S038, S005 |
| EmuJ_000411000 | both OAF units | S005 (21 tips: emul 2, htae 1, tasi 5, tmul 4, tsag 6, tsol 3; Taenia + Echinococcus + Hydatigera) | S005 |

All these tips are "OAF_divergent"; none is in a named-antigen clade.

## Files

**New:**
- `workflow/11_integration/gene_models/r2a_06_mixed_architecture.py` (evidence layer)
- `workflow/11_integration/gene_models/e15_r2_mixed_architecture.py` (grading)
- `workflow/11_integration/gene_models/tests/test_r2_mixed_architecture.py`
- Bundle, under `inputs_round2/`: `mixed_models_exons.tsv`, `mixed_intron_counts.tsv`, `mixed_exon_coverage.tsv`, `mixed_bridge_links.tsv`, `mixed_softclips.tsv`, `mixed_libraries.tsv`, `mixed_uniprot_A0ACN2YQD6.json`, `mixed_ena_tsag_tasi_rnaseq.tsv`
- Results: `results/integrated/gene_models/r2_mixed_architecture_{definitions,evidence,introns,summary,clades}.tsv`
- Data: `data/gene_models_r2/uniprot/` (JSON, URL, retrieval time) and `data/gene_models_r2/mixed/ena/`

**Changed:**
- `run_all.sh`: e15 inserted after e14.
- `run_r2_evidence.sh`: r2a_06 added as its last step.
- `README.md`: new section.
- `inputs_round2/MANIFEST.tsv`: 8 rows plus the `(mixed_frozen_utc)` stamp, replaced in place.
- `results/integrated/gene_models/r2_key_numbers.tsv`: 14 `mixed_*` rows appended; the first 72 rows are byte-identical.

## Re-run

```bash
source "$(conda info --base)/etc/profile.d/conda.sh"; conda activate adhesome-reads
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 PYTHONHASHSEED=0 nice -n 10 python3 workflow/11_integration/gene_models/r2a_06_mixed_architecture.py   # ~10 s
conda activate adhesome
nice -n 10 python3 workflow/11_integration/gene_models/e15_r2_mixed_architecture.py
python -m pytest -q -p no:cacheprovider workflow/11_integration/gene_models/tests
```

**Verification:**
- A clean `WPE_OUT=<scratch>/out WPE_WORK=<scratch>/work bash workflow/11_integration/gene_models/run_all.sh --clean` passed (46 s; 40 tests passed, 1 skipped).
- All pre-existing outputs are byte-identical to production, with two expected exceptions: `r2_key_numbers.tsv` (my appended rows only) and `checks/feature_tool_provenance.tsv` (it records the scratch WPE_WORK path; md5 identical).
- r2a_06 is deterministic: a rerun gives identical md5s, only the timestamp changes.
- The BAM spot recount (Tm4G010478 bridge, SRR5032914 = 1037) passed when run with pysam in adhesome-reads; it is skipped in env adhesome, which has no pysam.

## Limits and substitutions

- **A1 was added after seeing the data** (stated in the definitions); see "Dependence on amendment A1" above.
- **Thin read support.** The T. multiceps verification rests mainly on one oncosphere library (SRR5032914), since there is one library per stage. E. multilocularis rests on two non-activated oncosphere libraries.
- **Spliced-leader test.** It is data-driven: no reference SL sequence was used.
- **Comparator ESTs.** Not used: none are on disk.
- **T. asiatica PRJEB532.** That second annotation was not compared (its genome is not on disk).
- **Network calls.** Two plain-HTTPS calls (UniProt REST and one ENA portal query) with a generic user agent. No reads were downloaded, no genome-wide alignment was run, and nothing ran on the GPU.
- **Production search.** Not touched (driver PID 1132378 still running).
