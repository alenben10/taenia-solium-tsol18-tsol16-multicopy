# A. Gene models, round-2 fix-back and completion (triage S2-03 / S2-04 / S2-18)

All of F1–F7 and C1–C4 are done. The production outputs in `results/integrated/gene_models/` come from one final `run_all.sh` run, and pytest passes (35 tests). Two `--clean` runs into scratch directories gave identical sha256 for all 68 output files. Nothing was committed.

## 1. Numbers first

**Old -> new class for the 95 units** (`r2_old_vs_new_classes.tsv`). Rows are the round-1 class; columns are the round-2 classes complete / partial / contradicted / fragment / homology / single-exon.

| round-1 class | complete | partial | contradicted | fragment | homology | single-exon |
|---|---|---|---|---|---|---|
| RNA_partially_supported (9) | 0 | 7 | 0 | 2 | 0 | 0 |
| RNA_supported (21) | 14 | 1 | 0 | 6 | 0 | 0 |
| contradicted_by_RNA (10) | 0 | 0 | 8 | 2 | 0 | 0 |
| homology_only (39) | 0 | 0 | 0 | 5 | 34 | 0 |
| not_assessable_single_exon (16) | 0 | 0 | 0 | 1 | 0 | 15 |

The previous agent's result was 13 fragments, with 9 contradicted and 37 homology_only.

**Fragment flags for all 95 units**
- 6 proven_by_transcript:
  - TsM_000085200 and TsM_000120000: partner_model, plus contig_08084 as a partner contig without a model.
  - L119 and TsM_000501100: partner_model.
  - TsM_000819700 and TsM_001089500: partner not assembled in tsol_wbps, complete on tsol_mex.
- 10 probable. All have class override b (contig-end truncation plus a colinear continuation in another assembly):
  - TsM_001033600: complete_on tsol_mex MIEF01007566.1.
  - TsM_000551300, L007, L064, L098, L107, L118, L131, L134: continues_on another assembly.
  - L065: partner contig contig_05482, placed through tsol_hua.
- 12 possible_contig_edge_only, partner unknown.
- 67 none.

**For the 42 annotated gene models carrying OAF units**
- Flags: proven 4 (2 partner_model, 2 not_assembled/complete_on tsol_mex; TsM_000120000 also has a partner contig without a model). Probable 1 (TsM_001033600). Possible 2 (TsM_000121200, TsM_001215100).

**Gene range: 41–42 distinct genes**, reasoned row by row in `r2_gene_complement_statement.tsv` (table_part OAF_reasoning_step):
- Start from 42 models.
- Subtract 1 for the only merge that passes the colinearity test: TsM_000085200 + TsM_000120000 (GU338867.1, GT892870.1, GT892185.1).
- Fragments whose partner is unassembled or is a contig without a model (TsM_000819700, TsM_001089500, TsM_001033600) do not reduce the count.
- The 2 "possible" models are assumed to be distinct genes. If they were one gene, the lower bound would drop by at most 1.
- That gives a lower bound of 41.
- The upper bound is 42. L084 (the 3' exons on contig_02710) stands for about 2 collapsed copies, joined by transcripts to two different upstream exons: the contig_01079 type (TsM_000085200) and the contig_08084 type (GT892185.1; its upstream exon is not assembled). These may be two genes, only one of which has an annotated 5' model.
- Copies collapsed elsewhere add genes beyond the models (`results/read_based/`).
- Across all 95 units the range is 93–95. Proteins: 43 complete_protein, 12 fragment_no_protein_prediction, 40 unresolved.

**Contig edges, 17 vs 18** (`r2_contig_edge_reconciliation.tsv`)
- The triage figure of 17 is reproduced exactly: 17 OAF-class units have a selected model that is open (no start or no stop) within 300 bp of a contig end.
- Adding the round-1 contig_edge_partial flag gives 21.
- The module-10 locus flag gives 22 OAF final-family loci (15 own row, 6 linked to a gene row, 1 ORF-only); it also counts complete models that sit close to an end.
- The previous agent's "18 possible" counted all classes. Now there are 12 possible across all classes (10 in OAF classes); the others became probable or proven.

## 2. What changed per case (evidence you can re-check)

Coordinates are 1-based. The colinearity data are in `inputs_round2/contig_colinearity.tsv`.

- **TsM_000819700 (L111) and TsM_000308000.** These are not one gene.
  - contig_03884 (2,959 bp) = MIEF01008406.1:32-2990 (+, 99.93 %). The test window contig_03884:2134-2959 maps to 2165-2990 at 99.76 % (colinear).
  - contig_02230 has no alignment to MIEF01008406.1. Its own placement is MIEF01005989.1:1539-9479 (100 %); the test window 3964-4577 maps to MIEF01005989.1:5245-5858 at 100 %.
  - Read back from tsol_mex: MIEF01008406.1:2761-5361 maps to contig_02230:3811-6290 at only 94.16 %.
  - The 15 ESTs (GT891899.1 and others, on MIEF01008406.1 at 98.9–100 % on one contig, blocks …2807-2969 | 3186-3311) are now verdict `paralog_exon_cross-hit_true_partner_not_in_tsol_wbps`. The 4 of 6 junction-spanning RNA-seq fragments take the same verdict.
  - TsM_000819700: proven_by_transcript, partner_status `partner_not_assembled_in_tsol_wbps(complete_on tsol_mex:MIEF01008406.1)`.
  - New model `r2:TsM_000819700:completed_from_tsol_mex_MIEF01008406.1`. Exons: contig_03884:2282-2351 and 2636-2937 (tsol_wbps), then MIEF01008406.1:2969 (a 1-nt continuation of the same exon up to the GT donor) and MIEF01008406.1:3186-3283 (tsol_mex). The exon table has an assembly column.
  - Its protein is 156 aa, identical to the previous joined protein; complete_protein. The tools predict a signal peptide and a GPI-anchor signal.
  - TsM_000308000: no flag; homology_only; round-1 58-aa model. Note added: "paralogous copy; its tail exon contig_02230:4115-4212 is identical to the tail exon of the TsM_000819700 gene". Its family_class change request is dropped.
- **TsM_001033600 (L077).** Was proven and grouped (GL033). Now **probable, basis b**.
  - GT890469.1 is paralogue-level (97.12 % on contig_02359, 97.03 % on tsol_mex), so it gives verdict compatible_paralog_cross-hit.
  - The model (6954-7023, 7225-7508 +) has no stop and ends 26 bp before the contig end (7,534 bp). contig_02359:1-7523 = MIEF01007566.1:29246-36767 (99.83 %; last 1 kb 99.7 %), and tsol_mex continues for 8,695 bp.
  - Completed model `r2:TsM_001033600:completed_from_tsol_mex_MIEF01007566.1`: the tsol_wbps exons, then MIEF 36753-36792 (exon continuation to a GT donor), then 36973-37046 (after an AG acceptor). It is 155 aa and ends …LQKNEEVYAHLTALKTAAKGSGGDSFGLTLLSVISGLLLLSWQ*.
  - That exon structure comes from paralogue-level ESTs (GT890936.1, 98.26 %; 12 ESTs share these splice sites), so the model is **unresolved and not a protein prediction**.
  - The missing tail exon is not L144. A blastn of MIEF01007566.1:36768-37225 against tsol_wbps finds only:
    - nt 1-74 = contig_01944:1-74 at 100 %, which explains the soft clips and read pairs to L064;
    - paralogous hits at 70–87 % elsewhere.
  - contig_11161 is its own 505-bp tsol_mex contig (MIEF01000898.1, 100 %). So the tail exon is unassembled in tsol_wbps.
- **TsM_000833000.** Was probable from read pairs and soft clips, with fragment_no_protein_prediction. Now: **no flag, RNA_supported_complete, complete_protein.**
  - The links are kept as contig_link_note: read pairs to contig_04809 (716) and contig_01944 (31), soft clips to contig_04809:344-372.
  - tsol_mex order on MIEF01007566.1: contig_04719 at 14274-16322, contig_01944[801-1271] at 16280-16750, contig_04809 at 16751-18739. They are adjacent; TsM_000833000 and TsM_001033600 lie about 12.5 kb apart in one array.
- **L064.** No longer a partner of anything.
  - It is probable by rule b: the curated model's 3' end is open 35 bp from the contig start, and contig_01944:1-843 = MIEF01012585.1:723-1565 (99.17 %), which continues for 722 bp.
  - `assembly_discordance` reads: "locus spans a region assembled differently in tsol_mex": 1-843 -> MIEF01012585.1, 801-1271 -> MIEF01007566.1:16280-16750, 1085-10494 -> MIEF01009402.1.
- **L065.** Was probable from read pairs. Now probable by rule b.
  - The model's 5' end is open 49 bp from the right end of contig_02024.
  - tsol_hua AOMU01001224.1 and tsol_pun JSUL01007627.1 continue for 142 bp (99.5 / 99.4 %); the hua continuation maps back to contig_05482:157-298 (partner contig without a model).
  - The read pairs to contig_05482 (46) are a note only.
  - contig_02024 lies on 4 different tsol_mex contigs (assembly_discordance).
- **L106.** Was probable. Now **no flag, RNA_supported_complete, complete_protein.** The read pairs to contig_04359 (15) are explained by adjacency: both contigs are on MIEF01006403.1, 233 bp apart.
- **L007.** GT892026.1 is 97.99 % on the L007 side (paralogue-level). Its upstream exon and the contig_08084-type exon lie on one contig at 99.7–99.8 % in tsol_pun (JSUL01004291.1) and tsol_hua (AOMU01014585.1). contig_00664 is not colinear with JSUL01004291.1 (98.79 %), so the transcript is not linked to L007.
  - L007 is probable (rule b) only through tsol_hua AOMU01008468.1: 99.37 % identity, continuing 178 bp. In tsol_mex, contig_00664 = MIEF01011783.1:1-46413 with no continuation.
- **TSO45-1 (L119 + TsM_000501100).** Accepted as proven; gene group GG020.
  - AF267123.1 has blocks contig_04413:1-1103 (99.64 %) and contig_00392:74692-75157 (100 %).
  - No other assembly carries it on one contig at ≥ 98.5 %: the tsol_mex placements are 96.8 % and 98.1 %.
  - contig_04413 itself has no same-locus placement in tsol_mex (MIEF01005989.1 at 97.3 %).
- **TSO45-4 (TsM_001089500).** Accepted. AF267124.1 now reads `runs_off_contig_end(nt 1-1301 of 1815 on contig_00794:1-1301 (100 %)…)`; in tsol_mex it is single_contig on MIEF01007009.1:39965-41779 at 99.94 %.
  - The part beyond the contig end, MIEF01007009.1:41439-41779, aligns to contig_00392:74631-74971 at 99.1 %. That is not reciprocal: contig_00392 itself sits on MIEF01008989.1. So it is a collapsed paralogous copy, and the partner is not assembled in tsol_wbps.
  - **New:** completed model `r2:TsM_001089500:completed_from_tsol_mex_MIEF01007009.1` (AF267119.1 structure on MIEF01007009.1; canonical splice sites). It is 252 aa and identical to the AF267124.1 (TSO45-4 gene) CDS translation except one residue near the C-terminus (…LLF/LTCT…). Status complete_protein; the tools predict a signal peptide and a GPI-anchor signal. You did not ask for this one.
- **L084 / GU338867.1** (`r2_L084_decisions.tsv`, 10 rows).
  - GU338867.1 is split in all four assemblies. nt 8-63 = contig_01079:25066-25121, MIEF01000975.1, AOMU01013639.1 and JSUL01001481.1, all at 100 %. nt 64-688 = contig_02710 / MIEF01005995.1 at 99.84 %, and only 91.52 % (paralogue-level) in tsol_hua / tsol_pun.
  - Colinearity: contig_01079 = MIEF01000975.1:1-26605 (99.87 %), contig_02710 = MIEF01005995.1:1-5962 (99.88 %), contig_08084 = MIEF01008269.1:1-816 (100 %). Same split in all four assemblies.
  - Frame (F3), verified: the annotated start codon (record nt 54) is contig_01079:25112(+). The genome reads …CGCACC ATG AAT GCA A | GTGAGT; the record block ends at 25121 and the donor GT is at 25122.
  - Your string "…GCA AG | GTGAGT" counts the G at 25122 twice. The cDNA's next G comes from contig_02710 (acceptor …TTTCAAAG|), so the boundary nucleotide is ambiguous.
  - The WBPS model of TsM_000085200 (exon 24804-25135) reads this ATG in the same frame as residue 188 (…SPPIRTMNASES…); so does locus model L028 (residue 302).
  - So the annotated CDS is one FnIII unit (B-type), while the transcript supports the two-FnIII (A-type) gene. This is written in `r2_cdna_records.tsv` (annotated_cds_form, transcript_form_supported, annotated_start_check) and in the report.
  - The same check across all 51 records finds an internal Met only for GU338867.1.
  - Joined model `r2:joined:TsM_000085200+TsM_000120000:GU338867_type`: 326 aa, 5' unresolved. The L028 variant is 440 aa. Neither is a protein prediction.
  - TsM_000120000 is represented by its fragment (135 aa; not_called_fragment).
- **L060.** Kept: the hybrid's intron 5228-7035 rests on one caveat-library EST (GT892284.1, 100 % in all three exons, on one contig in tsol_mex, tsol_hua and tsol_pun).
- **The seven contradicted models.** Six are unchanged: contradicted, no flag, unresolved, not withdrawn.
  - TsM_000551300 (oncA_like) changed. Its 3' end is open 88 bp from the start of contig_02321, and contig_02321 = MIEF01006931.1:789-8606 at 100 %, so tsol_mex continues 788 bp beyond it.
  - It is now probable by rule b, the class becomes fragment, and the protein status becomes fragment_no_protein_prediction.

## 3. Membership change requests

There are 32 requests in `membership_change_requests.tsv`. Each row has table, key, column, current value, requested value, reason and evidence file.
- **Fragment flag as a new column:**
  - In `proteome_family_members.tsv`: 5 genes (TsM_000085200, TsM_000120000, TsM_000819700, TsM_001033600, TsM_001089500).
  - In `family_union_genes.tsv`: 7 genes (the same 5 plus TsM_000501100 and TsM_000551300).
- **Architecture fields of the joined model,** requested as a gene-level flag because its N-terminus is unresolved:
  - TsM_000085200: n_OAF_units 1 -> 2; unit_order OAF-gen -> OAF-gen-OAF.
  - TsM_000120000: architecture OAF_only -> OAF_plus_generic_FnIII; canonical_small_antigen True -> False; n_OAF_units 1 -> 2; unit_order OAF -> OAF-gen-OAF.
- **TsM_000120000 in module 14,** in `egg_specific_secreted.tsv` and `.calibrated.tsv`: secretion_subset (remove), secretory_sp, sp_deepsig, predgpi_score and topology_class_uniform (set to not_called_fragment).
- **Integrated tables:** remove the signal-peptide / GPI value of TsM_000120000 from `consistency_issues.tsv` (line 48), `key_numbers.tsv` (744, 745, 962), `model_plugin_effect.tsv` (2) and `tsol_adhesome_master.tsv` (39).
- **Dropped:** the TsM_000308000 family_class request and all requests that came from the old L111 join or from the L028 variant.

## 4. Member table (C1)

- **Columns added:** unit_id, r2_model, r2_evidence_class, r2_within_contig_class, fragment_flag, fragment_partners, partner_status, gene_group_id, protein_prediction_status, model_withdrawn_round2, secretion_prediction_wording, published_name, published_immunisation_result, published_immunisation_reference, published_localisation_stage, published_localisation_reference, published_results_verification_level.
  - The published_* values come from `config/published_experimental_results.tsv`; 8 units match.
  - The dictionary is complete. No column was removed or renamed. `04_build_master`, `07_consistency_checks`, `08_key_numbers` and `10_render_synthesis` still find every member-table column they read.
- **Existing values changed in 16 units.** The other 79 rows are byte-identical in all old columns.
  - Changed models: TsM_000120000, TsM_000085200, TsM_000819700, TsM_001089500, TsM_001033600, L119, TsM_000501100.
  - Fragments without a model change: L007, L064, L065, L098, L107, L118, L131, L134, TsM_000551300.
  - Columns affected: model_selected / _source, protein_length, unit or family class of the selected protein, secretion_prediction, sp/gpi/n_tm columns, prediction_* and prediction_basis.
  - TsM_000120000 now reads not_called_fragment everywhere, and its wording column says "fragment: no signal-peptide / GPI call". There is no GPI call in its row.
- **Wording:** `10_render_synthesis._short_pred` maps any secretion_prediction value containing "GPI", "secreted", "no signal" or "unknown" to its own wording. So secretion_prediction keeps the round-1 vocabulary, and fragments get the renderer-safe value "not_called_fragment: signal peptide and C-terminal anchor not called (fragment; not a protein prediction)".
  - The new wording is in `secretion_prediction_wording`, e.g. "C-terminal hydrophobic segment, predicted GPI-anchor signal (PredGPI)".
- **WPE_REPORT.md** now opens with a round-2 banner that lists the 16 superseded units. Statements about them are marked "superseded in round 2", and the word "restored" no longer appears.
- **Order in run_all.sh:** e01–e06, then e10–e14 (they read nothing that e07–e09 write), then e07, e08, e09, then pytest.

## 5. Files created or changed

All under `workflow/11_integration/gene_models/` unless noted.
- **New:**
  - `r2a_05_colinearity.py`
  - bundle files `inputs_round2/contig_colinearity.tsv` (654 kB) and `inputs_round2/other_assembly_segments.fa` (1.5 MB); `MANIFEST.tsv` updated
  - working files in `data/gene_models_r2/colinearity/` (~35 MB)
- **Modified:** r2lib.py (Colinearity class, cs walk), e10–e14, e08_member_table.py, e08_dictionary.py, e09_report.py, e04_features.py (TMbed -t 1), gmlib.py (OMP 1 thread), run_all.sh (order), run_r2_evidence.sh (adds r2a_05), README.md (Round-2 section), tests/test_r2_gene_models.py (rewritten).
- **tests/test_gene_models.py:** only the forbidden-words test changed, to exempt the published_* columns that quote the literature. The e07 agent edits this file too.
- **New outputs:** r2_completion_attempts.tsv, r2_contig_edge_reconciliation.tsv.
- **Regenerated:** all r2_* outputs, membership_change_requests.tsv, R2_GENE_MODELS_REPORT.md, family_member_table.tsv (+ dictionary), family_member_summary.tsv, old_tier1_fate.tsv, WPE_REPORT.md.

## 6. Re-run and reproducibility

```bash
# evidence step (about 30 s; minimap2 asm10, 1 thread)
source "$(conda info --base)/etc/profile.d/conda.sh"; conda activate adhesome
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 nice -n 10 python3 workflow/11_integration/gene_models/r2a_05_colinearity.py
# grading, member table and tests (about 40 s with the tool cache)
bash workflow/11_integration/gene_models/run_all.sh
# reproducibility check
cp -r results/integrated/gene_models/work $SCRATCH/wpe_work
WPE_OUT=$SCRATCH/repK WPE_WORK=$SCRATCH/wpe_work bash workflow/11_integration/gene_models/run_all.sh --clean   # K = 1, 2
```

- **Two clean runs:** all 68 files identical, and 35 tests passed each time.
- **Production vs scratch:** they differ only in `checks/feature_tool_provenance.tsv`, which records the tool-cache path. Its module-08 md5 also changes whenever the other team edits module 08.
- **Round-1 outputs that changed** versus the production files at the start: family_member_table.tsv and its data dictionary, family_member_summary.tsv, old_tier1_fate.tsv (the TsM_000120000, TsM_000819700 and TsM_001089500 rows), WPE_REPORT.md and feature_tool_provenance.tsv. The nomenclature_* outputs did not change in my runs.
- **Production search:** untouched. The driver (PID 1132378) is still running. Everything ran at 1 thread with nice 10 and no GPU.

## 7. Failed, substituted or unverified

- **Evidence layer:** r2a_01–r2a_04 were not re-run. Their bundle files are unchanged; only r2a_05 was added and run.
- **Probable from tsol_hua / tsol_pun alone:** L007, L118, L134 and L065 are probable only because a tsol_hua or tsol_pun contig continues at 99.0–99.7 %. These are other isolates, so the continuation may be an allele or a close paralogue.
- **TsM_001033600:** the completion follows paralogue-level ESTs, so it is unresolved and not a protein prediction.
- **TsM_001089500:** the completed model (complete_protein) goes beyond what you asked.
- **5'-open models** are never completed.
- **TsM_000833000:** the soft clips at exon boundaries 1181 and 1735 to contig_04809:344 suggest an upstream (UTR or alternative) exon. This was not modelled.
- **assembly_discordance** flags 11 units (any tsol_mex alignment ≥ 200 bp overlapping the model). This is descriptive and may be noisy.
- **"possible" flags:** there is no partner search for them beyond the colinearity test.
- **Membership:** frozen membership files and other teams' files were not edited; requests only.
- **Exact strings:** the colinearity thresholds (98.5 % same-locus, 99 % colinear, ± 150 bp flank) are in `r2_definitions.tsv`.
- **Lead wording kept elsewhere:** your fragment wording "fragment: no signal-peptide / GPI call" is in `secretion_prediction_wording`, not in `secretion_prediction`, because of the renderer substring mapping described in section 4.
