# Referee report — Reviewer 1 (comparative genomics, gene-family evolution, phylogenetics)

Study: "The *Taenia solium* adhesome, rebuilt around genes and loci" (branch `redesign`; results brief
`results/integrated/SYNTHESIS.md`, modules 01–11). Round 1, pre-manuscript review.
Point-by-point actionable items: `points.tsv` in this directory (ids R1-01 … R1-39 are cited below).

## 1. Summary of the work

The authors replace a 2024 HSP-count analysis with a gene- and locus-level census of adhesion-type genes in
*T. solium*: Pfam/InterPro-defined families (22 adhesion families), topology prediction, a strict/permissive
"adhesome" (163/356 genes), comparison with 14 other gene sets, OrthoFinder-based phyletic classes and
host-similarity classes, a dedicated study of the taeniid oncosphere-antigen FnIII family ("OAF": profile +
reciprocal test, annotation-independent locus calling in 13 genomes, curated models, a 348-tip domain tree),
RNA-seq of 33 public runs, and a five-criterion candidate ranking. A genome-wide translated search of four
*T. solium* assemblies is pending.

The proposed headline is that the adhesome is modest and typical for a flatworm, that lectins and adhesion
GPCRs are depleted in all parasitic flatworms, and that the only lineage-specific innovation is the taeniid
oncosphere-antigen family, whose members are the only adhesion-type genes that are secreted/surface, without
host homologue, lineage-restricted and egg-expressed.

## 2. Overall assessment and recommendation

**Recommendation: major revision before writing (the work is salvageable and in several respects exemplary,
but two of the five planned supporting claims are not supported as worded, and the central family-level
claim needs an analysis that does not depend on the family definition).**

What is good and should be kept:

- The claim-by-claim dismantling of the 2024 draft (§5 of the brief) is honest and correct; HSP counts are
  rightly abandoned.
- `key_numbers.tsv` provenance, the cross-module audit, and the explicit "what the data do not allow" lists.
- The reciprocal test against a generic-FnIII background and the documented jackhmmer drift: this is the
  right instinct for a family built on a promiscuous fold.
- Split-gene artefact checks on CAFE calls (30/59 *T. solium*-branch "expansions" rejected) — rarely done.
- The "robust" phyletic class (older of orthogroup and DIAMOND calls).
- The same-isolate error floor for isolate variation (0.185 SNV/kb same isolate vs 0.06 between isolates):
  a decisive negative control, correctly interpreted.
- Spliced-read curation of TSOL18 and the sequence-validated annotation crosswalk.

What prevents acceptance of the headline as written:

1. The "taeniid-specific" status of the OAF depends on where the family boundary is drawn, and the boundary
   is drawn inconsistently (M1). 
2. "The only Taeniidae-specific expansion" is contradicted by the authors' own counts for the excluded
   oncA-like group, and "only" is true by construction of the family list (M2).
3. Every cross-species copy-number statement (Taenia > Echinococcus; *T. solium* "apparently smaller";
   "one TSOL18-type gene per *Taenia* species"; "TSOL18/TSOL16 are single loci") is either confounded by
   assembly/annotation or, in one case, wrong (M3, M4).
4. The phylogeny is over-parameterised and saturated and is asked to carry more than it can (M5).
5. The depletion claims lack polarity (no non-flatworm protostome outgroup) and rest on annotations only (M6).
6. The comparative statistics count species as replicates of what are single evolutionary events (M7).

## 3. What I verified, and what I found

All re-derivations were done from the repository tables with pandas (≤ 2 threads); nothing outside
`reviews/round1/reviewer1/` was written.

**Reproduced exactly** (from `tsol_adhesome_master.tsv`, `candidate_tiers.tsv`, `proteome_family_members.tsv`,
`antigen_family_counts_by_species.tsv`): permissive 356 / strict 163; strict classes 91/34/22/9/6/1; surface
candidates 217/131 (217 with curated models, 14 unknown); host classes 111/196/49/0; OAF members per gene set
34/31/45/51/67/28/15/23; 32/34 OAF without host hit; tiers 14/21/32; OAF rates 14.1–53.6 per 10k; oncA-like
1.9–51.2 per 10k; 240/294 members with ≥ 20-bit margin; 329 core-HMM hits → 294 members (35 rejected, all
with margin ≤ −5; no protein has a margin between −5 and +5).

**Discrepancies and new observations**

| # | Observation | Evidence |
|---|---|---|
| V1 | The membership rule in code is `best_core_bits > best_background_bits` (margin > 0), not "> 5 bits" as stated in the brief. It makes no difference today (no protein has a margin in (−5, +5]) but the text and code disagree. | `workflow/10_antigen_family/04b_family_members.py` line `d["family_member"] = …` |
| V2 | **A Tier-1 gene has no FnIII domain.** TsM_000308000 (58 aa; GenBank twin TSMEX_002970) is a "high-confidence" OAF member whose only similarity to the family is a 30-residue match (20/30 identical) to the C-terminal hydrophobic/GPI-signal tail of 45W proteins (OAF45W HMM positions 221–252; no OAF_FN3 domain hit at any threshold). It is an exon-1 + last-exon fragment model. | blastp vs `rbh_ref`; `all_proteomes.OAF.domtbl.tsv` |
| V3 | **The seed-defining criterion puts oncA in the family about as firmly as TSOL18.** In the all-vs-all phmmer graph used to define the 166-member seed component, the weakest link on the best path from *H. taeniaeformis* oncA (P22080) to the core is E = 1.1e-12; from TSOL18 (O96346) to the rest of the core it is E = 1.8e-14. At a threshold of 1e-15 TSOL18 and oncA both separate. The oncA path runs through a 499-aa *T. solium* "Oncosphere antigen A" entry (A0ACN2YQD6 ≙ TsM_000495600, architecture FN3-fn3-fn3-fn3-TM) that carries both an oncA-type region and an OAF-type FnIII unit. | `data/antigen_family/profiles/ava.tbl` |
| V4 | OrthoFinder does not respect the OAF/oncA-like boundary either: 4 canonical OAF members (TsM_000120000, TsM_000334200 — both Tier 1 —, TsM_000655300, TsM_001163500) sit in OG0000011 with 17 oncA-like genes, 13 *M. corti* and 2 *H. microstoma* genes. TsM_000120000/334200 are unmistakably EG95-type by sequence (…NFYVSKVGS…LSWN…TLYTVKAEVFG… + C-terminal hydrophobic tail). | `oaf_orthogroup_composition.tsv`, master table |
| V5 | **Leave-one-genus-out recall is high, except for the 18-kDa type.** Using only the EG95 HMM (Echinococcus seeds), 181/197 (92 %) of *Taenia* members are recovered at E ≤ 1e-5; using only *Taenia* HMMs, 37/38 *Echinococcus* members are recovered. But TSOL18 itself gets no hit at all from the EG95, Tso31 or oncB HMMs and only E = 0.002–0.006 from the 16-kDa and 45W HMMs; in *T. multiceps* 1/7 OAF18-labelled members is found by the EG95 HMM. | `all_proteomes.OAF.domtbl.tsv` |
| V6 | **The oncA-like group is itself strongly expanded in *Taenia*/*Hydatigera*.** Counts 18/49/40/64/19 (*T. solium*, *T. saginata*, *T. asiatica*, *T. multiceps*, *H. taeniaeformis*) vs 2/13 in *Echinococcus*, 3 in *M. corti*, 0 in *H. microstoma*: a 7- to 25-fold difference per 10k genes between *Taenia* (14.6–51.2) and *M. corti* (2.0). This is not mentioned as an expansion. | `antigen_family_counts_by_species.tsv` |
| V7 | **"One TSOL18-type gene per *Taenia* genome" is an artefact of duplicate collapsing.** *T. multiceps* has four annotated To18-type genes (Tm5G011555, Tm5G011745, Tm5G011752, Tm5G011755; each 245 bits to the Tm18 seed). Their FnIII units are identical, so three were removed before tree building (`phylogeny_tip_duplicates.tsv`) and the 18-kDa clade shows one *T. multiceps* tip. Audit item C27 and SUMMARY §5 draw the opposite conclusion from this. Module 10's own locus count (13 OAF18-type loci, 11 complete, at ≥ 100 bits) is closer to the truth. *T. asiatica* has two tips in the clade. | `proteome_family_members.tsv`, `phylogeny_tip_duplicates.tsv` |
| V8 | **The *T. solium* deficit and the *Taenia* > *Echinococcus* difference are genome-wide properties of large gene families, not properties of the OAF.** Across root orthogroups with ≥ 56 copies summed over the seven taeniids (86 orthogroups), *T. solium* holds 12–13 % of the copies, the other three *Taenia* 19–26 % each, *Echinococcus* 4–10 %. For the five OAF orthogroups the shares are *T. solium* 9.8 %, *T. saginata* 16 %, *T. asiatica* 17 %, *T. multiceps* 26 %, *E. multilocularis* 6.7 %, *E. granulosus* 9.8 %. In single-copy-sized orthogroups all seven are at 14 %. | `results/orthology/hog_counts.tsv` |
| V9 | *T. asiatica* and *T. multiceps* member lists contain exact-duplicate proteins (8/51 and 9/67 redundant); in *T. asiatica* several identical pairs lie on different small scaffolds (TASs01834/TASs02204; TASs00186/TASs00706; TASs00267/TASs00604), which is what uncollapsed haplotypes look like. The source paper reports 362 heterozygous sites/Mb for that worm. | proteome FASTA; Wang et al. 2016 |
| V10 | The genome-locus and protein counts are not nested even in the best assembly: *E. multilocularis* has 15 protein members but 12 genome loci; *E. granulosus* has 21 "EG95-type" loci (12 disrupted) where the chromosome-scale study of the same genome defines four Eg95 genes. | `family_copy_number.tsv`; Korhonen et al. 2022 |
| V11 | "*T. solium* is not an outlier among the Taeniidae (z = 0.55)": the z-score is computed against all 11 other flatworm sets, five of which are zero. Against the six other taeniids z = −0.27; within the genus *T. solium* is the lowest (27.5 vs 34–54 per 10k). | `comparative_stats_canonical.tsv` |
| V12 | Tree statistics: 348 sequences × 96 columns, 0 constant sites, 96 distinct patterns, 701 free parameters, total tree length 108 substitutions/site, log-likelihood s.e. 1,027, 54 near-zero terminal branches. "348 units plus 4 outgroup" in the text is 344 + 4 (and the outgroup is FN1 only, not FN1/TNC). 73 of the tips are *T. solium*, drawn from four assemblies. | `oaf_fn3_tree.iqtree`, treefile |
| V13 | One oncA-like protein (TsM_000958000) is not in the adhesome at all, so "18 oncA-like" (F2) and "17 oncA-like in the adhesome" (master table) differ silently. | master table vs `proteome_oncA_like.tsv` |
| V14 | 8 of the 34 OAF members have neither a signal peptide nor a TM segment (1 more is N-terminally incomplete) and 4 are < 110 aa; 2 of the 14 Tier-1 genes are probable pseudogenes, 1 is a contig-edge partial, 1 is the 58-aa fragment (V2). | master table, `candidate_tiers.tsv` |

## 4. Major concerns

### M1. The family boundary, and therefore "taeniid-specific", is not defined by one consistent criterion (R1-01 … R1-04, R1-20)

The seed set is the single-linkage phmmer component of the named antigens. That component contains oncA. The
oncA-like group is then removed with a *different* criterion (best hit to a core seed must outscore the best
hit to a generic-FnIII background drawn from human, pig, *S. mansoni*, *S. mediterranea*, *M. lignano*). Under
the first criterion oncA is linked at 1e-12 and TSOL18 at 2e-14 (V3): either both are in or both are
doubtful. Under the second criterion, the background contains no cestode protein, so a cestode FnIII gene
that has drifted from vertebrate FnIII domains scores "closer to the family" whenever it retains any
similarity to a taeniid seed; and all 112 labelled reference seeds are taeniid sequences, many from the very
species being searched (self-hits are excluded only when identifiers match, which they do not across UniProt
accessions and WBPS gene ids), so taeniid proteins are scored against conspecific sequences and everything
else across families. The reciprocal test is
also whole-protein, which the authors already flag (C14) and which V2 shows can admit a protein with no FnIII
domain.

The consequence is that "taeniid-restricted" is true for the operational set and unknown for the
evolutionary family. The data are equally compatible with (a) a de novo taeniid family and (b) a cestode-wide
family of small secreted FnIII proteins (to which oncA-like genes of *M. corti* belong) whose taeniid branches
evolve fast. The profile recall test I ran (V5) is reassuring for the 45W/EG95 types across the
*Taenia*–*Echinococcus* split, but that split is much shallower than Taeniidae–Hymenolepididae, and the
18-kDa type is already undetectable from the EG95 type *within* the family. A homologue in *Hymenolepis* that
had diverged as much as TSOL18 has from EG95 would not be found by any search used here.

What would break the circularity, in order of value for cost:

1. **Domain-level, family-agnostic clustering.** Extract every FnIII-like unit (Pfam fn3 at relaxed threshold,
   OAF_FN3, SMART/CDD FN3) from all cestode proteomes plus two outgroups; all-vs-all (phmmer or MMseqs2
   sensitive) → MCL at several inflations and a CLANS-type 2-D embedding. Ask whether the OAF units form a
   component that is (i) separate from oncA-like units and (ii) taeniid-only *at every granularity*. Report
   the granularity at which oncA-like and OAF merge. (2–4 h compute, ~1 day work.)
2. **Leave-one-clade-out profiles as a sensitivity calibration** (done in outline in V5; formalise it):
   recall of each named type by profiles built without it, plotted against pairwise divergence, with the
   Taeniidae–*Hymenolepis* divergence marked. This converts "not detected" into "detectable down to X %
   identity". (1 h.)
3. **Structure.** ESMFold/AlphaFold models of the ~350 OAF units, ~250 oncA-like units and ~500 generic
   FnIII units from cestodes and hosts; Foldseek all-vs-all and a structure-based tree (FoldTree). Distinctive
   features (strand count, the conserved Cys pair, C-terminal extension) either unite OAF with oncA-like or
   they do not. (GPU: < 2 h; ~2 days work.)
4. **Sequence-independent homology markers.** The family has a conserved modular exon structure (SP exon /
   one exon per FnIII unit / C-terminal exon; Gauci & Lightowlers 2003; Waterkeyn 1997). Tabulate intron
   positions and phases for OAF, oncA-like and generic FnIII genes. Check the flanking genes of the *T.
   multiceps* and *E. multilocularis* arrays in the chromosome-level *H. microstoma* genome: is there a
   diverged small FnIII gene at the syntenic position? (1–2 days work, minutes of compute.)
5. **Denser sampling just outside Taeniidae** (see M6).

Also required: make the rule domain-level (reciprocal test on the FnIII unit; require an OAF_FN3 hit and a
minimum length), add cestode non-OAF FnIII proteins (*H. microstoma*, *M. corti*) to the background, remove
same-genome UniProt entries from the reference for each query species, and state the margin actually enforced.

### M2. "The only Taeniidae-specific expansion is the OAF" is not supported as worded (R1-05, R1-06, R1-07)

Three separate problems.

- *By the authors' own table*, the oncA-like group is 7–25× more abundant in *Taenia* than in the non-taeniid
  cestodes (V6). The synthesis reports "FnIII outside the OAF: log2 0.84, unremarkable" — a sum that hides it.
- *By construction.* The OAF is the only family in `config/adhesion_families.tsv` that is defined by taxon;
  the other 21 are pan-metazoan Pfam domains, which cannot be lineage-specific at family level. "Only" is
  therefore a property of the list. The orthology layer already contains the fair test and it should be
  reported: among lineage-restricted, multi-copy orthogroups (64 flagged; e.g. OG0000080, OG0000084, OG0000050
  are taeniid-specific with 10/29/26/32-type profiles), which encode predicted secreted/surface proteins, and
  where does the OAF rank among them?
- *CAFE never tested the OAF* (families absent at the root are excluded), so no model-based expansion call
  exists for it; the claim rests on presence/absence plus counts that are confounded (M3).

A defensible statement is: "Among 22 pre-specified adhesion-domain families, the only one with members
restricted to Taeniidae is the oncosphere-antigen family as operationally defined; a related cestode-wide
FnIII group (oncA-like) is also much larger in *Taenia*."

### M3. Copy numbers are not comparable across these assemblies and no normalisation is attempted (R1-08 … R1-12)

The brief says copy number is "unresolved" for *T. solium* but still reports and interprets cross-species
differences ("larger in *Taenia* than in *Echinococcus*", "arrays are much larger in better assemblies",
"T. solium … should not be read as a contraction"). The attribution of the low *T. solium* count to
fragmentation is argued (contig edges; missing TSO45 cDNAs; TSOL16B) but not shown. Three observations
sharpen this:

- V8: the *T. solium* deficit (≈ half the copies of its congeners) and the *Echinococcus* deficit are the
  generic behaviour of large families in these gene sets. That supports a global assembly/annotation/genome-
  size explanation and removes any OAF-specific signal — in both directions.
- Assembly size: the WBPS *T. solium* assembly is 122 Mb, the *T. saginata*/*T. asiatica* assemblies 169/168
  Mb, *T. pisiformis* 211 Mb, *T. hydatigena* 308 Mb; a flow-cytometry C-value of 0.28 pg (≈ 270 Mb) is on
  record for *T. solium* (Aguilar-Díaz et al. 2006), and the long-read *E. granulosus* genome showed the
  short-read assemblies of that species to be one third too small, with the Eg95 genes in the repeat-rich
  part (Korhonen et al. 2022; Gauci et al. 2018 could not map any eg95 gene onto the draft assemblies).
  TSOL18 and TSOL16 sitting alone on 5–26 kb contigs is what a collapsed tandem array looks like.
- V7/V9/V10: the comparator counts are themselves soft (identical copies, possible haplotigs in *T. asiatica*,
  42–73 "disrupted" loci per *Taenia* genome that may be pseudogenes or indel errors, 21 vs 4 Eg95 genes).

Analyses that would resolve it:

1. **Read-depth copy number.** Map the public short reads of each sequenced worm to its own assembly; depth
   over each OAF locus (and oncA-like locus) relative to the median of single-copy BUSCO loci gives a
   per-locus copy estimate; summing gives a family dosage that is independent of assembly collapse. Do this
   first for *T. solium* (reads of PRJNA170813 and of the two Peruvian assemblies) — it directly answers
   whether TSOL18, TSOL16 and the TSO45 loci are collapsed. (~20–40 GB download, 4–8 h mapping on 24 cores per
   data set, 2 days work.)
2. **Assembly-free family dosage.** Translated search of raw reads (DIAMOND blastx) against a panel of OAF
   domains plus single-copy controls; ratio of read counts per aligned kb. Uniform across species, no
   assembly, no annotation. (2–4 h per species.)
3. **Background-normalised counts** (as in V8): report each family as a ratio to the species' share in
   size-matched orthogroups, and BUSCO-normalise the denominators (per complete BUSCO rather than per
   10,000 gene models; gene-model number varies from 9,896 to 49,013 for reasons unrelated to biology).
4. **One uniform locus caller for all species and all families** (see M8), with identical queries, identical
   thresholds, exact-duplicate and haplotig flags, and a benchmark against the four curated Eg95 genes.
5. Replace or supplement old assemblies where long-read ones exist (*T. pisiformis*, *T. hydatigena*,
   chromosome-scale *E. granulosus* is already in; check NCBI for any long-read *T. solium* submitted since
   2023 — I did not find one).

Until at least (1) is done, no sentence comparing OAF copy number between species, or asserting single-copy
status of TSOL18/TSOL16 in *T. solium*, should appear.

### M4. Statements that are wrong and should be corrected now (R1-13, R1-14, R1-15, R1-34)

- "Only one TSOL18-type gene per *Taenia* genome is supported" (antigen SUMMARY §5; audit C27; brief §4). See
  V7: identical paralogues were collapsed before the tree was built. The audit "resolves" an internal tension
  in the wrong direction.
- "TSOL18 and TSOL16(A) are conserved single loci" (antigen SUMMARY, "what the data support" 3). Not
  supportable from collapsed short-read contigs; two *tsol16* genes are published; *T. multiceps* has a To18
  array.
- "*T. solium* is not an outlier among the Taeniidae (z = 0.55)". Wrong reference group (V11).
- Tier 1 contains a protein with no FnIII domain (V2) and two probable pseudogenes; it cannot be presented as
  "14 candidates".

### M5. The phylogeny is asked to carry more than 96 columns can (R1-16 … R1-19, R1-21)

Facts in V12. With seven times more free parameters than alignment columns and a tree length of 108
substitutions per site, UFBoot/SH-aLRT values are not interpretable at face value; both are known to be
optimistic on short alignments, and 54 zero-length terminals mean that near-identical paralogues dominate the
"supported node" count (188). The human FN1 outgroup is too distant to root anything. *T. solium* tips come
from four assemblies, so within-species "clades" are partly the same locus four times (the authors note
this for one clade; it applies generally).

What I would accept from the current tree: the existence of an 18-kDa clade, a 16-kDa clade, a two-domain
45W/Tso31 clade with d1 and d2 as reciprocally nested groups, and an EG95-containing clade that includes
*Taenia* units. What I would not accept: any ordering of the deep duplications; "the EG95 type was present in
the common ancestor of *Taenia* and *Echinococcus*" as a dated statement without reconciliation; "the species
then expanded the type independently" (gene conversion within tandem arrays produces the same picture);
copy-number inferences from tip counts.

A specialist would expect:

1. One representative per locus per species (one *T. solium* assembly; cluster units at ~98 %), and a record
   of how many loci each tip represents.
2. Alignment sensitivity: at least two aligners (MAFFT L-INS-i, a structure-aware one — e.g. PROMALS3D or
   Foldmason on predicted structures) and two trimming regimes; report which clades survive all four.
3. Support by Felsenstein bootstrap with transfer-bootstrap expectation, plus a posterior-mean site-
   heterogeneous model (C20/C60+R) since compositional heterogeneity is likely in a 96-column secreted domain.
4. **Separate trees per architecture unit** (SP exon is too short; but the d1 and d2 units of two-domain
   members can be analysed separately, and whole-protein trees *within* each supported clade give 130–250
   columns instead of 96).
5. **Gene-tree/species-tree reconciliation** (GeneRax or ALE on the clade-level trees) to place duplications
   on the species tree, instead of reading them off tip colours.
6. **Synteny of the arrays.** The chromosome-level *T. multiceps*, *E. granulosus*, *E. multilocularis* (and
   now *T. pisiformis*) genomes allow a figure of the arrays with flanking single-copy anchors. Positional
   orthology of the 45W/Tso31 array, the 18-kDa and 16-kDa loci and the EG95 loci across genera would be
   the strongest evidence in the paper and does not depend on the 96 columns.
7. **Selection tests on reliable subsets**, after recombination/gene-conversion screening (GARD): site models
   (FUBAR/MEME, codeml M7/M8) on the 18-kDa and 16-kDa orthologue sets extended with *T. ovis*, *T. pisiformis*,
   *T. hydatigena*, *T. crassiceps*, *T. multiceps* sequences (8–10 taxa × 130 codons: low power, say so), and
   branch-site tests after the d1/d2 duplication. Compare family dN/dS with the genome-wide distribution for
   *T. saginata*–*T. solium* single-copy orthologues. Note that the published claim of positive selection on
   EG95 (Haag et al. 2009) was later attributed to chimeric PCR products of Eg95-1/Eg95-4 (Korhonen et al.
   2022); paralogue mixing is the specific hazard here.

Nomenclature: "OAF18/16/45W/31/95/htB" are new labels for seed groups at ≥ 50 % identity; 132 of 344 tips
carry the "OAF95" label while the EG95 clade has 26. Tso31 is a separate "prototype group" although the tree
places it inside the 45W radiation. The literature already uses "45W, 16K and 18K families" (Lightowlers et
al. 2003) and "*Taenia* adhesion family, TAF" (González et al. 2007). Define subfamilies as supported clades,
build clade HMMs from clade members, use the existing names, and drop HMM-label colours from the figure.

### M6. Species sampling: no polarity for losses, one genome per non-taeniid cestode family, an unsuitable free-living pair (R1-22 … R1-25)

- **Losses.** F3 compares parasitic flatworms with *S. mediterranea*, *M. lignano* and two vertebrates. With
  no non-flatworm protostome, "depleted in parasites" cannot be distinguished from "expanded in planarians"
  or "expanded in vertebrates" (C-type lectins and adhesion GPCRs are both famously expanded in
  vertebrates). Add 2–3 lophotrochozoan outgroups (*Crassostrea gigas*, *Lottia gigantea*, *Capitella teleta*)
  and map gains/losses by Dollo or ML ancestral-state reconstruction. Neodermata is one origin of parasitism,
  so "parasitic-flatworm-wide" is one event on one branch; say so. Add a monogenean (*Gyrodactylus salaris*)
  and a second trematode (*Fasciola hepatica* or *Clonorchis sinensis*) to place the losses on the
  Neodermata stem rather than within it. Previous work already reports reduced GPCR and core-gene complements
  in Neodermata (Hahn et al. 2014; Tsai et al. 2013; IHGC 2019); position F3 as confirmation with family-
  level resolution.
- **"Taeniid-specific".** The non-taeniid cestodes are one hymenolepidid and *M. corti*. Draft or better
  genomes exist for *Dipylidium caninum* (GCA_017562135.1), *Hymenolepis diminuta* and *H. nana*,
  *Anoplocephala perfoliata* (chromosome-scale, 2026 — check data release), and several diphyllobothriideans
  (*Spirometra*, *Dibothriocephalus*, *Schistocephalus*). Within Taeniidae add *T. pisiformis*, *T. hydatigena*,
  *T. crassiceps* if available, and an *Echinococcus* outside the *granulosus*/*multilocularis* pair. This is
  the cheapest way to narrow where the family (and the oncA-like group) arose.
- ***M. lignano*.** The gene set is treated as "redundant annotation". Published karyotype and genome work
  describes a recent whole-genome duplication in this species, so much of the 79 % BUSCO duplication is
  biological. Either collapse it explicitly (cluster at 95 % and keep one) and say so, or drop it; but do not
  keep it in OrthoFinder while excluding it from CAFE and from half the contrasts. A second planarian
  (*Dugesia japonica*) would be a better free-living replicate.
- **Completeness.** metazoa_odb12 completeness of 56–76 % in taeniids is partly true gene loss, so BUSCO
  cannot be the completeness yardstick between flatworms. Use a flatworm core set (orthogroups single-copy in
  ≥ 90 % of the flatworm proteomes) and report missing/fragmented/duplicated fractions against it; use the
  fragmented fraction as a covariate (it is 19–23 % for *T. multiceps* and *H. taeniaeformis*, 9–12 % for
  *Echinococcus*).

### M7. Comparative statistics: species are not replicates (R1-26, R1-27)

Seven taeniids against five other flatworms cannot yield p < 0.0025 by Mann–Whitney even with complete
separation, and after BH across ~25 families the best achievable q is ≈ 0.05; the test is uninformative by
design. More importantly, a family present in all taeniids and absent elsewhere is one gain on one branch.
Cliff's δ = 1.0 describes that event seven times. The authors label the tests "exploratory", but the z-scores,
δ and q-values are still in the tables and the brief.

Recommendation: remove MWU p/q and z-scores from the paper. Report (i) counts and ranges, (ii) gains/losses
mapped on the species tree (Dollo parsimony or `Count`/GLOOME for presence/absence; CAFE5 with an error model
for size, on the orthogroups where it applies, with the lineage-specific families handled by a separate
birth-only model or simply described), and (iii) if a test is wanted, phylogenetic regression (phylolm /
phyloglm Poisson on the dated species tree) of family size on lifestyle with completeness as covariate. With
~20–25 species after M6 this is feasible (minutes of compute) and will, correctly, give wide intervals.

### M8. Pending genome-wide search: design review (R1-28 … R1-32)

The engineering (two-pass cap handling, resumability, restart guard for tandem copies, synthetic truth set)
is careful. My concerns are about what the result can be used for.

1. **It is not applied across species.** Only the four *T. solium* assemblies are searched, so the planned
   locus counts cannot normalise any cross-species statement; every cross-species family count (F1, F3) stays
   annotation-based, and the only annotation-independent cross-species counts are the OAF ones from a
   different method (miniprot + six-frame HMM). Either run the same search on a minimal comparator panel
   (*T. saginata*, *T. multiceps*, *E. multilocularis*, *H. microstoma*, *S. mansoni*, *S. mediterranea*:
   ~13 h each on this machine, ~3–4 days) or, cheaper and more specific, build a clustered query panel from
   the union of adhesome proteins of all species and run miniprot uniformly on all 13+ genomes (1–2 h per
   genome), counting loci with one rule. The depletion claims (few C-type lectins, one adhesion GPCR) are
   exactly the kind that an annotation-independent check should confirm, because multi-exon, lowly expressed
   receptors are what draft annotations miss.
2. **Cross-assembly presence/absence** must have three states — present, absent with contiguous flanking
   alignment across the site, and not assessable (flank at a contig end or unaligned). With N50 of 40–166 kb
   most "absences" will be the third kind. Without this the comparison will re-create the 2024 "between-
   isolate differences" problem at locus level.
3. **Novel loci need a repeat filter and independent support.** Translated searches against a 0.44 M-protein
   library light up TE-captured domain fragments and decayed paralogues; the `repeat_like` heuristic was
   motivated by one case. Annotate repeats de novo (RepeatModeler2 + RepeatMasker; a few hours per genome),
   flag loci by repeat overlap and by copy number of their own nucleotide sequence, and require an intact ORF
   over the domain or RNA-seq support before calling anything a novel adhesion locus.
4. **Benchmarks to report with the result:** recall of the 356 annotated adhesome genes and of the 52
   module-10 OAF loci by the generic pipeline, per family; concordance of locus family with Pfam on the
   translated locus; number of loci per annotated gene (split) and genes per locus (merge) per family.
5. **Family assignment by top-10 vote** on a 50 %-clustered library will follow the most promiscuous domain
   in multi-domain hits (Ig/FnIII/EGF). Assign family from domains on the translated locus (`locus_domains.py`
   exists) and keep the vote as a secondary label. Note also that loci start at the first ≥ 30-codon ORF hit,
   so short signal-peptide exons (the first exon of every OAF gene) are systematically missed and topology
   cannot be inferred from loci.

### M9. Candidate tiers and the strict set are built so that only the OAF can qualify (R1-33, R1-34)

C1 admits OAF members by name ("canonical antigen-family membership" is a high-confidence family and
"oncosphere-antigen family" is a strict architecture class) while the architecturally equivalent non-OAF
proteins ("secreted_with_adhesion_module", 44 genes, including the three cestode-specific secreted FnIII
genes in Tier 2) are excluded from strict by rule. C3 and C4 are close to a definition of the OAF. The brief
concedes that Tier 1 is "the OAF members with the best support", but supporting claim 5 still reads as a
result. Present the ranking as a description; put the non-OAF secreted FnIII genes and the oncA-like genes
with secretion signals in the same table; clean Tier 1 (V2, V14); and show the ranking when OAF members are
admitted to C1 only by the same architecture rule as everything else.

### M10. Host similarity and mimicry (R1-35, R1-36)

"No adhesion gene is a near-copy of a host protein" (≥ 60 % identity over ≥ 70 % of both) is the expected
result for any gene family at > 550 Myr divergence and tests nothing about mimicry; near-copies would
indicate contamination or horizontal transfer. "No detectable host homologue" for the OAF is a statement
about sequence: these are FnIII-fold proteins and the hosts have hundreds. Say "no detectable sequence
similarity beyond the FnIII fold", and back it with the structure comparison in M1.3. The class is length-
sensitive (median 205 aa for "none" vs 866 aa for "remote"); show the E-value/length relationship or use
bit-score per residue.

The shared-peptide heuristic is calibrated against shuffled proteins, which only shows that homologous
proteins share peptides. The informative null is phylogenetic: do *T. solium* proteins share more or longer
identical peptides with human/pig than (i) their *S. mediterranea* or *S. mansoni* orthologues do, and (ii)
than they share with non-host vertebrates (chicken, zebrafish)? Both controls are an hour of DIAMOND and
k-mer counting. Without them the 39 "beyond-null" genes (collagen Gly-X-Y) should be dropped from the paper.

## 5. Minor concerns

- **Family list (R1-37).** The 22 families omit groups that a flatworm adhesion census would be expected to
  cover or explicitly exclude: tetraspanins (expanded in tapeworms, 30–36 copies, and tegument vaccine
  antigens; Tsai et al. 2013), innexins and septate-junction components (the invertebrate counterparts of the
  claudin row, whose near-absence is otherwise uninterpretable), laminin G, fasciclin (FAS1), SEA/mucin-type
  proteins, discoidin, LRR adhesion proteins, teneurins, dystroglycan. State the inclusion principle and add
  at least tetraspanins and innexins, or the "depleted claudin" call will be misread.
- **Architecture classes.** 91 of 356 permissive genes are "uncertain" and 79 of those are "no SP, no TM,
  no intracellular evidence", i.e. probably truncated models. Report strict counts with these resolved
  against the GenBank re-annotation and RNA-seq where possible, or give the range.
- **Per-10k normalisation.** See M3.3. Give at least one alternative denominator in the main table.
- **OrthoFinder.** Root orthogroups split and lump FnIII families (V4). For the OAF, oncA-like and other
  multi-domain families use the hierarchical orthogroups at the Cestoda/Taeniidae nodes and state which
  level each number comes from.
- **Independent replication of the phyletic classes.** 645 "robust *T. solium*-specific" genes have a median
  length of 77 aa. Filter by expression or by conservation in the other three assemblies before any are
  discussed.
- **Isolate variation.** The conclusion (not resolvable) is correct. Reads would resolve it: variant calling
  from the public WGS reads of the Mexican and Peruvian worms against one reference, restricted to regions
  with normal depth, gives real SNV and heterozygosity estimates at single-copy antigen loci (TSOL18, TSOL16
  if depth is normal). Same data as M3.1.
- **Adhesive function (R1-38).** The brief states that adhesive function of OAF proteins "is not shown". For
  the 18-kDa type there is experimental literature: HP6-Tsag (Bonay et al. 2002) and TSOL18/HP6-Tsol
  (Parkhouse et al. 2008, already cited in module 10 for its sequence) were reported to act as adhesion
  molecules in cell-adhesion assays, and the family has been called the "*Taenia* adhesion family". Cite and
  weigh this; it is the only direct link between the family and the word "adhesome".
- **Text/code mismatches (R1-39)**: V1, V11, V12, V13; C06 (docstring).
- **E-values per proteome.** hmmsearch E-values depend on proteome size (9,896–49,013 targets ≈ 2.3 bits);
  use bit-score thresholds or a fixed `-Z`.
- **Figure 3** should show the arrays with synteny anchors (M5.6) rather than tip counts; Figure 2 needs
  the oncA-like row and a completeness/fragmentation strip based on the flatworm core set.

## 6. Novelty against the literature

**Known before this study**

- The host-protective oncosphere antigens form related gene families (45W, 16K, 18K, EG95) of small secreted
  proteins with one or two FnIII domains, conserved exon structure, GPI/hydrophobic C-termini in the 45W/EG95
  types, multi-gene families with pseudogenes, and alternative splicing in TSO45 (Waterkeyn et al. 1995, 1997;
  Chow et al. 2001; Gauci et al. 2001; Gauci & Lightowlers 2003; Lightowlers et al. 2003, Int J Parasitol
  33:1207; González et al. 2007; Gauci & Lightowlers 2013, Bioengineered 4:168).
- Draft genome assemblies misrepresent these families (Gauci et al. 2018, Parasitology 145:807,
  doi:10.1017/S0031182017001767); the chromosome-scale *E. granulosus* genome defines four Eg95 genes in
  repeat-rich regions and shows EG95 to be conserved across 47 isolates (Korhonen et al. 2022, Commun Biol
  5:199, https://pmc.ncbi.nlm.nih.gov/articles/PMC8894454/).
- Tapeworm genomes show losses of conserved gene families, expansions of HSP70, tetraspanins, GP50 and
  "species-specific antigens", and novel domains on cadherin ectodomains (Tsai et al. 2013, Nature 496:57,
  https://pubmed.ncbi.nlm.nih.gov/23485966/). *T. saginata*/*T. asiatica* genomes report duplication-driven
  expansion of gp50 and "Taeniidae antigen" families (Wang et al. 2016, Nat Commun 7:12845,
  https://pmc.ncbi.nlm.nih.gov/articles/PMC5036155). Reduced core and GPCR complements across Neodermata
  (Hahn et al. 2014; IHGC 2019, Nat Genet 51:163).
- TSOL18 is oncosphere-specific and invariant among isolates (González et al. 2011);
  Tso31 is invariant in Peruvian worms (Vargas-Calla et al. 2019); 18-kDa proteins have reported adhesive
  activity (Bonay et al. 2002; Parkhouse et al. 2008).

**Confirmatory here**: existence and architecture of the families; TSOL18 conservation and egg expression;
taeniid restriction of the named antigens; general gene loss in parasitic flatworms; absence of host-like
adhesion genes.

**Potentially new** (none of the genome papers I could read treats the family as a whole — the Tsai and Wang
main texts do not analyse the oncosphere antigens; I could not read the *T. hydatigena*, *T. pisiformis* or
*A. perfoliata* full texts, see §8):

1. A pan-taeniid, genome-level census of the family with an explicit specificity criterion, showing that most
   members are uncharacterised paralogues outside the named 18K/16K/45W/EG95 groups.
2. The separation (or not — M1) of a cestode-wide oncA-like FnIII group from the vaccine-antigen family.
3. The two-domain 45W/Tso31 architecture arising once, before the divergence of the sampled *Taenia* species,
   and Tso31 as a member of the 45W radiation.
4. Documented mis-annotation of TSOL18, Tso31 and TSO45 in both public *T. solium* annotations, with a
   corrected, RNA-supported gene set — a concrete community resource.
5. A domain-defined, gene-level adhesome for a cestode with family-level comparison across flatworms (I found
   no cestode "adhesome" or matrisome paper; the nearest are planarian ECM studies and the general genome
   papers).

**What would make the contribution clearly new** rather than a careful re-description: (a) the family placed
in evolutionary context by criteria that do not depend on the taeniid seeds (structure, intron phase, synteny,
denser sampling) — i.e. an answer to "where did the vaccine antigens come from?"; (b) read-depth-based copy
numbers, which no published taeniid genome paper provides for this family and which Gauci et al. 2018
explicitly identified as the gap; (c) array synteny across *Taenia*, *Hydatigera* and *Echinococcus* with dated
duplications; (d) a selection analysis that is robust to paralogue mixing. Items (a)–(c) are achievable with
public data and this machine in roughly two to three weeks of work.

## 7. Verdict on the planned claims

| Claim | Verdict |
|---|---|
| Headline: modest, typical flatworm adhesome; "the one lineage-specific innovation is the taeniid OAF" | First half: accept. Second half: **accept only if** M1 (family-agnostic and structure/synteny evidence) and M2 (oncA-like, list-by-construction) are addressed; otherwise reword to "the only taeniid-restricted family among those examined". |
| 1. Adhesome not expanded in Taeniidae | **Accept** as a descriptive statement (annotation-based, < 2-fold differences not interpreted). Stronger with BUSCO-/background-normalised counts and a uniform locus count. |
| 2. OAF is the only Taeniidae-specific expansion; absent from non-taeniids; oncA-like separate | Presence in all taeniids / not detected elsewhere *as defined*: **accept with the sensitivity calibration**. "Only … expansion": **reject as worded** (M2). Copy-number comparisons: **reject until read depth** (M3). |
| 3. Lectins and adhesion GPCRs depleted, shared with other parasitic flatworms | "Not abundant" (vs the 2024 draft): **accept**. "Depleted … parasitic-flatworm-wide": **accept if** protostome outgroups and at least one annotation-independent check are added (M6, M8.1). |
| 4. No host near-copy; parasite-specific adhesion genes are the OAF (+ oncA-like) | First half: true but uninformative — **accept, de-emphasise**. Second half: partly circular — **accept reworded**; enrichment result without the OAF (OR 1.4, p = 0.35) is the honest finding and should lead. |
| 5. Prioritisation returns only OAF members (Tier 1 = 14) | **Reject as a finding** (M9); acceptable as a transparent description after Tier 1 is cleaned (V2, V14). |
| Module 10: one TSOL18-/TSOL16-type orthologue per *Taenia* species; single loci in *T. solium* | **Reject** (V7, M3, M4). |
| Module 10: d1/d2 duplication predates *Taenia* divergence; Tso31 within 45W radiation | **Accept** as "consistent with", pending M5.1–M5.3. |
| Module 10: EG95 type present in the *Taenia*–*Echinococcus* ancestor | **Accept if** confirmed by reconciliation and synteny (M5.5–M5.6); drop the "OAF95" label for non-clade members. |
| *T. solium* low count reflects assembly, not contraction | Plausible and supported by V8; **shown only when** read depth is in (M3.1). |
| Isolate variation not resolvable from assemblies | **Accept.** |

## 8. What I could not verify

- Full texts of the *T. hydatigena* (Commun Biol 2021), *T. pisiformis* (2022) and *A. perfoliata* (BMC
  Genomics 2026) genome papers and the supplementary tables of Tsai et al. 2013 and Wang et al. 2016 were not
  readable from here (publisher redirects/captcha); my statement that none analyses the oncosphere-antigen
  family as a whole rests on abstracts and the main text of the latter two.
- Bonay et al. 2002 and Parkhouse et al. 2008 were confirmed at title/abstract level only; the adhesion-assay
  details were not read.
- The *T. solium* C-value (0.28 pg) is taken from the Animal Genome Size Database record of Aguilar-Díaz et al.
  2006; the record does not state the standard used, and I did not read the paper.
- The *M. lignano* whole-genome duplication is from my recollection of the karyotype literature; verify before
  citing.
- Whether the public read sets for each assembly are complete and from single worms (needed for M3.1) — not
  checked.
- I did not re-run OrthoFinder, CAFE, IQ-TREE, the miniprot locus calling or any RNA-seq step; I did not
  inspect `data/search/`. The tree was inspected from the deposited files only.
- V8 uses root orthogroups as deposited; it is a first-pass control, not a finished analysis (it should be
  repeated at the Taeniidae-level hierarchical orthogroups and with TE-derived orthogroups flagged).

## 9. Prioritised analyses

1. Read-depth copy number for *T. solium* OAF and oncA-like loci (then the comparators) — M3.1. Decides
   every copy-number sentence.
2. Domain-level family definition + family-agnostic FnIII clustering + leave-one-clade-out calibration —
   M1.1–M1.2. Decides "taeniid-specific".
3. Correct the wrong statements (M4) and clean Tier 1.
4. Array synteny across chromosome-level taeniid genomes and the *H. microstoma* syntenic check — M5.6, M1.4.
5. Structure-based comparison of OAF, oncA-like and generic FnIII units — M1.3.
6. Extended species set (non-taeniid cyclophyllideans, extra *Taenia*, monogenean, second trematode,
   lophotrochozoan outgroups) and re-run of Pfam + OrthoFinder; gains/losses on the tree instead of MWU —
   M6, M7.
7. Uniform annotation-independent locus counts across species for the families behind F1–F3 — M8.1.
8. Re-do the phylogeny on a de-replicated unit set with alternative alignments and TBE support; reconcile —
   M5.1–M5.5.
9. Selection tests on the 18-kDa, 16-kDa and d1/d2 sets after GARD — M5.7.
10. Mimicry controls (non-host vertebrates; free-living orthologues) or removal of the heuristic — M10.
