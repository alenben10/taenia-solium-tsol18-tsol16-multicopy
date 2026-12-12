# Module 10, revision round 1: recall calibration and absence outside Taeniidae (WP-A, agent A2)

Referee points: R1-03 (recall calibration, detection limit), R2-22 / R1-23 (extra cyclophyllidean genomes),
R1-12 (round-1 part: T. pisiformis / T. hydatigena / T. crassiceps genomes, long-read T. solium check).
Scripts 30-39 are new; scripts 01-15 and 20-29 are not edited. Phase 1/2a (30-37b, 39b) produced raw candidate
tables; phase 2b (31b, 31c, 33b, 34b, 36 re-run, 38b; section "Phase 2b") makes the final calls on the new genomes
with the frozen domain-level classifier (22_classify_units.py, unmodified) and re-calibrates recall under it.

## Re-run (repository root, env `adhesome`; all steps idempotent; cached searches are re-used)

```bash
source "$(conda info --base)/etc/profile.d/conda.sh" && conda activate adhesome
W=workflow/10_antigen_family; G=data/antigen_family/genomes_r1
nice -n 10 $W/30_fetch_genomes_r1.sh                       # downloads + md5 + manifest            (~3 min; network)
nice -n 10 $W/38_tsol_longread_check.sh                    # NCBI Assembly/SRA + ENA query         (<1 min; network)
nice -n 10 python3 -I $W/32_recall_leave_out.py            # LOTO/LOGO profiles, proteome-level recall, identities (~25 min, 1 thread)
nice -n 10 python3 -I $W/33_recall_genome_logo.py 1        # LOGO genome level + annotated-member genome recall (~5 min)
nice -n 10 python3 -I $W/34_simulate_divergence.py         # simulated divergence                  (~1 min)
nice -n 10 python3 -I $W/35_divergence_reference.py        # genome-wide + orthologue/paralogue family distances (first run ~35 min: SCO alignments,
                                                           #   all-vs-all phmmer of the orthologue pool, T. crassiceps RBH blastp; cached re-run 20 s)
nice -n 10 python3 -I $W/36_detection_limit.py             # detection limits + Fig. F             (~2 min; cached 20 s)
nice -n 10 $W/31_genome_search_r1.sh 1 data/antigen_family/genome_search_r1 \
   emul=data/antigen_family/genomes/emul.fa tsag=data/antigen_family/genomes/tsag.fa \
   dcan=$G/dcan/dcan.fa mexp=$G/mexp/mexp.fa \
   hdim=$G/hdim/hdim.fa=$G/hdim/GCA_056153285.1_UGA_HD_1.0_protein.faa.gz \
   hnan=$G/hnan/hnan.fa=$G/hnan/hymenolepis_nana.PRJEB508.WBPS19.protein.fa.gz \
   tcra=$G/tcra/tcra.fa=$G/tcra/GCA_023375655.1_TcrWFU_protein.faa.gz \
   tpis=$G/tpis/tpis.fa thyd=$G/thyd/thyd.fa \
   hdim_wbps=-=$G/hdim_wbps/hymenolepis_diminuta.PRJEB30942.WBPS19.protein.fa.gz   # 24-86 s per genome at 1 thread
nice -n 10 python3 -I $W/37_extra_species_raw.py           # raw tables, summary, read-out, contamination screen (~4 min; cached 30 s)
nice -n 10 python3 -I $W/37b_nontaeniid_bridging.py        # M. corti candidate family: group HMMs, bridging, reciprocal ranks, hhalign, nulls (~4 min)
nice -n 10 python3 -I $W/39b_blast_presence_rethreshold.py # R3-06 hand-over: module-09 DIAMOND presence re-thresholded (<10 s)
nice -n 10 python3 -I $W/31b_phase2b_inputs.py             # classifier input FASTAs (genome candidates, proteomes)
# phase 2b - frozen rule (22_classify_units.py unmodified, --cpu 1 = 2 HMMER threads / 1 MMseqs2 thread):
nice -n 10 python3 -I $W/31c_extra_species_calls.py --cpu 1   # final calls, extra species: proteomes + loci (~15 min)
nice -n 10 python3 -I $W/34b_frozen_rule_recall.py --cpu 1    # frozen-rule verification, simulation, LOTO/LOGO, false positives (~10 min)
nice -n 10 python3 -I $W/33b_members_without_locus.py --cpu 1 # union members without a locus + supplementary loci (~3 min)
nice -n 10 python3 -I $W/36_detection_limit.py               # re-run: merges the frozen-rule rows, Fig. F
nice -n 10 python3 -I $W/38b_absence_statement.py            # one row per species for the absence statement
```
Order constraints: 33, 34, 36 need 32 (models, targets); 35 needs 32 and 31 (genome copies of T. pisiformis /
T. hydatigena / T. crassiceps); 36 needs 33-35; 37 needs 31 and 32 (`targets/refU.fa`); 37b needs 32 and 37;
31b needs 31, 37 and 37b (D. caninum contaminant contig list); 31c needs 31, 31b, 37b and the frozen rule
(data/antigen_family/r1/ of scripts 20-24); 34b needs 32 (refU), 34 (simulation model), 35 (expected distances);
36 needs 34b; 38b needs 31c, 34b and the teammate's final tables (family_counts_by_species_r1.tsv,
locus_membership_r1.tsv, nontaeniid_OAF_like_candidates.tsv).
`39_r1_common.py` is the shared helper (imported by path). Runtimes measured on the shared host (load 15-25 on
24 cores), 1 thread (hmmsearch `--cpu 0`, MAFFT `--thread 1`, miniprot/minimap2 `-t 1`, seqkit `-j 1`).

Member lists: the calibration uses the round-0 member lists (`data/antigen_family/round0_snapshot/
results_antigen_family/proteome_family_members.tsv`, `proteome_oncA_like.tsv`, `family_loci.tsv`; identical
to the inputs used, verified: 519/519 proteins). The round-1 rule (A1, 25_apply_rule.py) replaced
`results/antigen_family/proteome_*.tsv` during this work. To recompute recall for another membership:
`OAF_MEMBERS=<members.tsv> OAF_ONCA_LIKE=<oncA.tsv> OAF_LOCI=<loci.tsv> python3 -I $W/32_... ; 33_... ; 36_...`
(type of a member = subfamily of its best core seed, or `full_hmm_best` in the round-1 schema). All per-target
tables keep gene / protein / locus ids, so recall can also be recomputed by joining.

## Versions, settings, seeds
HMMER 3.4 (hmmsearch, phmmer, hmmbuild, Easel 0.49 esl-translate/esl-sfetch), MAFFT 7.526 (L-INS-i:
`--localpair --maxiterate 1000`), miniprot 0.18-r281, BLAST+ 2.17.0, seqkit 2.14.0, NCBI datasets 18.42.0,
minimap2 2.28-r1209 and EMBOSS 6.6 sigcleave (env adhesome-antigen), HH-suite 3.3.0 hhalign (installed into env
adhesome-antigen on 2026-12-12 with `conda install -n adhesome-antigen -c conda-forge -c bioconda --freeze-installed
hhsuite`; the dry run showed hhsuite as the only package added), Python 3.11, pandas 3.1.2, numpy 2.4.6, scipy 1.17.1,
biopython 1.88, matplotlib 3.11.2. LG matrix: PAML 4.10.7 `dat/lg.dat` of env adhesome-antigen
(md5 1079676711e2e9b287e138ef3c49a7f4).

* **Fixed Z.** Every hmmsearch/phmmer uses `-Z 12000 --domZ 12000` (the median taeniid proteome has 12,356
  proteins), so "E <= 1e-5" approximates the production rule on a taeniid proteome and E-values are comparable
  between proteomes, six-frame ORF sets and calibration sets. For six-frame searches (3.6-10.6 M ORFs) these
  E-values are therefore NOT corrected for the number of ORFs; bit scores are the primary quantity everywhere.
  blastp: `-dbsize 4000000`, E <= 10 (blastp bits are not on the HMMER scale; 39 % of generic units reach 20
  blastp bits, so blastp rows are informative only as best-hit comparisons).
* **Bit grid**: 10, 15, 20, 25, 30, 40, 50 (domain bits unless stated); production-rule analogue = best
  per-type HMM full-sequence E <= 1e-5 (Z = 12000) AND best phmmer hit among training family seeds > best
  generic-FnIII background hit (phmmer for all candidates; production used blastp first, phmmer for ambiguous
  cases - a slightly more sensitive variant).
* **Seeds**: simulation and bootstrap `numpy.random.default_rng(20261211)`; MAFFT/hmmbuild deterministic.
* **Simulation model**: LG + discrete gamma (alpha 1, 4 categories) for simulation and for ML distances; indel
  events Poisson rate 0.03 per site per unit t, geometric length mean 2; t = 0-3 substitutions/site
  (15 values: 0-3 plus 3.5, 4, 5); 5 replicates per unit, 3 per protein.

## What was done

### 1a/1b/1c Leave-one-type-out (LOTO) and leave-one-genus-out (LOGO), 32 + 33
* Scenarios: LOTO 18K (OAF18), 16K (OAF16), 45W_Tso31 (OAF45W + OAF31), EG95 (OAF95), oncB (OAFhtB), oncA
  (OAFhtA); LOGO Taenia / Echinococcus / Hydatigera (seed organism column).
* For each scenario: unit model `FN3__<scenario>` rebuilt from the OAF_FN3.domains.fa units of the remaining
  seeds (MAFFT L-INS-i + hmmbuild, as 03). Per-type full-length HMMs: no type mixes genera in the present seed
  set, so every per-type HMM is either unchanged (production file used) or removed (code rebuilds if a
  seed set changes). Unit counts: LOTO 130/137/67/84/137/135 units; LOGO 58 (Taenia), 84 (Echinococcus), 134
  (Hydatigera) of 138.
* Targets: 112 labelled UniProt seeds, their 138 units, 519 round-0 proteome members (294 core + 225
  oncA-like) and their 839 units (production OAF_FN3 envelopes >= 5 bits + non-overlapping Pfam fn3, +-5 aa),
  plus 2,194 generic FnIII units (Pfam fn3, i-E < 1, of the 457 background proteins of human, pig,
  S. mansoni, S. mediterranea, M. lignano) scored under every scenario as the specificity reference.
* Nearest training sequence: semi-global BLOSUM62 alignment (gap -11/-1, free end gaps); top 5 by score,
  highest identity with >= 50 % coverage of the shorter sequence; identity over aligned columns, p, Poisson
  and LG+G4 ML distance.
* Genome level (33): miniprot with the 145 / 430 / 476 queries NOT from the held-out genus (of 524) on the
  existing production indexes, six-frame ORFs + hmmsearch with the LOGO profiles; known loci =
  family_loci.tsv (round 0); recovery = overlap on the same contig/strand.
* Genome approach vs annotated members (33): each round-0 member protein is self-aligned to its own genome
  (miniprot, identity >= 0.95, coverage >= 0.8) and checked against the production outputs.

### 1d Simulated divergence, 34
138 seed units, 110 per-type HMM seed proteins and 60 human generic FnIII units (Pfam fn3, positive control)
evolved and searched with the production models and (units) the LOTO unit model of their own type.

### 1e Divergence reference points and the family rate, 35
* Genome-wide: (i) 1,997 orthogroups single-copy in tsol_wbps, emul, htae, hmic, mcor, sman; (ii) for the
  orthologue-based ratio, 1,543 orthogroups single-copy in tsol_wbps, tsag, tasi, tmul, emul, egra, htae, hmic,
  mcor (all pairs needed); (iii) T. solium - T. crassiceps: reciprocal best blastp hit (E <= 1e-5) of the tsol
  genes of set (ii) in the GCA_023375655.1 proteome, 1,476 of 1,543. Pairs with >= 50 aligned columns covering
  >= 50 % of the shorter protein; ML distance LG+G4 (alpha 1).
* **Orthologue-based family rate (used for the deliverable).** One-to-one orthologues by unambiguous reciprocal
  best phmmer hit (fixed Z; best and reverse-best >= 1/0.9 x the second-best hit; sequences >= 90 % identical
  within a species = the same copy) from TSOL18 (O96346), TSOL16A (Q867R3) and Tso31a (Q08EV8) to the other
  Taenia species (T. saginata, T. asiatica, T. multiceps, T. ovis, T. pisiformis, T. hydatigena, T. crassiceps;
  pools = UniProt family entries, round-0 proteome members, genome copies from 31 for the unannotated genomes),
  plus every EG95-type Echinococcus sequence vs E. granulosus/E. multilocularis, Taenia and Hydatigera pools.
  Distances on mature proteins (EMBOSS sigcleave, top site, minweight 3.5, cleavage after residue 14-40; else
  untrimmed) and on FnIII units (OAF_FN3 envelopes >= 10 bits, +-5 aa, paired by order). Ratio = family ML
  distance / genome-wide median ML distance of the SAME species pair; pairs with genome-wide median < 0.02
  (T. saginata-T. asiatica, 0.006) are not summarised; pairs involving T. ovis / T. pisiformis /
  T. hydatigena have no genome-wide reference and enter only the per-pair table.
* **Paralogue-based estimate (upper bound only).** For each unit the nearest unit of another genus within the
  same type; for 18K/16K/45W there is no Echinococcus orthologue, so these are paralogue distances
  (kinds `paralogue_*`, `expected_distance_paralogue_upper_bound`).
* Expected distance of an OAF orthologue at Taeniidae-Hymenolepididae / -Mesocestoididae = ratio x genome-wide
  median tsol-hmic (0.519) / tsol-mcor (0.462) of set (ii); intervals = IQR and range of the ratios; expected
  identity from LG+G4. 36 interpolates the simulated recall at these distances (`expected_orthologue_recall`).

### 2a-2d Extra genomes, 30 31 37 38
See manifest `manifests/antigen_genome_fetch_r1.tsv`. Positive controls of the r1 genome procedure: emul
23/23 and tsag 140/140 round-0 family loci recovered (miniprot or ORF >= 30 bits; 21/23 and 136/140 at >= 40).
Contamination screen (37) - see results.

## Results (numbers as of this run)

* **Specificity scale** (production unit model OAF_FN3 vs 2,194 generic FnIII units): >= 20 bits 5.1 %,
  >= 25 bits 1.6 %, >= 30 bits 0.23 % (max 34.8 bits); per-type HMM domain score >= 20 bits 0.14 %, >= 25 bits 0.
  Generic units are as close to the nearest OAF training unit (median 29.4 % identity) as held-out OAF units
  are (median ~30 %): identity alone does not separate a diverged OAF unit from generic FnIII.
* **LOTO, proteome members, production-rule analogue**: 18K 9/26 (35 %), 16K 22/24, 45W+Tso31 96/115,
  EG95 107/117, oncB 8/12, oncA 0/225. Unit model >= 30 bits (held-out member units): 18K 27/40, 16K 23/24,
  45W+Tso31 169/193, EG95 127/144, oncB 15/16, oncA 26/422. TSOL18 (O96346) with 18K held out: best per-type
  HMM OAF45W 15.4 bits, E = 0.0064 (Z 12000); unit model 28.1 (protein) / 29.4 bits (unit); nearest training
  unit 24 % identity (ML 5.4 subs/site); phmmer best family 18.1 vs background 0 bits -> missed by the rule.
* **LOGO genome level** (known round-0 loci recovered, miniprot or ORF any model >= 30 bits): Taenia held out
  388/541 (18K 7/23, 16K 16/32, 45W+Tso31 282/395, EG95 82/90); Echinococcus 73/85; Hydatigera 132/138.
  miniprot alone with other-genus queries: 70/541, 20/85, 14/138.
* **Genome approach vs annotated members**: every member that can be located in its genome is overlapped by
  production ORF hits >= 20 bits (tsol 32/34, tsag 44/45, tasi 47/51, tmul 67/67, emul 12/15, egra 22/23,
  htae 28/28 of all members; the shortfall = 11 members without a >= 95 %-identity self-alignment); rule-level
  core loci: 28, 40, 42, 61, 11, 15, 23 respectively.
* **Simulation** (distance from a known member; grid 0-5 subs/site): units, any production HMM >= 30 bits:
  recall 90 % down to 1.26 subs/site (~49 % identity), 50 % at 1.91 (~40 %); per type 50 %: 18K 2.06, 16K 1.94,
  45W+Tso31 1.72, EG95 2.15, oncB 2.63. Unit model alone >= 30 bits: 0.66 (63 %) / 1.14 (51 %). Full-length
  proteins, per-type HMM E <= 1e-5: 90 % at 2.05 (38 %), 50 % at 2.76 (32 %); any HMM >= 30 bits: 1.92 / 2.58.
  Generic FnIII control (Pfam fn3 >= 30 bits): 90 % at 0.05, 50 % at 0.32 subs/site.
* **Genome-wide reference** (median ML distance, identity): tsol-tsag 0.037 (96.5 %), tsol-tasi 0.038, tsol-tmul
  0.040, tsag-tasi 0.006, tasi/tsag-tmul 0.020-0.021, tsol-tcra 0.120 (89.6 %), tsol-emul 0.154 (87 %), egra-emul
  0.027 (97.4 %), Taenia-Echinococcus pairs 0.150-0.164, Echinococcus-htae 0.190-0.192, tsol-hmic 0.519 (67.8 %),
  tsol-mcor 0.462 (70.0 %), tsol-sman 1.30 (47 %).
* **Orthologue-based family rate.** Unambiguous orthologues: 18K TSOL18 - T. asiatica (E3VWN3), T. ovis To18
  (O01361), T. pisiformis (M4QSH9), T. hydatigena and T. crassiceps genome copies (T. saginata and T. multiceps
  ambiguous: several near-equal copies); 16K all 7 species; Tso31 T. saginata, T. asiatica, T. multiceps,
  T. hydatigena (T. ovis not reciprocal; T. pisiformis, T. crassiceps ambiguous); EG95 E. granulosus -
  E. multilocularis: 2 unambiguous pairs (EG95 Q24797 itself not reciprocal: multiple near-equal copies);
  EG95-type Echinococcus vs Taenia/Hydatigera: 66 unambiguous RBH pairs (of 270 tries; 143 ambiguous, 112 not
  reciprocal). Family/genome rate ratios with a genome-wide reference (mature protein; unit in brackets):
  16K 5.7 (5.9), range 4.4-7.2; Tso31 6.5 (6.5), 4.5-13.1; 18K 15.2 (14.9; T. asiatica and T. crassiceps
  pairs only), 12.6-17.9; EG95 within Echinococcus 6.1 (5.8), 3.3-8.8; all within-genus orthologues 6.5
  (IQR 5.2-8.0; unit 6.5, IQR 5.0-9.3; range 2.4-18.6, n = 15 protein / 20 unit pairs). EG95 cross-genus
  RBH pairs give 14.6 (unit 17.5; identity 30-33 %, ML 2.5-3.3): near ML saturation and likely partly hidden
  paralogy in the tandem arrays, so treated like the paralogue estimate (upper side). Paralogue-based upper
  bound (nearest cross-genus unit): 12.5-19.4.
* **Expected OAF orthologue at the Taeniidae-Hymenolepididae split** (within-genus orthologue rate x 0.519):
  3.4 subs/site (IQR 2.7-4.2 for mature proteins, 2.6-4.8 for units; range 1.2-9.7), ~29 % identity (IQR
  25-33 %); per type 16K 3.0 (31 %), Tso31 3.4 (29 %), EG95 3.2 (30 %), 18K 7.9 (17 %). Taeniidae-
  Mesocestoididae: 3.0 (IQR 2.4-3.7), ~31 %. Paralogue upper bound: 6.3-9.7 (Tae-Hym).
  Predicted recall of such an orthologue (simulation, interpolated; IQR of the distance in brackets):
  full-length per-type HMM E <= 1e-5 16 % (2-54 %); any production HMM >= 30 bits on the protein 9 % (1-41 %);
  units 2 % (0.1-14 %). By type (protein, per-type HMM): 16K 35 % (23-42 %), Tso31 19 % (17-59 %), EG95 23 %
  (4-72 %), 18K 0 %. Taeniidae-Mesocestoididae: 32 % (8-74 %), 18K 0 %.
* The calibration bullets above use raw HMM thresholds and the round-0 protein rule (phase 1 / 2a). The numbers
  to quote in the paper are those of the FROZEN rule, section "Phase 2b" below.
* **Extra genomes, raw read-out (phase 1)**: superseded by the frozen-rule calls (section "Phase 2b"). The
  D. caninum T. multiceps contamination (659 contigs, 2.50 Mb >= 50 % aligned at >= 90 % identity; 0 such contigs
  in H. diminuta, H. nana, M. expansa) stands.
* **Long-read T. solium**: none (3 assemblies GCA_001870725.1, GCA_002082475.1, GCA_002221735.1; 0 PacBio/ONT
  runs in SRA and ENA; 28 genomic runs: Sanger capillary, 454, Illumina), checked 2026-12-12 UTC.

## Caveats
* Simulation measures divergence from a training sequence (the production models contain the ancestor);
  LOTO-model curves (`loto_domain_hmm`) show the harder case. Single-branch, site-independent LG+G4 with a
  low indel rate; no structural constraint or compositional bias beyond LG.
* The orthologue rate rests on few pairs (18K: 2 pairs with a genome-wide reference; EG95 within Echinococcus:
  2) and on shallow splits (genome-wide 0.02-0.12 subs/site); ratios from shallow pairs are noisy, and the
  linear extrapolation to 0.52 subs/site assumes a constant relative rate along the whole Taeniidae-
  Hymenolepididae path (if the family accelerated inside Taeniidae, an outgroup orthologue would be closer).
  Unambiguous RBH excludes many tandem-array copies (T. saginata/T. multiceps 18K), and UniProt cDNA vs
  genome-model differences of the same gene are merged at >= 90 % identity.
* ML distances above ~2.5 subs/site (cross-genus EG95 pairs, paralogue estimates) are near saturation.
* `domain_hmm+unit_rbh` has 0 background false positives by construction (each generic unit's own paralogues
  are in the background reference); its specificity is not estimated here.
* Empirical identity at 90 %/50 % recall cannot be read off: held-out identities span only 22-42 % and the
  logistic fits are flat (values outside the observed range are NA, `extrapolated = True`); use
  `recall_lowest_identity_quartile` and the simulation.

## R3-06 hand-over: DIAMOND presence calls re-thresholded (39b; module 09 NOT changed)
`workflow/09_orthology/07b_blast_presence.py`, `data/orthology/` and `results/orthology/` were only read.
07b calls presence at DIAMOND E <= 1e-5 from the OrthoFinder WorkingDirectory `Blast13_<i>.txt.gz` (DIAMOND
--ultra-sensitive, BLOSUM62 11/1, -e 0.001, no --dbsize), so E scales with the residue count n of each target
proteome (`Species<i>.fa`): 4.64 Mb (htae) to 25.3 Mb (mlig). Re-threshold: E_ref = E x n_ref / n with
n_ref = 5.5 Mb (~ a 12,000-protein cestode proteome), present if E_ref <= 1e-5; equivalently
bits >= log2(m x n_ref / 1e-5) + c (m = query length). Empirical check on 8,698 best hits with
1e-10 < E <= 1e-3: log2(E) = log2(m n) - bits + c with c = -2.6 to -5.5 per species (IQR -5.2 to -1.9), i.e.
E is proportional to n up to a species-dependent offset of +-1.5 bits; the conversion is therefore approximate
at that level. Original calls reproduce `data/orthology/tsol_blast_presence.tsv` exactly (5,000 random cells).
Result: present -> absent 1-2 calls in egra, emul, htae, mcor; absent -> present 76 (hsap), 148 (mlig), 30 (smed),
75 (sscr), 2-3 (tasi, tmul, tsag). Union-family T. solium genes affected (absent -> present only): TsM_000794200
(human), TsM_000742100 (M. lignano), TsM_000085200 and TsM_000551900 (pig). Rows absent from the DIAMOND files
(E > 1e-3) stay absent under both rules (n/n_ref <= 4.6).

## Non-taeniid candidate family of M. corti (37b; phase-2a item 3)
Group: MCU_013283, MCU_013284, MCU_013220, MCU_005641, MCU_005639, MCU_014664, MCU_000941 (9 units; MCU_005641
has no unit above the unit-definition thresholds). All seven are in OrthoFinder OG0000011, which is mainly the
oncA-like orthogroup (T. solium: 17 oncA-like, 4 core members) and also contains M. corti MCU_014176 (oncA-like),
MCU_006833, MCU_005642, MCU_012498, MCU_013282, MCU_013683 and H. microstoma HmN_000214400, HmN_000522900.
Nulls: H. microstoma-specific FnIII orthogroups OG0005527 (14 genes) and OG0010616 (4) (the only lineage-
specific orthogroups of M. corti/H. microstoma with >= 2 Pfam-fn3 GA members; none in M. corti), reversed and
shuffled M. corti units.
* (a) Group HMM: best hits outside the group are M. corti oncA-like MCU_014176 (96.8 bits) and generic
  MCU_006833 (88.5); then taeniid generic FnIII (55.1), taeniid OAF member protein (51.4; ECG_08219), non-cestode
  generic units (43.1), taeniid oncA-like (41.7), OAF seed units (27.4), oncA seed units (18.2). Homologues in
  the new genomes: <= 21.8 bits (H. diminuta / H. nana proteins), <= 26.5 bits (six-frame ORFs of D. caninum
  [contaminated contigs excluded], M. expansa, H. diminuta, H. nana), vs 13.7-19.1 bits for reversed/shuffled
  nulls. Bridging: all 47 non-taeniid homologues >= 20 bits hit generic FnIII units better than any OAF unit
  (OAF minus generic -31 to -205 bits; best OAF unit hit 0 bits for the top homologues). The null groups give
  the same picture (-14 to -214).
* (b) Production OAF HMMs in M. corti (14,704 proteins): per-type HMMs score the group at 0-16 bits (ranks 3
  and 7 for MCU_000941, MCU_005639), below the best generic FnIII protein (MCU_008457, 17.2 bits; gaps -1.2 to
  -17.2); OAF_FN3 unit model 15-23.3 bits (ranks 2-19), below the best generic unit (MCU_010282, 23.9; gaps
  -0.6 to -23.9); oncA HMM up to 35.6 bits, below generic MCU_006833 (72.5). Reversed/shuffled units: 0 bits.
* (c) hhalign (probability, group MSA vs reference MSA): MCOR_FAM vs OAF_FN3 units 95.9 %, 18K units 91.3,
  oncA units 90.2, 45W+Tso31 86.4, EG95 86.1, oncB 60.2, 16K 56.9 - but vs generic FnIII 98.2 (non-cestode) and
  98.3 (cestode). The generic null group OG0005527 scores alike (OAF_FN3 94.4, 45W 90.1, generic 97.5-98.1);
  reversed/shuffled 0-1.3 %.
* (d) "22-29 bits" to OAF units is within the range of a generic cestode FnIII group (OG0005527 24 bits to OAF
  seed units) and of the background (5 % of generic units score >= 20 bits on OAF_FN3).
* **Verdict: not supported by sequence.** The M. corti family is unambiguously FnIII, but every test ranks
  generic FnIII at or above the OAF, it has no OAF-like homologues in Hymenolepis, Dipylidium or Moniezia, and
  its homologues bridge to generic FnIII, not to the OAF. A deeper OAF relationship below sequence resolution
  remains possible (unresolved by sequence). Candidates for the round-2 structure comparison: MCU_013283,
  MCU_013284, MCU_013220, MCU_005641, MCU_005639, MCU_014664, MCU_000941, plus the OG0000011 relatives MCU_014176,
  MCU_006833, MCU_005642, MCU_012498, MCU_013282, MCU_013683, HmN_000214400, HmN_000522900, and as controls the
  OG0005527 / OG0010616 proteins.

## Phase 2b: frozen rule (22_classify_units.py unmodified; r1_family_rule.tsv)

### Deliverable statement (frozen rule; replaces all earlier versions)
"Under the frozen domain-level rule no OAF gene or locus was found outside Taeniidae: 0 in H. microstoma,
H. diminuta (two annotations + chromosome-level genome), H. nana, D. caninum (after removing T. multiceps-derived
contigs), M. expansa, M. corti, S. solidus and the non-cestodes. The rule calls a diverged OAF unit with 90 %
recall up to 1.5 substitutions/site from a known member (~45 % identity) and with 50 % up to 2.2 (~37 %; 2.0-2.3
by type), recovers held-out OAF types at 87-100 % (18-kDa type 28/29) because the pooled OAF reference bridges
the types, and gives no false positives (0/2,194 generic FnIII units, 0/868 reversed and 0/868 shuffled family
units). At the family's own orthologue rate (6.5x the genome-wide rate, IQR 5-8; 18-kDa type ~15x) a
hymenolepidid orthologue is expected at ~3.4 substitutions/site (IQR 2.6-4.8; ~29 % identity), beyond the 50 %
detection point, i.e. at the far edge of detectability: predicted recall per orthologue unit ~5 % (0.4-29 % over
the IQR; 16K 9 %, EG95 7 %, Tso31 3 %, 18K 0); for Mesocestoides ~11 % (0.1-44 %). The absence outside Taeniidae is
therefore weak evidence: consistent with loss or a taeniid origin, but also with orthologues diverged beyond
recognition, and uninformative for the 18-kDa type."

### Final calls on the extra species (31c)
* Proteomes (genes; OAF total / canonical small antigen / with generic units / OAF+oncA mixed; oncA-like total;
  no-FnIII; FnIII_ambiguous; per 10k genes): T. crassiceps 19 / 11 / 0 / 2; 11; 0; 3 (OAF 18.0, oncA-like 10.4 per
  10k); H. diminuta GCA 0 / 0 / 0 / 0; 0; 0; 2; H. diminuta WBPS 0; 0; 0; 1; H. nana 0; 0; 0; 0.
* Genomes (loci; locus rule of 06_call_loci.py: miniprot qcov >= 0.3, greedy by AS, CDS overlap >= 30 %; ORF-only
  loci from OAF/oncA/OAF_FN3 ORF domain hits >= 26 bits = the bit-score equivalent of 06's i-E <= 1e-3, merged
  <= 2 kb; one locus protein each, classified as 25_apply_rule.py does). Positive control with the same code:
  T. saginata 388 loci (production 385), OAF 167 = 167, oncA-like 138 = 138; E. multilocularis identical (39 / 25 / 4).
  | genome | loci (miniprot / ORF-only) | OAF loci (complete alignment / ORF-only) | oncA-like loci | OAF arrays >= 2 (loci) / largest | oncA largest | family units complete / all |
  |---|---|---|---|---|---|---|
  | T. pisiformis | 475 (254 / 221) | 275 (24 / 165) | 140 | 26 (234) / 47 | 10 | 529 / 555 |
  | T. hydatigena | 1,232 (704 / 528) | 715 (106 / 394) | 318 | 108 (579) / 53 | 17 | 1,176 / 1,335 |
  | T. crassiceps | 196 (94 / 102) | 114 (12 / 64) | 61 | 13 (106) / 22 | 6 | 285 / 301 |
  | D. caninum (primary, contaminant contigs excluded) | 4 (3 / 1) | 0 | 0 | - | - | 0 |
  | D. caninum (all contigs) | 23 (19 / 4) | 5 (all on T. multiceps-derived contigs) | 4 | - | 1 | 6 / 11 |
  | M. expansa | 3 | 0 | 0 | - | - | 0 |
  | H. diminuta | 13 | 0 | 0 | - | - | 0 |
  | H. nana | 1 | 0 | 0 | - | - | 0 |
  For comparison (same array rule on locus_membership_r1.tsv): T. multiceps 234 OAF loci, largest array 27;
  T. saginata 167 / 29; T. asiatica 187 / 15; T. solium WBPS 88 / 5. Arrays: loci of a class on one contig
  within 50 kb (single linkage, any strand). ORF-only loci are single-exon fragments classified on partial
  units: family units with detector coverage >= 0.7 ('complete') vs all are given per genome above.
  T. hydatigena's 715 OAF loci (2-3x the other Taenia genomes) come from a 309-Mb Illumina/Hi-C assembly; haplotig
  duplication was not tested and may inflate the count.
* Non-taeniid OAF-like candidates (every unit with top class OAF or best OAF score >= 20 bits; not called, not
  hidden): `nontaeniid_OAF_like_candidates_extra_species.tsv`, 37 units; off the contaminant contigs the best are
  H. diminuta KAN1745805.1 / WMSIL1_LOCUS959.1 unit 124-209 (OAF 25.5 bits, oncA 24.2, generic 155.6), H. nana
  HNAJ_0001069501 (24.5 vs generic 233.2), D. caninum dcan:O020 (21.3); all are generic_FnIII under the rule.

### Union members without a locus (33b)
| assembly | union members | self-mapped (>= 95 % id, >= 80 % cov) | with a locus | supplementary loci added |
|---|---|---|---|---|
| egra | 36 | 35 | 34 | 1 (OAF_member) |
| emul | 17 | 14 | 14 | 0 |
| htae | 55 | 54 | 53 | 1 (OAF_member) |
| mcor | 5 | 5 | 5 | 0 |
| tasi | 112 | 107 | 106 | 1 (OAF_member) |
| tmul | 171 | 170 | 164 | 6 (5 oncA_like, 1 family_associated_noFnIII) |
| tsag | 123 | 117 | 116 | 1 (oncA_like) |
| tsol_wbps / tsol_mex / tsol_hua / tsol_pun (115 WBPS + GenBank members each) | 115 | 112 / 108 / 87 / 86 | 108 / 104 / 83 / 82 | 2 each (1 OAF_member, 1 family_associated_noFnIII) |
Members > 450 aa without a locus: 3 (emul, tmul, tsag; 1 each). Supplementary ids `<assembly>:S001...` (existing
L/O ids unchanged).

### Recall and detection limit under the frozen rule (34b; rows `rule = frozen_rule_r1_family_rule` in detection_limit.tsv)
* Verification: the imported decision logic reproduces all 5,758 production unit calls of the 15 proteomes
  from their cached phmmer tables (verification.tsv).
* Simulation (ancestors = reference units of each MCL I=4.0 OAF sub-cluster, 10 per type x 4 replicates x 15
  distances, 570 per type; unit called OAF): 90 % / 50 % recall at 1.50 / 2.20 subs/site (45 / 37 % identity);
  18K 1.38 / 2.20; 16K 1.63 / 2.28; 45W_d1 1.50 / 2.00; 45W_d2+Tso31 1.75 / 2.27; EG95+oncB 1.00 / 2.00;
  oncA-like (called oncA_like) 0.44 / 1.54; human generic FnIII control: never called OAF (0/570).
* Leave-one-type-out (MCL I=4.0 sub-clusters removed from the OAF reference): 18K 28/29, 16K 12/12, 45W_d1 46/46,
  45W_d2+Tso31 117/125, EG95+oncB 212/243 called OAF; rest unassigned (no held-out OAF unit becomes oncA-like
  or generic). TSOL18 (18K removed) is still OAF at 53.7 bits via H. taeniaeformis TTAC_0000906301 (45W_d2+Tso31
  sub-cluster). oncA-like class removed: 0/388 (69 % become generic, 31 % unassigned).
  Leave-one-genus-out (all reference units of the genus removed): Taenia 545/666, Echinococcus 102/105,
  Hydatigera 87/90 family units recovered in their class.
* Predicted recall at the expected orthologue distance (within-genus orthologue rate, units): Taeniidae-
  Hymenolepididae 5.1 % (IQR of the distance -> 0.4-28.7 %); 16K 8.8 %, EG95+oncB 7.1 %, 45W_d2+Tso31 3.5 %, 18K 0;
  Taeniidae-Mesocestoididae 11.1 % (0.1-44.4 %).
* False positives: 0 / 2,194 non-cestode generic FnIII units (0.1 % without a unit, 3.1 % unassigned), 0 / 868
  reversed and 0 / 868 shuffled OAF/oncA reference units (99.9 % without any detected unit).

### Absence statement by species (38b): `absence_statement_by_species.tsv`
One row per species (12 non-taeniids and the 3 new Taenia): data level, assembly N50, annotation, OAF and oncA-like
genes / loci under the rule, best sub-threshold OAF-like candidate with bits, contamination note, the frozen-rule
detection limit and the predicted recall at the split-specific expected distance (Dipylidiidae / Anoplocephalidae:
Taeniidae-Hymenolepididae value used as a proxy; deeper splits: upper bound).

## Output files (one header line, tab-separated, NA = missing)

`results/antigen_family/`
* `recall_leave_one_out.tsv` - recall summary. level (proteome/genome), design (leave_one_type_out,
  leave_one_genus_out, resubstitution, annotated_member_recall), scenario (full, LOTO_<type>, LOGO_<genus>),
  held_out, target_set (seed_protein, seed_unit, member_protein, member_unit, background_unit, genome_locus,
  annotated_member), stratum (all, genus:<g>, type:<t>, named_only, tag:<tag>;type:<t>), search_mode
  (domain_hmm, pertype_hmm_dom, pertype_hmm_seq, any_hmm_dom, phmmer_single, blastp_single, pfam_fn3_generic,
  domain_hmm+unit_rbh, production_rule, miniprot, orf_domain_hmm, orf_any_hmm, miniprot_or_orf_any,
  selfmap_located, genome_pipeline_core_locus, genome_pipeline_any_locus), threshold_kind (bits,
  E_fixedZ12000, E_fixedZ12000+RBH, qcov>=0.3, production_rule, ...), threshold, n_held_out, n_detected,
  recall, best_score, median_score, detecting_models_at_20bits, genome_tag, locus_type.
  For target_set background_unit, recall = false-positive rate.
* `recall_vs_identity.tsv` - one row per held-out target and scenario (+ background units under every
  scenario): ids (target_id, tag, gene id inside protein id), type, genus, member_class, scores of every mode,
  production_rule_pass/class, nearest_training, nearest_identity (%), nearest_aligned_cols, nearest_coverage,
  nearest_p_distance, nearest_poisson_distance, nearest_ml_distance_lg_g4 (nearest fields NA for background
  rows outside scenario full).
* `recall_simulated_divergence.tsv` - sequence_kind (unit, protein, generic_unit), type, subs_per_site, n,
  n_ancestors, mean/median_identity (to the ancestor), search_mode, model_set (production,
  leave_one_type_out), threshold_kind, threshold, n_detected, recall, median_bits.
* `divergence_reference_points.tsv` - kind: genome_wide_single_copy_orthologues (6-species set),
  genome_wide_sco9_pair (9-species set + tcra), orthologue_pair (one row per orthologue pair and level:
  comparison = sequences, split = genome pair, identity_q50 / ml_distance_lg_g4_q50 = the pair's values,
  genome_median_ml, ratio, orthologue_set, used_in_summary), orthologue_rate_ratio (type = <type>:<set> or
  all_types:<within_genus_orthologues|cross_genus_EG95_rbh>, level, n, ratio (median), ratio_iqr, ratio_range,
  n_species_pairs), expected_oaf_orthologue_distance_orthologue_rate (split, expected_ml_distance,
  _iqr, _range, expected_identity, _iqr, _range), paralogue_nearest_unit_cross_genus,
  paralogue_rate_ratio_upper_bound, expected_distance_paralogue_upper_bound (columns as before: quantiles,
  ratio_ci95, expected_*_ci95, *_conservative_q05). Per-pair detail: data/antigen_family/r1_recall/divergence/
  orthologue_pair_distances.tsv, orthologue_rbh_log.tsv (every RBH attempt and its status).
* `detection_limit.tsv` - source (empirical_leave_one_type_out, empirical_leave_one_genus_out,
  simulation_production_profiles, simulation_leave_one_type_out_profiles), level (unit, protein,
  genome_locus, generic_unit), type, search_mode, threshold_kind, threshold, n, n_detected, recall,
  observed_identity_min/max, identity_at_recall90/50, extrapolated, logistic_slope_per_pct,
  identity_lowest_quartile_max, recall_lowest_identity_quartile, subs_per_site_at_recall90/50 (0 = below the
  level without divergence, ">3" = above it at the largest simulated distance), background_unit_fpr; rows with
  source = expected_orthologue_recall add split, rate_basis, expected_subs_per_site, expected_interval and
  predicted_recall_interval (recall = predicted recall at the expected distance).
* `figF_recall_calibration.{pdf,png}` + `figF_recall_calibration_data.tsv` (panel, series, x, y, n).
* `genome_search_extra_species_raw.tsv` - tag, species, family_order, assembly, taeniid, role (new,
  positive_control), search (miniprot, orf_hmmsearch, proteome_hmmsearch, positive_control_known_loci),
  model_or_query_type, threshold_kind (qcov, domain_bits, seq_E_Z12000), threshold, n_hits, n_loci (hits
  merged <= 2 kb same strand; miniprot: overlapping), best_bits, best_identity, best_hit.
* `tsol_longread_check.tsv` - query, source, date_checked_utc, n_results, result.
* `blast_presence_bitscore_rethreshold.tsv` - gene_id, target_species, query_len, db_residues, best_hit,
  best_bits, best_evalue, present_original_E1e-5, evalue_at_ref_db, bits_threshold_ref_db, present_fixed_ref_db,
  call_change, reference_db_residues (NA = no DIAMOND hit at E <= 1e-3).
* `blast_presence_rethreshold_summary.tsv` - target_species, db_residues, db_over_ref,
  evalue_model_offset_c_log2, n_genes, n_present_original, n_present_fixed, n_present_to_absent,
  n_absent_to_present, union_family_genes_present_to_absent, union_family_genes_absent_to_present.
* `extra_species_family_calls.tsv` - one row per gene (level proteome; columns of family_union_genes.tsv) or
  locus (level genome; locus, source, contig, start, end, strand, on_contaminant_contig, best_query, qcov,
  identity_to_query, AS, frameshift, stopcodon, contig_edge, OAF_array / oncA_array ids + classifier columns)
  with family_class in OAF_member, OAF_oncA_mixed, oncA_like, family_associated_noFnIII, FnIII_ambiguous.
* `extra_species_family_counts.tsv` - one row per species x level (proteome / genome / genome_positive_control;
  assembly_or_annotation: D. caninum primary_excluding_contaminant_contigs and all_contigs): genes_or_loci_searched,
  n_loci_miniprot, n_loci_orf_only, OAF_total, OAF_canonical_small_antigen, OAF_with_generic_FnIII_units,
  OAF_oncA_mixed, OAF_complete_alignment_loci, OAF_orf_only_loci, oncA_like_total, oncA_only,
  family_associated_noFnIII, FnIII_ambiguous, generic_FnIII, *_per_10k_genes (proteome), OAF/oncA arrays
  (n_arrays_ge2, loci_in_arrays, largest_array), n_family_units, n_family_units_complete.
* `nontaeniid_OAF_like_candidates_extra_species.tsv` - level, source_tag, protein (gene or locus), on_contaminant_contig,
  protein_len, unit_id, unit coordinates/length, unit_complete, unit_coverage, best_detector(_bits), class_OAF_bits,
  class_oncA_like_bits, class_generic_FnIII_bits, best_OAF_ref, best_generic_FnIII_ref, top_class, unit_class,
  margin, signal_peptide_like_Nterm (EMBOSS sigcleave top site 14-40, score), contig/start/end/strand/source (loci).
* `members_without_locus.tsv` - gene_id, protein, proteome_tag, assembly, family_class, length, longer_than_450aa,
  selfmap, contig, start, end, strand, exons, selfmap_identity, selfmap_qcov, selfmap_frameshift, selfmap_stopcodon,
  overlapping_loci, overlapping_locus_classes, has_locus, reason, supplementary_locus.
* `locus_membership_r1_supplement.tsv` - locus (<assembly>:S###), tag, source, contig, start, end, strand, exons,
  model_query, model_identity, model_qcov, frameshift, stopcodon, members, member_classes, model_protein,
  model_protein_length + classifier columns (family_class, architecture, canonical_small_antigen, unit_order, units, ...).
* `absence_statement_by_species.tsv` - tag, species, family_order, data_level, assembly, assembly_n50, annotated,
  n_OAF_genes, n_oncA_like_genes, n_noFnIII_family_genes, n_OAF_loci, n_oncA_like_loci, n_loci_classified,
  (D. caninum: *_including_contaminant_contigs), best_OAF_like_candidate, best_candidate_OAF_bits,
  best_candidate_generic_bits, best_candidate_class, contamination_note, detection_limit_frozen_rule,
  expected_orthologue_distance, predicted_recall_frozen_rule.
* `detection_limit.tsv` additionally has a first column `rule` (frozen_rule_r1_family_rule /
  raw_HMM_thresholds_round1_calibration) and, for frozen rows, subs_per_site, mean_identity, frac_<outcome>,
  recall_full_reference, median_OAF_bits, median_margin, split, rate_basis, expected_*.
* `nontaeniid_candidate_bridging.tsv` - group, analysis (a_group_hmm_search, a_bridging_homologue,
  b_reciprocal_rank, b_unit_scores_production_models, c_hhalign), target_class, metric, value, detail.

`manifests/antigen_genome_fetch_r1.tsv` - per downloaded file: tag, species, family_order, accession,
source_db, role, NCBI metadata (assembly_name, assembly_level, sequencing_tech, release_date, bioproject,
meta_total_length, meta_scaffold_n50, meta_contig_n50, meta_n_scaffolds, meta_protein_coding_genes), file_kind,
file, source_url, bytes, md5, sha256, source_md5, checksum_verified, annotated, date_checked_utc,
local_n_sequences, local_total_length, local_n50.

`data/antigen_family/genome_search_r1/` - per tag: `<tag>.miniprot.gff` (raw), `<tag>.miniprot_raw.tsv`
(every alignment: contig, start, end, strand, query, query_type, qlen, q_from/q_to, qcov, identity, positive,
AS, frameshift, stopcodon, n_exons, exons), `<tag>.miniprot_proteins.faa`, `<tag>.orf.domtbl` (raw),
`<tag>.orf.hits.faa` (ORF sequences with source/coords/frame), `<tag>.orf_domains_raw.tsv` (orf_id, contig,
ORF nt coordinates, frame, strand, model, seq_bits, seq_E_Z12000, domain bits/i-E, hmm and envelope
coordinates, g_from/g_to genomic coordinates), `<tag>.orf.count.tsv`, proteome sets `<tag>.proteins.fa`,
`<tag>.proteome.domtbl`, `<tag>.proteome_domains_raw.tsv`; `readout_candidates.tsv` (2d: best hits of each
candidate unit against OAF seed units, oncA units, non-cestode and cestode generic FnIII units, margins,
top_hit_class, contig contamination fields, sequence); `contamination_screen.tsv` (tag, contig, contig_len,
reference, aligned_fraction, identity), `contamination_genomewide.tsv`, PAF files, `runtime_seconds.tsv`.

`data/antigen_family/r1_recall/` - models/, targets/, raw searches, `heldout_scores.tsv`,
`genome_logo/<genus>/`, `genome_logo_locus_scores.tsv`, `genome_logo_locus_identity.tsv`,
`member_selfmap/`, `annotated_member_genome_recall.tsv`, `sim/`, `divergence/` (sco_pairs.tsv,
family_cross_genus_nearest.tsv).

## Not done / not verified
* Haplotig duplication in the T. hydatigena assembly (and read-depth support of any new locus) not tested.
* Dipylidiidae / Anoplocephalidae have no genome-wide distance reference here; the Taeniidae-Hymenolepididae value
  is used as a proxy for their expected orthologue distance.
* The frozen-rule simulation measures divergence from a reference member (the ancestor stays in the reference);
  per-type curves rest on 10 ancestors per type.
* WBPS assembly metadata was not retrievable from the WBPS REST API (no JSON returned); WBPS rows carry locally
  computed statistics only. H. diminuta: chromosome-level GCA_056153285.1 used for the genome search; WBPS19
  PRJEB30942 proteins searched as a second annotation; PRJEB507 not downloaded.
* The ORF fragments at 15-22 bits in non-taeniid genomes were not tested against shuffled-genome nulls.
