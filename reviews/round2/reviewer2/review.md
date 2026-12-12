# Referee report, round 2 — Reviewer 2 (helminth molecular parasitology, cestode biology; editorial view)

Study: the FnIII-like oncosphere-antigen family (OAF) of *Taenia solium* and other Taeniidae, with an adhesion-domain
census as context (branch `redesign`; brief `results/integrated/SYNTHESIS.md`). I did not write the round-1 report; I
read it, the authors' responses and the module outputs, and checked the central claims against the files and the
literature. Companion file: `points.tsv` (S2-01 to S2-20).

## 1. Recommendation

**Proceed to figures and manuscript after a short list of corrections (section 4, "must fix before writing"); no
further major analysis is required for a sound paper.** The revision is thorough and unusually honest. The study now
has a result that the field does not have: TSOL18 and TSOL16, the antigens of the pig vaccine programme, are
multi-copy genes collapsed in every *T. solium* assembly, with TSOL18 in a head-to-tail tandem array.

Three things must change before writing:

1. The statement that the H69Y form of TSOL18 is "present in every isolate" and "not an allele" is contradicted by the
   authors' own Zambian libraries (S2-01).
2. The "restored" gene models at L084 / L060, built on a suggestion of the round-1 report, are wrong at the 5' end for
   L084: public ESTs and a published cDNA show a two-domain gene split across contigs (S2-03, S2-04).
3. The literature statements on TSOL16A/B, adhesion activity, localisation and family names need correcting (S2-02,
   S2-09, S2-10).

Journal: *PLOS Neglected Tropical Diseases* is realistic once these are fixed; *International Journal for
Parasitology* if the cross-species copy-number test (S2-06) is added and positive; *Parasites & Vectors* is the safe
choice.

## 2. Were the round-1 concerns of Reviewer 2 resolved?

| Round-1 concern | Status | Evidence checked | What remains |
|---|---|---|---|
| M1 "Adhesome" vs host interface | Resolved in design; wording deferred to writing | SYNTHESIS §0, §2 (terms), F1, F8; `host_interface/panel_counts_by_species.tsv` | Keep "adhesome" out of title and abstract; say that GP50 is as large as the OAF in *Taenia* (S2-16) |
| M2 Hidden egg-specific secreted repertoire | Resolved, with a negative outcome | `host_interface/egg_specific_genes.calibrated.tsv` (16 genes; TSOL18 the only one in the strongest class) | The scale cannot score single-exon genes; C34 still open (S2-15) |
| M3 Egg libraries as evidence | Resolved | `expression/egg_evidence_genes.tsv`, `egg_detection_power.tsv`; Fig. `fig_egg_evidence` | None beyond wording |
| M4 Curated models overruling RNA-supported annotation | Rule resolved; **fix introduced a new problem** | `gene_models/model_selection.tsv`, `model_intron_evidence.tsv`; my EST alignments | L084 hybrid contradicted by ESTs and GU338867 (S2-03) |
| M5 Statements wrong against the literature | In part | `nomenclature_synonyms.tsv`, `nomenclature_wording_rules.tsv` | TSOL16 genes, adhesion, localisation, TAF, Tsol15 (S2-02, S2-09, S2-10); 20 R2 points are still "writing stage" |
| M6 Novelty; Taeniidae restriction | Resolved for the search (6 more cyclophyllideans; detection limit stated); novelty statement not yet written | `antigen_family/absence_statement_by_species.tsv`, `detection_limit.tsv` | Write "not detected", as the brief does; novelty paragraph against Olson 2012, Tsai 2013, Gauci 2018, Korhonen 2022 |
| M7 Isolate variation and copy number from public reads | Resolved, and now the main result; **one over-generalisation** | `read_based/SUMMARY.md`, `published_variant_read_support.tsv`, `af_depth_compatibility.tsv`, Fig. `fig_read_depth_loci` | S2-01, S2-05, S2-07 |
| M8 Translational claims | Resolved (tiers, "targets", "surface candidates" withdrawn) | SYNTHESIS §5; `family_member_table.tsv` (no rank columns) | Add published immunisation results to the table (S2-18) |
| M9 Provenance | In part (owner decision pending) | `read_based/sample_identity.tsv`, `reads_provenance.tsv`, `owner_decisions.md` item 2 | Table 1 (S2-17); accession-only naming until records are found |

Minor points of round 1: figures (R2-33 to R2-37) are deferred and still needed; R2-38 fixed; R2-52 (proteomics)
rejected, which is acceptable if the two proteome papers are cited.

## 3. Major concerns

### 3.1 H69Y is not shown to be in every isolate (S2-01)

The brief says the H69Y form is "present in all interpretable libraries of Mexican and Peruvian material, not
alleles", and the family summary says "present in every isolate". The five depth-usable libraries are three genotypes:
two Mexican and one Peruvian. In all other material the Y69 base is absent:

| Material | Reads or fragments at contig_01408:2240, H69 (C) / Y69 (T) | Source |
|---|---|---|
| Mexico GA IIx (SRR524725) | 185 / 53 | `published_variant_read_support.tsv`; recounted |
| Peru genotype 1, HiSeq PE (SRR646564) | 56 / 22 | same |
| Peru genotype 2, 454 (SRR644531) | 13 / 0 (16 / 0 without base-quality filter) | recounted from `data/reads/bam_family/` |
| Zambia, genomic MiSeq (SRR14668031) | 12 / 0 | recounted |
| Zambia, egg library 1 (SRR14668032) | 158 / 0 | my count from `data/antigen_family/rnaseq/` |
| Zambia, egg library 2 (SRR14668033) | 13 / 0 | my count |

With a Y69 fraction of 0.2-0.3, zero of 12 or 13 genomic reads has a probability of 0.01-0.07 each; zero of 171
fragments in the egg libraries is not compatible with a Y69 copy that is present and transcribed like the others. So
either the Zambian parasite and the second Peruvian genotype lack a Y69 copy, or that copy is silent in eggs (the cDNA
AF017788 shows it is transcribed in hatched, activated oncospheres of the original material). The egg-library
fragments are unspliced at this site; whether they are RNA or DNA does not change the count.

The copy interpretation within the three genotypes stands: the fraction is stable at 0.22-0.28 in homozygous
libraries. What does not stand is "not alleles" and "every isolate". The supported statement is that H69Y is a
difference between copies of the array where it occurs, and that the copy content of the array may differ between
isolates. For a vaccine antigen this is the more important reading, and it is testable by anyone with isolate DNA.
The same check for TSOL16B: present in Peru genotype 2 (3 of 8 reads); Zambia not informative (0 of 3).

*Resolve by:* adding these rows to the tables and to the copy-number figure, and rewording (half a day).

### 3.2 What the primary literature already says about TSOL16A/B and TSOL18 (S2-02)

"Re-interpreted as copy differences" is wrong for TSOL16. Gauci & Lightowlers 2003 state in the abstract that two
closely related *tsol16* genes were cloned from the genome and that their transcripts were cloned from oncospheres.
Gauci et al. 2012 (full text) describe TSOL16A and TSOL16B as two cDNAs differing at two predicted amino-acid
positions and chose TSOL16A for the vaccine construct because its residues match To16. The reads agree with all of
this (T37M + Y38H, always on one fragment, 20-33 % of reads). The new result is that both genes sit in one collapsed
locus of about four copies.

For TSOL18, both forms come from one laboratory: the cDNA AF017788 (Y69) and the gene record KY270461, titled
"vaccine antigen (TSOL18) gene" (H69), which cites the 1998 and 2003 papers. I found no paper that calls H69Y an
isolate allele. Which residue the vaccine construct carries I could not establish; the authors must, before they write
anything that connects the minority copy to the vaccine.

Does a tandem array conflict with earlier evidence? Not that I could find. The 2003 abstract reports the cloning of
one *tsol18* gene; it does not state a copy number, and I could not read the full text. A tandem array of identical
5.4-kb units gives a single unit-length band on a genomic Southern blot with any enzyme that cuts once per unit, so
"one band" and "five copies" are compatible; an in-silico digest would show this (S2-05).

### 3.3 Support for the tandem array that the brief does not use (S2-05)

`type18_type16_array_structure.tsv` gives the spacing of the *T. multiceps* To18-type loci on LG5 as 5,366, 5,366,
5,366, 5,366 and 5,366, 5,366, 5,363, 5,364 bp. The *T. solium* unit inferred from clipped and everted reads is
5,363 bp. Two species, two methods, one period. This is the best independent evidence for the array and it is not in
SYNTHESIS, which presents the *T. multiceps* array only as uncertain (3 to 12 copies). Precedents should be cited:
Southern-blot evidence for "a multigene family with tandem organization" of the 45W-type genes of *T. saginata*
(González et al. 2007), and four *eg95* genes that encode an identical EG95 protein (Chow et al. 2001).

### 3.4 The restored L084 model is the 3' half of a two-domain gene (S2-03, S2-04)

Round 1 proposed a product "signal-peptide exon + FnIII exon + GPI-tail exon" for TsM_000120000 (L084) and
TsM_000334200 (L060), and said that no read linked the parts. The authors built these hybrids; SYNTHESIS F5 reports
them as predicted GPI-anchored with a signal peptide and notes that the 5' end of L084 is undecided. Public cDNA
evidence decides it, against the hybrid:

- EST GT892185.1 (574 nt; library SAMN00168559): nt 8-314 match contig_08084:692-386 at 100 % (contig_01079:24817-25123
  at 92 %); nt 313-574 match the L084 FnIII exon, contig_02710:2537-2276, at 100 %. The pipeline kept only the second
  half (query coverage 0.46).
- EST GT892870.1 and the published cDNA GU338867 ("Tsol15", Lundström et al. 2010): nt 8-65 match
  contig_01079:25066-25123 at 100 %; the genome continues with GTGAGT, a splice donor; the cDNA continues with the L084
  FnIII exon (99.7 %) and, across the 2005-2222 intron, the tail exon and 3'-UTR.
- contig_01079:24804-25135 is the last coding exon of TsM_000085200, an OAF gene (nearest type Tso31_d1) whose WBPS19
  model reads through that donor (C-terminus "...PPIRTMNASESE"). The L084 unit is of the 45W_d2 type.
- The C-terminus of the round-0 curated model is the 3'-UTR of GU338867.
- At L060, one EST (GT892284.1, 100 % identity) does join the signal-peptide exon to the FnIII and tail exons.

So the locus at L084, which reads show as two collapsed copies, belongs to one or two genes of the two-domain
45W/Tso31 architecture whose upstream exons lie on contig_01079 and on the 816-bp contig_08084; the single-domain
transcript with a signal peptide is documented for L060 only. This is the A-type / B-type pattern of the TSO45 genes
(Gauci & Lightowlers 2001), found again here. Consequences: TsM_000085200 and TsM_000120000 are probably one gene;
the signal-peptide + GPI call of TsM_000120000 has no support; counts of genes, of "canonical small antigens" and of
egg-specific secreted OAF genes change by small numbers; and gene models graded contig by contig miss split genes in
an assembly where 17 OAF loci touch a contig edge.

*Resolve by:* grading with cross-contig evidence (split ESTs, read pairs with mates on other contigs, GU338867), and
stating the gene complement as models with a lower-bound caveat in both directions (one day).

### 3.5 Nomenclature and literature statements (S2-09, S2-10)

The synonym table is correct where round 1 found errors (TSOL18 / HP6-Tsol; TSOL16A/B; TSO45-n with splice letters;
"TSO45-4B" only for the 152-aa transcript; Tso31a-d; TSA-18 = HP6-Tsag; To45W, To18, To16; EG95 / EM95; oncA / oncB).
Missing: **Tsol15** (GU338867), which is the cDNA of L084; **TAF**, "Taenia adhesion family", the name González et al.
2007 proposed for the 45W-type genes (Ts45W, Ts45S, Ts45W/2); **ToW3S**, the *T. ovis* member expressed in early
cysticerci. The family name must be fixed before writing; my recommendation is in S2-09.

Two statements in the writing rules are one-sided:

- *Adhesion.* Activity was reported for recombinant HP6/TSA-18 and TSOL18 (Bonay et al. 2002; Parkhouse et al. 2008)
  and also for the 45W-type proteins of *T. saginata* (González et al. 2007: "the demonstrated cell adhesion"). The
  round-1 report said "not reported for TSO45"; for the *T. saginata* 45W type that was wrong. All three papers are from
  one group.
- *Localisation.* Jabbar et al. 2010: penetration-gland cells (TSOL45 mainly type 1; TSOL16 and TSOL18 type 2), spread
  through the parenchyma after activation, no surface staining. Martínez-Ocaña et al. 2011: TSOL18 and TSOL45-1A
  "on the surface of *T. solium* oncospheres and not in tapeworms or cysticerci", in activated oncospheres with sera of
  vaccinated pigs. Rule W2 cites only the first. Both must be cited and the disagreement stated.

### 3.6 Proportion: what the paper can say to the NTD community (S2-07, S2-08)

Can say:
- TSOL18 and TSOL16 are multi-copy and collapsed in the reference genome; the reference gene models of TSOL18 (WBPS19
  and GenBank) are wrong and a corrected 130-aa model is given. Users of the reference should not read copy number,
  absence or variation of family members from the assemblies.
- A PCR product of TSOL18, TSOL16 or a TSO45-type gene is a mixture of copies. Mixed bases or minority clones within
  one worm are expected and are not heterozygosity. A variant is an allele only if it segregates between isolates.
- Tso31, the target of a published nested PCR for *T. solium* taeniasis, is at single-copy depth and invariant in the
  seven read sets, in line with identical sequences in ten Peruvian specimens (Vargas-Calla et al. 2019) and with "one
  gene, four cDNAs" (Mayta et al. 2007).
- A Tso31-like family locus (L013) is deleted in one Peruvian genotype: family members can differ in presence between
  isolates.

Must not say:
- That the antigens are conserved between isolates on the strength of this study. Zero fixed coding differences
  between one Mexican and one Peruvian genotype is the number expected by chance.
- That published variants are artefacts, or that "variation is paralogous, not allelic" in general.
- Anything about antigenic consequences of H69Y, about which copy the vaccine represents, or about vaccine escape.
- Stage of expression of *T. solium* members other than TSOL18 from *T. solium* data; orthologue data are single
  libraries of other species and reproduce known biology (Waterkeyn et al. 1997; Huang et al. 2016).
- Function, adhesins, surface location, candidates.

The cross-species expression evidence is presented proportionately in the brief (S2-12). The host-interface panel is
useful context at the size of one supplementary figure; the census should shrink to a paragraph (S2-16).

### 3.7 The addition with the highest value (S2-06)

TSA18 of *T. saginata* has two "genotypes" 21 amino acids apart, described from PCR products of isolates (González et
al. 2011, abstract). After this study the obvious question is whether they are two genes. Public genomic reads exist
for *T. saginata*, *T. asiatica*, *T. multiceps* and *T. hydatigena* (5, 10, 9 and 23 genomic runs in NCBI SRA; I did
not check their quality). *T. multiceps* is the control: its chromosome-level assembly has 12 To18-type loci, 10 of them
in a gap-bounded palindrome; read depth should return 3 or 12, which calibrates the method and settles the palindrome.

## 4. Before writing, and what belongs in the Discussion

**Must fix before writing** (`must_fix_before_writing = yes` in `points.tsv`):

| Point | Action | Cost |
|---|---|---|
| S2-01 | H69Y: add the Zambian and Peru-2 counts; remove "every isolate" and "not alleles" | 0.5 day |
| S2-02 | TSOL16A/B and TSOL18 forms worded against the primary papers; find out which residue the vaccine construct has | 2 h |
| S2-03 | Re-grade family models with cross-contig cDNA evidence; re-model L084 + TsM_000085200 + contig_08084 | 1 day |
| S2-04 | State the gene complement as annotated models, with fragments flagged and read-depth dosage beside it | 0.5 day |
| S2-09 | Complete the synonym table (Tsol15, TAF, ToW3S); fix the family name | 2 h |
| S2-10 | Correct the adhesion and localisation rules | writing |

**Limitations for the Discussion, not for more analysis:** three genotypes only, one library each; copies diverged by
more than 10-15 % are invisible to depth; the TSOL16 arrangement is unknown; no long reads; no oncosphere or adult
RNA-seq of *T. solium*; stool-derived eggs of unknown maturity; single-exon genes cannot be scored in eggs; comparator
stages are single libraries; topology calls are predictions; absence outside Taeniidae is not resolvable; the
provenance of the Peruvian material until laboratory records are found.

## 5. Minor concerns

1. Stage material (S2-11). "No adult sample" should read "no adult RNA-seq"; two adult EST libraries exist and one has
   36 ESTs on OAF exons. The EST library SAMN00168559 is described in its paper as mRNA of muscle cysticerci of a
   naturally infected Peruvian pig, and that paper lists HP6/TSOL18, Tso31d and Tsol15 among its abundant transcripts.
   Quote it and give both readings.
2. Stage heat map (S2-13). Colours are best-HMM labels and show 18-kDa and 16-kDa "types" in *E. granulosus*, against
   the named-type table. Label the named genes.
3. Copy-number figure (S2-14). Good; make it a main figure and add the allele-fraction panel.
4. Egg evidence wording (S2-15). In egg library 1 the whole TSOL18 repeat unit is covered continuously, introns and
   spacer included (mean depth about 120 upstream of the gene and about 390 downstream), while the TSOL16 FnIII exon has
   almost no reads. The unspliced signal is therefore not uniform genomic DNA; report it as an observation.
5. Member table (S2-18). Add published immunisation results and published localisation; use "C-terminal hydrophobic
   segment, predicted GPI-anchor signal" (Mayta et al. 2007 describe a transmembrane domain for Tso31).
6. Data description (S2-17). Table 1 as listed in the point.
7. TsM_001033600 (cyst- and scolex-expressed; 1,569 spliced fragments) is a good example of a non-oncosphere member,
   in line with ToW3S and with variant *eg95* genes; its model is unresolved, so describe the transcript, not the
   protein.
8. Family size. Several family loci are at 7 to 15 times single-copy depth, more than TSOL18. Say that TSOL18 and
   TSOL16 are examples of a family-wide collapse, and give the family dosage re-joined to the round-1 locus list.

## 6. Literature check

Verified at abstract level through PubMed unless marked "full text". URLs: `https://pubmed.ncbi.nlm.nih.gov/<PMID>/`.

| Statement in the study | Literature | Verdict |
|---|---|---|
| TSOL18 cDNA cloned from oncospheres; AF017788 | Gauci, Flisser & Lightowlers 1998, Int J Parasitol 28:757 (PMID 9650055): cloned "from mRNA obtained from hatched and activated oncospheres". GenBank AF017788 and KY270461 records read. | Confirmed |
| TSOL16B is a copy, not an allele | Gauci & Lightowlers 2003, Mol Biochem Parasitol 127:193 (PMID 12672528): two closely related *tsol16* genes cloned from the genome, transcripts cloned from oncospheres. Gauci et al. 2012, Vaccine 30:3824 (PMID 22521850, PMC3383989, full text): two cDNAs differing at two predicted amino-acid positions; TSOL16A chosen for the vaccine. | Agrees; not a re-interpretation |
| H69Y is a copy difference | No paper found that reports H69Y as an allele. Gauci, Ito & Lightowlers 2006, Mol Biochem Parasitol 146:101 (PMID 16298439) has no abstract; **not read**. | Not contradicted; see S2-01 for the limit |
| TSOL18 conserved between isolates | González et al. 2011, Mol Biochem Parasitol 176:131 (PMID 21232558): 6 *T. solium* isolates, gene conserved; TSA18 of *T. saginata* in two genotypes, 21 substitutions. | Confirmed as prior work; the TSA18 genotypes are the test case of S2-06 |
| Tandem multi-copy organisation | González et al. 2007, Parasitol Res 100:519 (PMID 17048003): Southern profiles suggest "a multigene family with tandem organization" for Ts45W/Ts45S; name TAF. Chow et al. 2001, Mol Biochem Parasitol 118:83 (PMID 11704276): at least seven *eg95* genes, four encoding an identical protein. Gauci et al. 2018, Parasitology 145:807 (PMID 29173204): draft assemblies cannot resolve the *eg95* family. | Consistent; precedents to cite |
| TSO45 splice variants | Gauci & Lightowlers 2001, Mol Biochem Parasitol 112:173 (PMID 11223124): eight transcripts from at least five genes; exon skipping of exons II and III; three variants of TSO45-1, two of TSO45-5. | Confirmed |
| Tso31: one gene; single copy | Mayta et al. 2007, Mol Biochem Parasitol 156:154 (PMID 17850901): one gene, four cDNAs; 253 aa, two FnIII domains; 2 of 8 pigs protected, P = 0.09. Vargas-Calla et al. 2019, Parasitol Res 118:1307 (PMID 30627807): identical in 10 Peruvian *T. solium*; amplified from *T. multiceps*. | Agrees with single-copy depth and no variable site |
| TSOL18/TSOL16 oncosphere-specific | Gauci et al. 2006, Exp Parasitol 113:272 (PMID 16510142): RT-PCR; apparent absence of TSOL18 in the metacestode. | Confirmed as prior work |
| Members outside the oncosphere | Waterkeyn et al. 1997, Mol Biochem Parasitol 86:75 (PMID 9178269): six 45W genes; transcription during egg embryogenesis, raised in activated oncospheres; ToW3S in early cysticerci. | Confirmed |
| Localisation: penetration glands, no surface | Jabbar et al. 2010, Parasite Immunol 32:684 (PMID 20691020): as stated. Martínez-Ocaña et al. 2011, Parasit Vectors 4:3 (PMID 21211050, PMC3024966, full text): surface of activated oncospheres; adults and cysticerci negative. | **Contradicted in part**: second paper not cited |
| Adhesion reported for the 18-kDa antigen only | Bonay et al. 2002 (PMID 12034461, no abstract); Parkhouse et al. 2008, Parasitol Res 102:921 (PMID 18214543); González et al. 2007 (45W type). | **Incomplete**: also 45W type |
| Protection | Flisser et al. 2004, Infect Immun 72:5292 (PMID 15322025): TSOL18 and TSOL45-1A, up to 100 %. Gauci et al. 2012 (full text, Table 1): TSOL16 99.8 %, TSOL45-1A 97.9 % (P = 0.087), TSOL45-1B 18.8 %. Assana et al. 2010 (PMID 20500670): conformational epitopes. | Confirmed |
| oncA and oncB | Cougle et al. 1991, Mol Biochem Parasitol 45:137 (PMID 2052033): two clone families from *T. taeniaeformis* oncospheres; oncA encodes the 62-kDa antigen, oncB the 34- and 25-kDa antigens; low copy number by Southern blot. | Confirmed; oncA is an oncosphere antigen |
| EST library SAMN00168559 "stage label conflicting" | Lundström et al. 2010, PLoS Negl Trop Dis 4:e919 (PMID 21200421, PMC3006133, full text): cysticerci from muscle of a naturally infected Peruvian pig; Tso31d, T24, HP6/TSOL18 among abundant ESTs; Tsol15 (GU338867) named. | Label is stated in the paper; conflict with RNA-seq is real |
| *T. multiceps* oncosphere library | Li et al. 2021, Front Vet Sci 8:677045 (PMID 34291101, PMC8287169, full text): oncospheres "were hatched"; activation not stated; one sample per stage. | Confirms the brief's correction |
| Absent data | NCBI SRA: 61 *T. solium* runs, none long-read, none labelled oncosphere; NCBI Assembly: 3 assemblies (queried 2026-12-12). Proteomes: Santivañez et al. 2010 (PMID 20144663); Li et al. 2022/2023, Front Vet Sci 9:934197 (PMID 36699330). | Absence acknowledged except the proteomes |

## 7. Guidance for the writers

**Title direction.** "Tandem multi-copy TSOL18 and TSOL16 genes and the FnIII-like oncosphere-antigen family of
*Taenia solium*: gene complement, evidence-graded gene models and copy number from public reads". Shorter: "The
oncosphere-antigen gene family of *Taenia solium*: multi-copy vaccine-antigen genes hidden by collapsed genome
assemblies". No function word, no "adhesome", no "conserved".

**Order.** (1) Family definition and complement in Taeniidae, with the detection limit. (2) Copy number: the TSOL18
array, TSOL16, Tso31 single copy, family-wide collapse, the *T. multiceps* period. (3) Copy differences and isolate
differences: H69Y, TSOL16A/B, TSO45 forms, the L013 deletion. (4) Gene models: TSOL18 corrected; A-type and B-type
transcripts at the 45W-type loci; the member table. (5) Stage: TSOL18 in eggs; cyst-expressed members; comparator
species. (6) Context in one section: adhesion-domain census, host-interface panel. (7) Discussion: what this means for
PCR surveys, for use of the reference, and what is unknown.

**Claims to make.** Multi-copy TSOL18 (about 4 to 6 units, tandem) and TSOL16 (about 4); both published forms of each
present within single homozygous genotypes; collapsed in all four assemblies; corrected TSOL18 model; Tso31 single
copy and invariant in the available reads; family present in every taeniid gene set, not detected elsewhere at a
stated detection limit; some members transcribed in cysticerci.

**Claims not to make.** Section 3.6, plus: an integer copy number; "42 genes" without "annotated models"; "restored"
models as protein predictions before S2-03; EG95-type genes in *Taenia*; anything about the adult worm.

**Words.** "Copy" or "array copy", not "paralogue", for near-identical units; "isolate" only for material of known
origin, otherwise "genotype" and accession; "hatched" or "activated" exactly as the source says; "predicted" before
every topology term.

## 8. Remaining additions, ranked

1. Read-based copy number and copy-versus-allele test in *T. saginata*, *T. asiatica*, *T. multiceps* (control) and
   *T. hydatigena* (S2-06). 1.5-2 days. Raises the paper from a *T. solium* note to a statement about taeniid vaccine
   antigens.
2. Model re-grading with cross-contig evidence, then the per-member conservation table across the human-infecting
   *Taenia* species with published experimental results (S2-03, S2-18, S2-19). 2 days.
3. Structures for named members and boundary cases only (S2-19). 1 day once a GPU is free.

Figures needed in any case: copy number with allele fractions (main), gene structures with spliced-read arcs for
TSOL18 and the L084/L060 pair (main), stage heat map with named genes (main or supplement), family tree with named
antigens marked (supplement, given 3 of 13 stable clades).

Not worth doing: selection tests; clade-based transfer of stage calls beyond the 18K and 16K types; loci of the other
three assemblies as a result; more census statistics; proteome re-analysis; epitope prediction (S2-20).

## 9. What I verified, and what I could not

Verified in the files (numbers quoted from SYNTHESIS without a file reference were not re-derived):
`published_variant_read_support.tsv` rows for TSOL18 and TSOL16; base counts at contig_01408:2240 and
contig_02541:4602/4604 recounted from the family BAMs and the two egg-library BAMs (pysam, base quality ≥ 20,
duplicates excluded, fragments counted once); depth over the TSOL18 unit in the egg libraries; the To18 array spacing
in `type18_type16_array_structure.tsv`; model selection and intron evidence for TsM_000120000 and TsM_000334200;
EST alignments in `est_alignments.tsv.gz`; BLASTN of GU338867 and of ESTs GT892185.1, GT892870.1, GT893206.1,
GT892381.1 (fetched from NCBI) against contigs 01079, 01878, 02710 and 08084 and, for the first 70 nt of GU338867,
against the whole WBPS19 assembly; panel counts; the member table columns; figures `fig_read_depth_loci` and
`fig_family_stage_heatmap`.

Not verified:
- Gauci, Ito & Lightowlers 2006 and the full texts of Gauci & Lightowlers 2003, Bonay et al. 2002, Parkhouse et al.
  2008, González et al. 2007 and 2011, Mayta et al. 2007 (abstracts only, or none). In particular: whether a genomic
  Southern blot of *tsol18* was published, what the adhesion assays measured, and which residue 69 the vaccine
  construct has.
- That the published nested PCR for taeniasis targets Tso31: taken from the abstract of Vargas-Calla et al. 2019.
- Whether the egg-library fragments at the TSOL18 site are RNA or DNA.
- Whether GT892185-type and GT892870-type transcripts come from two gene copies or one; whether an upstream
  signal-peptide exon is used at L084 in oncospheres; RNA-seq read pairs linking the contigs were not examined.
- Quality and suitability of the genomic runs of other *Taenia* species (counts from SRA only).
- The other figures of the plan, the locus section (F9) and the orthology module, which other reviewers cover.
- I did not re-run any pipeline step.
