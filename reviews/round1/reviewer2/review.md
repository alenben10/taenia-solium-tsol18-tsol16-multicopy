# Referee report — Reviewer 2 (helminth molecular parasitology, host–parasite interaction, anti-cestode vaccines)

Study: "The *Taenia solium* adhesome, rebuilt around genes and loci" (branch `redesign`; results brief
`results/integrated/SYNTHESIS.md` and module outputs). Stage: complete analyses, no manuscript yet.
Scope of this report: biological validity, the oncosphere-antigen family, expression evidence, translational
claims, framing, data description. Comparative-genomics methods and reproducibility are left to the other reviewers
except where they change a biological conclusion.

---

## 1. Summary and overall recommendation

The authors replaced a 2024 BLASTX-HSP count ("228,995 adhesion HSPs", "abundant lectins", "adhesion GPCRs as
targets") by a gene-level census (356 permissive / 163 strict "adhesome" genes), a comparative analysis over 15 gene
sets, a dedicated analysis of the taeniid oncosphere-antigen FnIII family (OAF: TSOL18, TSOL16, TSO45, Tso31, EG95
relatives), re-quantification of all 33 public *T. solium* RNA-seq runs, and a transparent candidate ranking.

The corrective part is sound and unusually honest: the claim-by-claim table (§5 of the brief), the sensitivity
table for Tier 1 and the limitations section are better than most published work in this field. The TSOL18
re-annotation (3 exons, 130 aa, supported by thousands of spliced reads) is correct and useful.

The biological frame is the weak part, and three things need to change before a manuscript is written:

1. **"Adhesome" as used here is the parasite's own cell–cell / cell–matrix machinery, not its host-attachment
   machinery.** The families that parasitologists regard as the taeniid host interface (GP50 family, tetraspanins
   including T24, the 8-kDa/"Taeniidae antigen" family, Kunitz inhibitors, cathepsins, Ag5, paramyosin, enolase,
   annexins, fasciclins, glypicans/syndecan) are all outside it — I checked each in the master table. The headline
   "the one lineage-specific innovation is the OAF" is therefore true only *inside a list of 22 pre-chosen families*.
2. **The egg evidence cannot carry a stage criterion.** "Egg-detected" (TPM ≥ 1 in one library) corresponds to a
   median of about 2 reads. For the OAF loci other than TSOL18 the "egg expression" is unspliced coverage: of 18
   loci called egg-expressed, only TSOL18 has spliced-read support for its curated introns. At the two other loci with
   real splice evidence (TsM_000120000, TsM_000334200) the reads support the *existing WBPS* intron, not the curated
   model that the master table substitutes for it.
3. **Several statements about the antigens are wrong or incomplete against the literature** (adhesion data exist for
   HP6/TSA-18 and TSOL18; oncosphere-specific transcription of TSOL18/TSOL16 was shown in 2006; non-oncosphere
   expression of family members was shown in *T. ovis* in 1997 and *E. granulosus* in 2004; two *tsol16* genes are
   published; "TSO45-4B" is a splice-variant name, not a gene name).

**Recommendation: major revision of the study design before writing; the work is publishable after that.** The most
compelling honest paper is a family-centred one (OAF census, corrected models, cross-species oncosphere expression,
structure), with the adhesion-family census and the 2024 correction as a compact first section — not an "adhesome"
paper with the OAF as its punchline. Target after the additions in §7: *PLOS Neglected Tropical Diseases* or
*Parasites & Vectors*; *International Journal for Parasitology* is realistic if the cross-species oncosphere
expression (A1) and the read-based variation/copy-number analysis (A2) are added.

### Verdict on the planned headline claims

| Planned claim (brief §6) | Verdict |
|---|---|
| Headline: "modest, typical flatworm repertoire … the one lineage-specific innovation is the OAF … the only adhesion-type genes that are secreted/surface, without host homologues, lineage-restricted and egg-expressed" | **Reject as worded.** Accept: "among 22 predefined adhesion-domain families, only the OAF is expanded in Taeniidae". "One lineage-specific innovation" ignores GP50, tetraspanins, 8-kDa antigens (expanded per Tsai 2013 / Wang 2016, and excluded here by definition). "Egg-expressed" is supported for a minority. |
| 1. Adhesome not expanded in Taeniidae | **Accept**, if "adhesome" is defined as the parasite's metazoan adhesion-domain repertoire and not presented as host-attachment machinery. |
| 2. OAF is the only Taeniidae-specific expansion; absent outside Taeniidae | **Accept if** (a) scoped to the predefined families, (b) more non-taeniid cyclophyllideans are searched (*Dipylidium*, *Moniezia*, *H. diminuta/nana*), (c) the relation to the oncA-like group is resolved (it is an oncosphere antigen too, and egg-specific in *T. solium*). |
| 3. Lectins and adhesion GPCRs depleted, shared with parasitic flatworms | **Accept** as a correction of the 2024 draft; low novelty; drop "depleted relative to hosts" as a finding. |
| 4. No adhesion gene is a near-copy of a host protein; parasite-specific adhesion genes are the OAF | **Accept the numbers; reject the wording** "no host homologue" (FnIII-fold proteins are by definition homologous to host FnIII; jackhmmer from TSOL18 reaches human/pig FnIII at iteration 2 in the authors' own test) and any mimicry inference. |
| 5. Prioritisation returns only OAF members (Tier 1 = 14) | **Reject as a prioritisation.** It is a rediscovery by construction (the authors say so). Accept as a descriptive table once C5 is replaced by defensible stage evidence (A1) and the fragment/pseudogene entries are removed. |
| TSOL18 egg-specific; curated 130-aa model; WBPS and GenBank models wrong | **Accept.** Expression is confirmatory (Gauci et al. 2006); the annotation correction is new. |
| TSOL18/TSOL16 "single-copy and invariant" | **TSOL18: accept as confirmatory.** **TSOL16 single-copy: reject** — two *tsol16* genes are published and the authors' own text says the second is collapsed. |
| "9/15 WBPS OAF models have wrong exon boundaries" | **Unsupported as stated.** "Wrong" means "differs from our homology model". RNA-seq validates the curated model only at TSOL18 and contradicts it at two loci. |
| Family "not uniformly oncosphere-restricted" | **Accept if** shown with spliced reads in the good cyst libraries (it can be: TsM_001033600 has 160–240 TPM in cysts/scolex). Confirmatory at family level (*T. ovis* 1997; *E. granulosus* 2004), new for *T. solium*. |

---

## 2. Major concerns

### M1. The concept "adhesome" is not delimited in a way that answers the biological question

The brief's question is which adhesion proteins are "surface-exposed, lineage-specific … and expressed in the
invasive stages". The method is a list of metazoan adhesion domains (cadherin, Ig, FnIII, EGF, collagen, laminin,
integrin, catenins, vinculin/talin …). Two different things are being called by one word:

* In cell biology "adhesome" means the protein network of the organism's own adhesion sites (integrin adhesome,
  cadherin adhesome), including intracellular adaptors. 9 "junction-cytoplasmic" genes are in the strict set on this
  logic. That is the tapeworm's tissue architecture: tegument-to-basal-lamina anchoring, muscle attachment in
  suckers and rostellum, neural wiring (protocadherins, IgCAMs).
* In infection biology it means adhesins that bind host tissue. For taeniids the stages that touch host tissue are
  the activated oncosphere (hooks plus penetration-gland secretions, minutes to hours), the cysticercus
  (tegument/glycocalyx in host tissue, months to years) and the scolex of the adult (mechanical attachment by suckers
  and rostellar hooks, plus tegument contact).

91 classical CAMs, 22 ECM genes and 9 cytoplasmic junction genes say nothing about the second meaning, and a
non-genomic reader will take "217 surface candidates" as 217 candidate host-binding proteins. "Surface candidate"
here means "adhesion-type domain predicted extracellular", which for a cadherin in a neuron or a collagen in the
basal lamina is not the host interface. In a syncytial tegument the host-facing surface is the apical tegumental
membrane and its glycocalyx; nothing in the pipeline distinguishes that from any other extracellular location.

What I checked (WBPS19 gene set, Pfam table in `results/domains/`, master table; GP50 by blastp of Q6XR71):

| Known host-interface molecule / family | Genes in *T. solium* WBPS19 | In adhesome | Note |
|---|---|---|---|
| Tetraspanins (PF00335; T24 diagnostic antigen, TSP vaccine candidates in *Echinococcus*/schistosomes) | 38 | 0 | Tsai 2013: expanded in tapeworms (30–36 copies). Two are egg-only (TsM_000025400: 263 TPM egg, 0 elsewhere; TsM_000331400). |
| GP50 family (GPI-anchored diagnostic glycoprotein; TSES33/38 adult homologues) | 23 (blastp E ≤ 1e-10) | 0 | Expanded in Taeniidae (Tsai 2013; Wang 2016). Stage-specific members: TsM_001046700 and TsM_000277700 are egg-only (210 and 111 TPM); TsM_000313800 (98.9 % id. to GP50) is cyst-specific (673 TPM). In *E. multilocularis* GP50 isoforms dominate activated oncospheres (Huang 2016). |
| "Taeniidae antigen" / 8-kDa family (PF05596) | 11 | 0 | Metacestode diagnostic antigens. |
| Kunitz inhibitors (PF00014) | 26 | 1 | TsM_000647700 is secreted and egg-specific (398 / 2,122 TPM; 0 in cysts). |
| Cathepsin L/B (PF00112) | 10 | 0 | Two procathepsin L genes are egg-specific (TsM_000968800 390 TPM, TsM_000404200 276 TPM); oncosphere E/S peptidase activity is published (J Parasitol 2007;93:727). |
| Fasciclin (PF02469), glypican, syndecan, CD36 | 3 / 3 / 1 / 5 | 0 | Fasciclin and syndecan/glypican are bona fide adhesion molecules; their absence from the family list is an omission, not a decision. |
| Paramyosin (collagen/C1q-binding), enolase (plasminogen-binding), annexins, 14-3-3 | 2–13 each | 0 | Moonlighting host-binding proteins; found in the activated-oncosphere proteome (Santivañez 2010). |
| Ag5 (trypsin-fold + adhesive motif), integrin α | — | integrins 5 in | The 2010 oncosphere proteome named Ag5, integrin α-7 precursor and AAE as its adhesion candidates. |

I am not asking for all of these to be relabelled "adhesion". I am asking for the paper to say explicitly what the
term covers, and not to draw conclusions ("the one lineage-specific innovation", "parasite-specific adhesion genes
are essentially the OAF") that only hold because the comparators were never in the list.

*Requested:* (i) rename the object: "adhesion-domain repertoire" or "cell-adhesion gene families" for the census;
keep "host-interface candidates" for a separate, expression- and secretion-defined set; (ii) add a host-interface
comparator panel (the families in the table above) run through the same per-species counting, so the OAF expansion
can be ranked against GP50, tetraspanins and the 8-kDa family; (iii) add fasciclin, syndecan, glypican to the
config or state why they are excluded. *Cost:* the Pfam/InterPro tables already exist for all 15 sets; a few hours.

### M2. The adhesion frame hides the egg-specific secreted repertoire it was meant to find

I listed genes with ≥ 10 TPM in both egg libraries and < 2 TPM in every one of the 31 cyst libraries: 123 genes.
Only 11 are in the adhesome (5 OAF members, 3 oncA-like, 3 others). With the looser rule (≥ 10 TPM in either egg
library): 500 genes, 27 with a DeepSig signal peptide, of which 20 are outside the adhesome. Examples:

* **TsM_000027300** — 99 aa, signal peptide, Taenia-specific, no host hit; 8,897 / 6,161 TPM in eggs, < 1 in cysts.
  It is the most abundant egg-specific transcript in the data set, about three times TSOL18. Acidic, Tyr/Asp-rich.
* **TsM_001234300** — 102 aa, signal peptide, Ser/Thr-rich (mucin-like), C-terminal hydrophobic tail of the
  GPI-signal type; Taenia-specific; egg-only.
* **TsM_000522700** (207 aa, Cys/Gly-rich, cestode-specific; 736 / 816 TPM), **TsM_000187100**, **TsM_000140700 /
  TsM_000367600** (paralogous pair), **TsM_000647700** (Kunitz), a GLIPR1-like CAP protein (TsM_000342900).
* **TsM_000235800** — 81 aa: signal-peptide exon, short exon, GPI-tail exon; 1,843 / 2,158 TPM in eggs, 0 in
  cysts. It hits the OAF45W profile (my hmmsearch: E = 3.5e-7; the authors' table: 2.6e-4, class "other"). This is
  the architecture of the published TSO45-1C transcript (55 aa: signal peptide plus C-terminus, both FnIII exons
  skipped; AF267122). Meanwhile the 58-aa gene TsM_000308000, with the same architecture, *is* a canonical member and
  sits in Tier 1. The family rule treats two equivalent genes oppositely, and one of the highest egg-specific
  transcripts in the genome falls through.

A vaccinologist or a diagnostics developer would want exactly this list. It is cheap, it does not depend on a
domain prior, and it puts the OAF in context: is the OAF the dominant secreted egg-specific family, or one of
several? *Requested:* an unbiased "egg-specific and predicted secreted/GPI" table for the whole gene set, with
family assignment, lineage class and orthologue expression (A1). *Cost:* hours.

### M3. The egg libraries cannot support criterion C5, and most "egg expression" of OAF loci is unspliced coverage

* `egg_detected` = TPM ≥ 1 in ≥ 1 of 2 libraries. Genes with 1 ≤ TPM < 2 have a median of 2.2–2.4 assigned reads.
  43 % of all genes pass; the overlap between the two libraries is 1,728 of 5,335 genes (Jaccard 0.32). This
  criterion is close to a coin with a known bias, and the brief already shows it is the one that moves Tier 1 from
  8 to 24 genes.
* In the contamination screen about 17 % of read pairs map to the parasite genome outside gene models against
  0.5 % on mRNA — a 30 : 1 ratio. Whatever this is (genomic DNA carried through SMART-Seq2 from whole eggs,
  unannotated or unspliced transcripts, repeats), an "exon-RPM ≥ 1" threshold has no calibrated background.
  1 RPM is about 20 fragments.
* From `rnaseq_locus_support.tsv`: 18 WBPS OAF loci have > 1 exon-RPM in an egg library. 14 of them have introns in
  the curated model. Spliced reads supporting the curated introns: TSOL18 5,217; all others ≤ 5. Fig. C shows what
  the coverage is: at TSOL16A a hump over exon 1 and 400 bp of intron 1 plus 3'-UTR signal, nothing on the FnIII
  exon; at TsM_001089600 and TsM_000794200 an unspliced plateau running through exon 1, intron 1 and exon 2 or
  upstream of the gene. These patterns are compatible with a 3'-biased library of a genuinely expressed gene in
  some cases (TSOL16 has 299 spliced reads on a 3'-UTR intron), but they are not evidence of the curated mRNA.
* Tso31 has zero reads. The native Tso31 protein was purified from *T. solium* oncospheres and micro-sequenced
  (Mayta et al. 2007), so its absence here shows that these stool-egg libraries are not a usable proxy for the
  activated oncosphere, the stage from which every TSO45/TSOL cDNA was cloned ("activated oncosphere" in the
  GenBank titles).

Consequences: "16/34 OAF members have egg transcript evidence", "18 loci egg-expressed", and the egg column of
Tier 1 should not be reported at face value. Tier 1 currently contains TsM_001033500 (no egg reads at all; passes
on a "mixed" activation response, max 9 TPM), TsM_001089500 (1.1 TPM in one library; 0.05 exon-RPM),
TsM_000819700 (1.9 TPM in one library, and a probable pseudogene), TsM_000794200 (probable pseudogene) and
TsM_000308000 (58 aa).

*Requested:* (i) calibrate against an empirical null: exon-sized windows in intergenic sequence, per library; report
loci above the 99th percentile; (ii) require spliced reads or 3'-UTR-anchored reads consistent with the gene's
strand and structure, and say which; (iii) move the stage criterion to orthologue evidence from real oncosphere
libraries (A1); (iv) state plainly that eggs from stool contain non-activated oncospheres of unknown maturity and
that the antigen cDNAs came from hatched, activated oncospheres. *Cost:* (i)–(ii) half a day with the existing BAMs.

### M4. "Curated" gene models replace WBPS models that the RNA-seq supports

`rnaseq_intron_support.tsv`, egg libraries:

| Locus / gene | Curated intron(s): spliced reads | WBPS19 intron(s): spliced reads |
|---|---|---|
| L050 TSOL18 (TsM_000390400) | 37 + 1,789 and 360 + 3,031 | shifted acceptor: 0 |
| L084 TsM_000120000 | 1810–2222: 1; 2538–4194: 0 | 2005–2222: 11 + 425 |
| L060 TsM_000334200 | 5228–7035: 0; 7351–7764: 0 | 7351–7569: 7 + 329 |

At TsM_000120000 and TsM_000334200 the WBPS C-terminal exon (…GGSALSSAISMVVFACMAVFFA, a typical 45W-type
GPI-signal tail) is supported by hundreds of spliced reads. The homology model replaces it by a different
C-terminus with no read support (…DFSSVEDVQFEIPSCCNSNHVTSACRKLRNGK). The master table uses the "curated" protein
for both (`model_used = module10_curated`), calls the WBPS model `wrong_exon_boundaries`, and both genes are in
Tier 1 with topology and GPI calls derived from the unsupported model. The most likely true product is signal
peptide (curated 5' exon, plausibly unread because of 3' bias) + FnIII + GPI tail (WBPS 3' exon), i.e. neither model.

More generally, this family is the textbook case of alternative splicing in cestodes: three splice forms of
TSO45-1 and two of TSO45-5 (A = 253 aa, B = 152 aa with one FnIII exon skipped, C = 55 aa with both skipped; Gauci &
Lightowlers 2001), and four cDNA variants from one Tso31 gene (Mayta 2007). A one-model-per-locus homology
curation, scored against annotation as "correct / wrong", cannot represent that, and some "wrong exon boundaries"
may be annotated isoforms.

*Requested:* define the curated tier by evidence: (a) cDNA- or spliced-read-supported, (b) homology only. Use
homology-only models for locus counting, not to overrule an RNA-supported annotation. Re-assess the 15 loci with
all 33 libraries (the cyst libraries are deep and clean, and several members are cyst-expressed), and with the
*T. solium* ESTs (EL740221–EL763490 and the rest of dbEST) by spliced alignment. Report "9/15 differ from a
homology model; n validated by RNA" instead of "9/15 wrong". *Cost:* 1–2 days (HISAT2 BAMs for the cyst libraries
were made only for 8 M pairs of three libraries).

### M5. Statements about the antigens that are wrong or incomplete against the literature

1. **"Adhesive function of OAF proteins is not shown … no functional data"** (brief §5). Published adhesion data
   exist: recombinant HP6-Tsag/TSA-18 was characterised as a secreted oncosphere adhesion molecule (Bonay et al.
   2002, Mol Biochem Parasitol 121:269), and recombinant TSOL18/HP6-Tsol "functions as an adhesion molecule"
   (Parkhouse et al. 2008, Parasitol Res 102:921 — a paper the module-10 summary cites only for its sequence). The
   correct statement is: cell-adhesion activity of the recombinant 18-kDa antigen has been reported by one group
   for two species; it has not been reported for TSOL16, TSO45, Tso31 or EG95; the native function of the family
   remains undefined (Korhonen et al. 2022 say the same for EG95). The authors' consortium also has a quantitative
   oncosphere adhesion assay (Infect Immun 2007;75:5158; J Immunol Methods 2012;376:89) in which serum and laminin
   increase adhesion — this is the natural place to cite and, ideally, to test a candidate.
2. **Localisation.** TSOL18 and TSOL16 are in penetration-gland type 2 cells, TSOL45 mainly in type 1 cells, and "no
   positive staining was observed on the surface of non-activated or recently activated oncospheres" (Jabbar et al.
   2010). The predicted "surface candidate" label for these proteins should read "secreted (penetration-gland
   product)". This matters for the adhesion story: a gland product released during invasion can still mediate
   attachment, but it is not a surface adhesin by the available evidence.
3. **TSOL18/TSOL16 egg/oncosphere specificity is not new.** Gauci et al. 2006 (Exp Parasitol 113:272) showed by
   RT-PCR that TSOL18 and TSOL16 mRNAs are oncosphere-specific and absent from the metacestode. The RNA-seq result
   for TSOL18 is a clean confirmation; say so.
4. **Family members outside the oncosphere are not new at family level.** *T. ovis* ToW3S is expressed in early
   cysticerci (Waterkeyn et al. 1997); variant *eg95* genes are transcribed outside the oncosphere (Chow et al.
   2004). The *T. solium* observation is new and worth showing properly.
5. **TSOL16 is not single-copy.** Two *tsol16* genes are published (Gauci & Lightowlers 2003). One assembled locus
   in four collapsed assemblies is not evidence for one gene; the text in module 10 says this, the claim list does
   not.
6. **TSOL18 conservation** was established by Gauci, Ito & Lightowlers 2006 (title: conservation "among genetically
   variant isolates"), González et al. 2011 (6 *T. solium* isolates) and Parkhouse 2008 (Venezuela). Four assemblies
   from two parasites add little. The relevant contrast, which the brief does not mention, is that TSA-18 of
   *T. saginata* has two genotypes differing by 21 amino acids, mostly in the FnIII exon (González 2011), and that
   EG95 varies between *E. granulosus* genotypes with antigenic consequences (Chow 2008; Alvarez Rojas 2013).
7. **Nomenclature.** "TSO45-4B" is the 152-aa splice variant transcript (AF267119) of gene TSO45-4; the gene record
   AF267124 is "TSO45-4B (TSO45-4) gene". Calling the 252-aa two-FnIII product "TSO45-4B" is wrong; it would be a
   "4A"-type product, which was not among the cloned transcripts. The vaccine antigens are TSOL18, TSOL16 and
   TSOL45-1A (protein names); the genes/transcripts are TSO45-n; Tso31 is a different laboratory's name for a
   45W-type protein. Fix one convention and add a synonym table (HP6-Tsol = TSOL18; TSA-18 = HP6-Tsag; TSA-9 =
   Ts45W; To45W/To16/To18; Tm16/Tm18; TPO18).
8. **oncA.** oncA and oncB were both cloned as *T. taeniaeformis* oncosphere antigens recognised by protective
   fraction-II antisera (Cougle et al. 1991). Excluding the oncA-like group from a family called "oncosphere-antigen
   family" while keeping oncB is a naming problem, and the separation is a threshold on a continuum (Fig. S A/B: the
   oncA-like cloud abuts the OAF cloud; margins overlap between −10 and +10 bits). In *T. solium*, oncA-like genes
   are among the most egg-specific in the genome (TsM_000580600: 1,682 / 73 TPM; TsM_000574100: 631 / 33;
   TsM_000381700: 72 / 149; all ≈ 0 in cysts).

### M6. Taeniidae restriction, novelty, and what prior genome papers already did

* Prior family-level genomics: Olson et al. 2012 (Parasite Immunol 34:130) reviewed "the presence and composition of
  … the antigen B and EG95/45W families" in the first four tapeworm genomes (I could read only the abstract).
  Tsai et al. 2013 name EG95 only as a highly expressed antigen and report expansions of GP50 and tetraspanins.
  Wang et al. 2016 (*T. saginata*/*T. asiatica*) discuss GP50 duplication and mention EG95 only in a rate-asymmetry
  test. Li et al. 2018 (*T. multiceps*) report FnIII domains enriched among recent small-scale duplicates but no
  antigen-family analysis. Korhonen et al. 2022 localised the *Eg95* family in a chromosome-scale *E. granulosus*
  genome. Gauci et al. 2018 (Parasitology 145:807) showed that draft *E. granulosus* assemblies cannot be used to
  resolve the *eg95* family — the direct precedent for the authors' copy-number caveat, and it should be cited.
* So: a family-wide, explicitly thresholded census across seven taeniid genomes with a domain-level phylogeny has
  not, to my knowledge, been published. That is the new result. The individual statements about TSOL18, TSOL16,
  TSO45 and EG95 gene structure, FnIII content, GPI tails and tandem arrangement are confirmatory.
* "Absent outside Taeniidae" rests on *H. microstoma*, *M. corti* and *S. solidus*. The informative taxa are the
  other cyclophyllidean families: *Dipylidium caninum* (Dipylidiidae), *Moniezia expansa* (Anoplocephalidae;
  high-contiguity genome, Liu et al. 2021), *Hymenolepis diminuta*, *Rodentolepis nana*, and *Mesocestoides* is
  already in. *Requested:* run the same profile + margin rule on these. *Cost:* downloads plus a few hours.
* The 18-kDa clade, the 16-kDa clade and the two-domain 45W/Tso31 clade contain no *Echinococcus* sequence, and the
  EG95 clade contains *Taenia* members (*T. solium* L064, L076, L077, L122). This is the most interesting
  evolutionary statement in the study and it should be a main-text result: the three *Taenia* vaccine antigen types
  are not orthologues of EG95, and *T. solium* has uncharacterised EG95-type genes. It needs (i) the backbone caveat
  already written, and (ii) a check that it is not an alignment artefact of 96 columns — structure-guided alignment
  (A4) would help.

### M7. Isolate variation and copy number: the stated limitation is avoidable with public reads

The brief concludes that variation between isolates "cannot be resolved" and that copy number is "unresolved"
because only consensus assemblies were compared. Raw reads are public:

| Accession | Material (as labelled in SRA) | Size |
|---|---|---|
| SRR524725 (+ SRR522868–70) | Mexican genome project, Illumina paired + 454 | 9.3 Gb + 5.4 Gb |
| SRR646564 | "Taenia solium Huancayo", HiSeq 2000 | 26.8 Gb |
| SRR650708 | "Taenia solium Puno", HiSeq 2000 | 100.1 Gb |
| SRR644531 | "Taenia solium Huancayo", 454 | 1.7 Gb |
| SRR14668031 | Zambian proglottid, MiSeq (the "proglottid" run excluded from RNA-seq) | 1.0 Gb |

Mapping these to the WBPS assembly gives (i) read-backed SNVs and heterozygosity at every OAF locus in Mexican,
Peruvian and (thinly) Zambian material, with a proper error model instead of an assembly-vs-assembly "floor";
(ii) read depth at *tsol16*, the TSO45 loci and every OAF locus relative to single-copy flanks, which directly
tests collapse (two *tsol16* genes predict 2× depth; ≥ 5 TSO45 genes predict a multiple at the assembled copies);
(iii) phasing of the TSO45-1A/2A/3A/5A differences that the assemblies lack. This converts two "cannot be claimed"
items into results that matter for vaccine antigen conservation. *Cost:* about 140 Gb download; bwa-mem2 +
bcftools/mosdepth at 4 threads, roughly 1–2 days wall time (subsample SRR650708 to 40×).

It also answers a provenance problem (M9): reads carry their own labels.

### M8. Translational claims

* **Tier 1 is a rediscovery by design.** C1 admits a gene to the strict set either by a domain call or by "canonical
  antigen-family membership"; C3 and C4 are met by any taeniid-specific family; C2 is met by anything with a signal
  peptide. The brief says this in its last paragraph of F7; the claim list should not then present it as a
  prioritisation result. The honest statement is: "the ranking has no power to find anything except OAF members".
* **What a vaccinologist needs from the nine uncharacterised paralogues** is not the five criteria but: (i) is the
  gene intact in all isolates and what are its splice forms (M4, M7); (ii) is its orthologue transcribed in
  oncospheres and activated oncospheres of a species where that can be measured (A1); (iii) does it have a
  signal peptide and a complete FnIII domain (TSOL18 antibodies are conformational: Assana et al. 2010; so the fold
  must be intact); (iv) how similar is it to TSOL18/TSOL16/TSOL45-1A — a paralogue 60 % identical to TSOL45-1A is a
  cross-reactivity question, a 25 %-identical one is a new antigen; (v) is it conserved in *T. saginata* and
  *T. asiatica* (cross-protection, and diagnostics specificity) and in *T. hydatigena* (the cross-reacting pig
  parasite); (vi) surface-exposed, sequon-free epitope patches on a structural model. None of these is in the tier
  table; all are computable here.
* **TSOL45-1B** (one FnIII domain) and TSOL45-1A were tested with TSOL16 in pigs; only TSOL16 gave high protection
  in that trial (Gauci et al. 2012), whereas TSOL45-1A protected in earlier trials (Flisser et al. 2004). So
  family membership plus oncosphere expression does not predict protection. The paper must not imply it does.
* **C3 "no host homologue"** adds nothing for a pig vaccine already licensed and used at scale, and it is wrongly
  named (see verdict table). The shared-9-mer heuristic flags collagen Gly-X-Y repeats; drop it from the main text.
* **"Drug target"** should disappear entirely. Nothing here bears on druggability.
* **Do not claim:** adhesins; a role in attachment or invasion for any uncharacterised paralogue; vaccine
  candidacy; stage specificity beyond TSOL18; isolate invariance beyond the two parasites sampled; copy numbers;
  absence of mimicry; anything about the adult tapeworm (no adult data); anything about human neurocysticercosis
  control beyond the pig vaccine context.

### M9. Data description: provenance and labels

* **GCA_002221735.1** carries the isolate label "Puno/Huancayo" in NCBI Assembly (BioSample SAMN03144737);
  **GCA_002082475.1** is "Huancayo" (SAMN01840458). The source paper (PLoS Negl Trop Dis 2015;9:e0004316; BioProject
  PRJNA183343) describes: Huancayo = pooled cysticerci from one naturally infected **pig**; Puno = one proglottid of
  an adult tapeworm from **human** faeces; and a **hybrid** assembly from Puno 454 reads plus Huancayo Illumina
  reads. The brief's "pooled Peru … pools two worms" and "geographic claim not possible" should be replaced by this
  description, with three explicit consequences: the two Peruvian assemblies share reads and are not independent;
  the Huancayo material is a pool of cysts, each derived from a separate oncosphere, so it may contain more than one
  genotype; the SRA run labels (SRR650708 HiSeq = "Puno", SRR644531 454 = "Huancayo") do not match the paper's
  description of which platform was used for which specimen. Contig numbers in the paper (18,361; 7,979) differ
  from the deposited assemblies (17,123; 17,271). The submitting laboratory overlaps with the present authors; this
  should be settled from laboratory records and stated in Methods, not left as "inconsistent labels".
* **Egg libraries** (PRJNA733169): eggs from a human stool sample in Zambia; say so. African *T. solium* populations
  include both mitochondrial lineages; mapping to a Mexican reference is fine but the origin belongs in Table 1.
* **Cyst libraries:** vesicular cysts from pigs, racemose from human surgery (already noted), Chinese cysticercus
  n = 1; Peruvian pig cysts cultured in vitro for the "activation" series.
* **Stage terms.** "Activation" is used in the literature for oncospheres (hatching and activation by bile/enzymes)
  and by the 2025 data paper for cysts (scolex evagination). The brief's phrase "invasive (egg/oncosphere) or
  activating larval stages" will confuse readers. Use "egg (non-activated oncosphere inside the embryophore)",
  "activated oncosphere" (no data), "cysticercus, non-cultured", "cysticercus, evagination time course", "scolex" /
  "bladder wall".
* **Tsai et al. 2013** list the Mexican genome under PRJNA16816; WBPS serves it as PRJNA170813. Give both.
  The 2024 draft's "larval transcriptome (PRJNA170813)" error is correctly identified in the brief.

---

## 3. Minor concerns

1. Fig. C is the most convincing figure in the study for TSOL18 and the least convincing for everything else; as
   drawn it shows that the non-TSOL18 loci are not covered on their exons. Either add the cyst-library tracks and
   spliced-read arcs, or restrict the figure to TSOL18 and move the rest to a supplement with an explicit caption.
2. Fig. A (tree): tip colours are best-HMM labels that the text calls unreliable; colour by supported clade and
   species instead, collapse the unsupported backbone, and mark the vaccine antigens. As drawn a reader cannot find
   TSOL18.
3. Fig. B panel b1 will be read as copy number per isolate. Its message ("counts track assembly contiguity") should
   be in the title.
4. Fig. 1 heat map: add the comparator host-interface families (M1) below the adhesion families; the present figure
   makes the OAF row look unique partly because nothing comparable is plotted. It also still shows the superseded
   counts (40/53/65/72), as the figure plan notes.
5. Fig. 4 (expression heat map): columns from four studies with different chemistries are drawn on one colour scale.
   Separate panels per study, and replace salmon TPM by locus-level evidence for genes flagged unreliable.
6. The brief reports 18 oncA-like genes; the master table has 17 rows with `oaf_status = oncA_like_FnIII`. Reconcile.
7. TsM_000955400 (434 aa; FnIII × several; 8 kb downstream of TSOL18; 499 / 680 TPM in eggs, 0 in cysts; GenBank
   fuses it with TSOL18 as TSMEX_007196) is called generic FnIII and "Usherin". A TSOL18-adjacent, egg-specific,
   secreted multi-FnIII gene with a 29 %-identical N-terminal FnIII deserves a sentence and a place in the tree.
8. "C-type lectins depleted" — say which lectins remain (2 galectins, 4 CTLD proteins) and note that for helminths
   the relevant lectin biology is mostly host lectins reading parasite glycans; parasite lectin gene counts are a
   weak proxy for "lectin-mediated adhesion".
9. "Adhesome is 2.5× smaller than in hosts": vertebrate IgSF, cadherin and collagen expansions are well known;
   comparing against hosts tells the reader nothing about parasitism. Keep hosts as a methodological control only.
10. "Surface candidates: 96/217 egg-detected, no enrichment" is a null result from an uninformative variable; drop.
11. The signal-peptide calls rest on DeepSig and TMbed. For ~60 OAF proteins the SignalP 6 web server (free for
    academic use) and NetGPI can be run by hand in minutes; do so for the family, since SP/GPI status is central.
12. N-glycosylation sequons are reported for four proteins only; extend to all complete members (TSOL18 N73 lies in
    the FnIII domain; native antigens are glycosylated — Lightowlers et al. 2003).
13. dN/dS "not run": for the supported one-to-one clades (18-kDa: 7 tips; 16-kDa: 7 tips) a site-model test is
    feasible and relevant (TSA-18 has two divergent genotypes). Low priority.
14. Cite the activated-oncosphere proteome (Santivañez et al. 2010): TSOL18/TSOL45 were *not* detected there, which
    the authors of that paper attributed to low abundance. It is the only protein-level oncosphere data set for
    *T. solium* and bears on "highly expressed".
15. The 2026 references in the 2024 draft's Introduction (WHO 2026; two PLoS NTD 2026 papers) should be verified
    before reuse; I did not check them.

---

## 4. Novelty assessment

| Finding | Status | Prior work |
|---|---|---|
| Gene-level census of adhesion-domain families in *T. solium* and 11 other flatworms | New as a tabulation; modest interest | Tsai et al. 2013 (https://pubmed.ncbi.nlm.nih.gov/23485966/): tapeworm-specific domains on cadherin ectodomains, gene losses; IHGC 2019 (https://pubmed.ncbi.nlm.nih.gov/30397333/) |
| HSP counts mislead; lectins and aGPCRs not notable | Correction of an unpublished draft; a methods caution, not a finding | — |
| OAF proteins: signal peptide, one or two FnIII domains each on its own exon, GPI-type tail in 45W/EG95 types | Confirmatory | Lightowlers et al. 2003 (https://pubmed.ncbi.nlm.nih.gov/13678636/); Gauci & Lightowlers 2001 (https://pubmed.ncbi.nlm.nih.gov/11223124/), 2003 (PMID 12672528); Chow et al. 2001 (PMID 11704276); Waterkeyn et al. 1997 (https://pubmed.ncbi.nlm.nih.gov/9178269/) |
| Family-wide thresholded census in 7 taeniid genomes; most members are uncharacterised divergent paralogues | **New** (to my knowledge) | Partial: Olson et al. 2012 review (https://pubmed.ncbi.nlm.nih.gov/21793855/, abstract only read); Korhonen et al. 2022 for *Eg95* (https://pubmed.ncbi.nlm.nih.gov/35241789/); Li et al. 2018 FnIII among recent duplicates (https://pubmed.ncbi.nlm.nih.gov/29947776/) |
| 18-kDa, 16-kDa and 45W/Tso31 types have no *Echinococcus* orthologue; EG95 type present in *Taenia* | **New and interesting**; needs robustness checks | — |
| Draft assemblies collapse the family; copy number unresolved | Confirmatory, correctly cautious | Gauci et al. 2018 (https://pubmed.ncbi.nlm.nih.gov/29173204/) |
| TSOL18 single locus, 3 exons, conserved | Confirmatory | Gauci & Lightowlers 2003; Gauci, Ito & Lightowlers 2006 (https://pubmed.ncbi.nlm.nih.gov/16298439/); González et al. 2011 (https://pubmed.ncbi.nlm.nih.gov/21232558/); Parkhouse et al. 2008 (https://pubmed.ncbi.nlm.nih.gov/18214543/) |
| TSOL18 oncosphere/egg-specific | Confirmatory (first RNA-seq confirmation) | Gauci et al. 2006 (https://pubmed.ncbi.nlm.nih.gov/16510142/) |
| WBPS19 and GenBank TSOL18 models wrong (151 aa; 434-aa fusion) | **New**, small, useful; report to WormBase ParaSite | — |
| Some family members expressed in cysticerci/scolex | New for *T. solium*; confirmatory at family level | Waterkeyn et al. 1997; Chow et al. 2004 (https://pubmed.ncbi.nlm.nih.gov/15172227/) |
| OAF proteins as "adhesion-type" | Defensible **only** with citation of the HP6 adhesion data and the caveat that fold ≠ function | Bonay et al. 2002 (https://pubmed.ncbi.nlm.nih.gov/12034461/); Parkhouse et al. 2008; localisation: Jabbar et al. 2010 (https://pubmed.ncbi.nlm.nih.gov/20691020/) |
| Candidate tiers | Rediscovery | Flisser et al. 2004 (https://pubmed.ncbi.nlm.nih.gov/15322025/); Gauci et al. 2012 (https://pubmed.ncbi.nlm.nih.gov/22521850/) |

Is "adhesion-type" defensible? The FnIII fold was first proposed for these antigens from a sequence motif
(Kyngdon et al. 2006, https://pubmed.ncbi.nlm.nih.gov/16629704/); TSOL18 has no Pfam-GA or InterPro signature (the
authors' own positive-control table). FnIII is among the most promiscuous folds in metazoa: cytokine receptors,
titin, phosphatases. Use "FnIII-like oncosphere antigens"; report the published adhesion activity of HP6/TSOL18 as
what it is; do not transfer it to the family.

---

## 5. What I verified

From the repository (read-only; pandas, blastp and hmmsearch at ≤ 2 threads):

* Master table: 392 rows, 356 adhesome genes, 163 strict; Tier 1 = 14, all OAF. Reproduced.
* Membership of host-interface families in the adhesome (table in M1), from `results/domains/tsol_wbps.pfam.tsv`,
  the GenBank product names via the validated crosswalk, and blastp of GP50 (Q6XR71) against the WBPS proteome.
* Egg-specific gene lists from `results/expression/salmon_gene_tpm.tsv` (123 strict, 500 loose; adhesome overlap
  11 and 33), signal peptides from `data/topology/deepsig/tsol_wbps.deepsig.gff3`.
* Read support behind `egg_detected` from `salmon_gene_counts.tsv` (median 2.2–2.4 reads at 1 ≤ TPM < 2; 1,728 genes
  ≥ 1 TPM in both libraries, 5,335 in either) and `qc_summary.tsv`.
* Spliced-read support per locus from `rnaseq_locus_support.tsv` and `rnaseq_intron_support.tsv` (M3, M4).
* hmmsearch of `OAF_subfamilies.hmm` against 17 egg-specific secreted proteins (only TsM_000235800 hits).
* All figures named in the figure plan that exist as PNG in `results/antigen_family/` and
  `results/adhesome/figures/` (tree, locus map, gene structures, variant map, specificity, family heat map,
  architecture schematics, expression heat map).
* 2024 draft Introduction and Discussion.

From the literature (PubMed abstracts via E-utilities; PMC full text where stated): every paper cited with a URL in
§4 and in M5; Santivañez et al. 2010 and Huang et al. 2016, Tsai et al. 2013, Wang et al. 2016 by PMC full text;
Li et al. 2018 by the journal page (truncated); the 2015 Peruvian genome paper by the journal page; SRA and
Assembly records by E-utilities (accessions in A1 and M7).

Could not verify: see §8.

---

## 6. The pending section (genome-wide translated search and locus calling): what it must deliver to matter

As designed it searches four assemblies against a library built from the same adhesion families. Biologically it
can deliver three things; it should be judged against them, and it should not be given main-text space for more.

1. **A closing control on the 2024 numbers**: loci per family per assembly next to the 2024 HSP counts, in one
   table. That is the one result a reader of the correction needs.
2. **Sensitivity against the gene-level census**: what fraction of the 356 genes (and of the 37 positive controls)
   is recovered as loci, and how many high-confidence loci have no gene model, per family. If the unannotated loci
   are almost all OAF fragments (as module 10 suggests), say so in one sentence.
3. **Presence/absence across assemblies** — only with the caveats of M9 (two Peruvian assemblies share reads; the
   Mexican pair is one isolate). Differences between assemblies must be called assembly differences. The 2024
   draft's reading of such differences as "intraspecific diversity" must not return through this door; M7 is the
   right tool for isolate differences.

What it cannot deliver with the present library is the thing most worth finding: host-interface loci outside the
adhesion list (GP50-type, tetraspanins, 8-kDa, the egg-specific secreted orphans of M2). If the search is being
re-run anyway, adding those families to the self/control set would make the locus calling biologically useful.

---

## 7. Additions that would most strengthen the paper (in priority order)

**A1. Stage assignment through orthologues, using real oncosphere RNA-seq from related taeniids** (highest value).
No *T. solium* oncosphere library exists, but the genomes of these species are already in the study:

| Species | BioProject / runs | Stages |
|---|---|---|
| *T. multiceps* (chromosome-level; 67 OAF members) | PRJNA307624: SRR5032914 (oncospheres; activated per Li et al. 2018), SRR5032913 (adult), SRR5032912 / SRR5032915 / SRR5032917 (scolex–neck, immature–mature, gravid proglottids), SRR5032916 (protoscoleces), SRR5032918 (cyst wall); Li et al. 2021, Front Vet Sci 8:677045 | oncosphere, coenurus, adult regions (n = 1 each) |
| *E. multilocularis* | DRA003058 / PRJDB3524: DRR030365–DRR030369; Huang et al. 2016 (https://pubmed.ncbi.nlm.nih.gov/27092774/) | non-activated oncospheres (×2), activated oncospheres, 4-week and cultured metacestodes. Published result: EG95-type genes EmuJ_000328500 and EmuJ_000710400 at 4,000–11,000 RPKM in oncospheres; EmuJ_000368620 induced from 17–40 to 6,843 RPKM on activation; EmuJ_000368610 silent |
| *E. granulosus* G1 (the WBPS PRJNA754835 assembly used here) | SRR15522578 (oncosphere), SRR15522579 (adult) | n = 1 each |
| *H. microstoma* | PRJNA637398: SRR11928941, SRR11928942, SRR11928949, SRR11928950 (oncospheres ×4) | for the oncA-like group and non-OAF egg genes |

Quantify with the pipeline already built, restricted to OAF members, oncA-like genes and the M1/M2 comparator
families; transfer to *T. solium* through the supported tree clades (not HMM labels). This gives each *T. solium*
paralogue an "orthologue expressed in oncosphere / activated oncosphere / metacestode / adult" call from libraries
that are not 98 % bacteria, includes the adult stage that *T. solium* lacks, and tests whether activation switches
members on, as in *E. multilocularis*. *Cost:* about 16 runs, 60–100 Gb; salmon + HISAT2 at 4 threads, about one
day. *Caveat to state:* n = 1 per stage in two species; orthology of divergent paralogues is uncertain.

**A2. Read-based variation and copy number at OAF loci from public WGS** (M7). 1–2 days.

**A3. Unbiased egg-specific secreted set and host-interface comparator families** (M1, M2). Hours.

**A4. Structure.** Predict structures for the ~34 members plus oncA-like and TsM_000955400 (ColabFold or ESMFold on
the GPU; < 300 aa each; under an hour of GPU time), search PDB/AFDB with Foldseek to show the FnIII fold where
sequence profiles fail (TSOL18 has no InterPro hit), build a structure-guided alignment for the tree, and map
(i) the Kyngdon 2006 linear epitopes, (ii) N-glycosylation sequons, (iii) paralogue- and species-conserved surface
patches (TSOL18 vs TSA-18 / TASI18 / To18; TSOL16 vs To16). This is what turns "nine uncharacterised paralogues"
into something a vaccine group can use. About one day including figures.

**A5. Evidence-tiered gene models and isoforms at the OAF loci** (M4). Align all 33 libraries (the reads falling on
the OAF and oncA-like loci with their flanks are enough) and the *T. solium* ESTs (EL740221–EL763490 and the rest of
dbEST) with a spliced aligner. For each locus report every junction with its read count per library, the isoforms
these imply, and an evidence class: cDNA-supported, spliced-read-supported, or homology only. Restore the
read-supported 3' exons at TsM_000120000 and TsM_000334200 and test the hybrid model proposed in M4. Two results
come out: a model set that other groups can use, and the cyst/scolex-expressed members shown with spliced reads.
1–2 days.

**A6. Calibrated egg evidence** (M3). Per egg library: the read-count distribution in exon-sized intergenic windows
as the null; the loci above its 99th percentile; and for each OAF locus the kind of read that supports it (spliced;
3'-UTR-anchored and consistent with the gene's structure; unspliced only). This one table replaces "egg-detected"
and "egg exon-RPM ≥ 1" wherever they are used. Half a day with the existing BAMs.

**A7. The Taeniidae boundary in other cyclophyllideans** (M6). The same profile + margin rule on the gene sets and
genomes of *Dipylidium caninum*, *Moniezia expansa*, *Hymenolepis diminuta* and *Rodentolepis nana*, with the
oncA-like group and the A3 comparator families counted in the same sets. Reviewer 1 asks for wider species sampling
on methodological grounds; one download and one run serve both requests. Report the outcome as "not detected in",
with the list of genomes. Downloads plus a few hours.

**A8. A conservation table for every *T. solium* member** (M8). One row per member, built from the alignments of A4
and the orthologue sets of A1 and A7: signal peptide and FnIII domain(s) complete or not; identity to TSOL18, TSOL16
and TSOL45-1A over the FnIII domain(s); presence and identity of the orthologue in *T. saginata*, *T. asiatica* and
*T. hydatigena* (the last is a new download); number and position of N-glycosylation sequons; read-backed variant
sites from A2; evidence class of the gene model from A5; orthologue stage call from A1. This table replaces the
tiers. One day once A1, A2, A4 and A5 exist.

**A9. Provenance and nomenclature tables** (M9, M5 item 7). (i) Table 1 with, for every assembly and every read set:
host, stage, locality, number of specimens, platform, accession and the paper that describes it. The Peruvian
assemblies are to be resolved from laboratory records. When A2 is run, the allele-frequency spectrum of each read set
(one diploid worm against a pool of cysts) gives an independent, if not conclusive, check on which specimen each run
came from. (ii) A synonym table for the antigens (protein, gene, transcript and laboratory names with GenBank
accessions), applied to every table and figure. Half a day of desk work; no computation beyond A2.

**A10. Protein-level cross-check** (optional). The only protein-level oncosphere data set for *T. solium*
(Santivañez et al. 2010) did not detect TSOL18 or TSOL45. If raw spectra from that or a later *T. solium* proteome
study are deposited — I did not check — a re-search against the A5 models and the egg-specific secreted set of M2
would be cheap. If they are not, the paper is cited (minor concern 14) and the matter rests there.

A1–A4 add results. A5, A6 and A9 are corrections the manuscript needs whatever else is done; they stand late in the
list only because they add less that is new. A7 and A8 follow from the others. Selection tests, synteny of the
tandem arrays and family-agnostic clustering are for Reviewer 1 to specify and are not repeated here. In total:
about 200–240 Gb of downloads (A1, A2) and roughly two working weeks. The mapping steps should be scheduled after
the pending genome-wide search has finished.

---

## 8. What I could not verify

**Re-check at completion.** Before sections 7 (from A5) to 10 and `points.tsv` were written, these numbers of M1–M4
and §3 were derived again from the repository files, and all were reproduced: master-table counts (392 rows, 356
permissive, 163 strict, 17 rows with `oaf_status = oncA_like_FnIII`); gene counts and adhesome membership for
PF00335, PF05596, PF00014, PF00112 and PF02469; the egg-specific lists (123 genes, 11 in the adhesome; 500 genes,
33 in the adhesome); egg and cyst TPM of TsM_000027300, TsM_000235800, TsM_000647700, TsM_000580600, TsM_000955400
and TsM_001033600; 1,728 genes ≥ 1 TPM in both egg libraries and 5,335 in either; spliced-read counts at L050, L084
and L060; 18 loci above 1 exon-RPM in an egg library, 14 of them with curated introns, and no locus other than TSOL18
with more than 5 spliced reads on curated introns; 16.6–17.7 % of screened egg read pairs on the genome outside
gene models against 0.51–0.56 % on mRNA; and the egg values of the five Tier-1 genes criticised in M3. One figure
needs a qualifier: the "263 TPM egg" given in the M1 table for the tetraspanin TsM_000025400 is the mean of two
discordant libraries (6 and 519 TPM); the gene is below 0.5 TPM in every cyst library, so "egg-only" stands. The
literature was not read again at that point.

**Literature.**

* Olson et al. 2012: abstract only. Whether that review already gives a family-wide count of EG95/45W-type genes in
  the first four tapeworm genomes decides how "new" the census is; the authors must read it.
* Li et al. 2018: the journal page was truncated. The 2015 Peruvian genome paper: journal page only.
* All other papers were checked at the level of the PubMed abstract, except the four read in full (§5). Details that
  go beyond an abstract should be confirmed in the full text before the authors rely on my wording: the sentence
  quoted from Jabbar et al. 2010 and the gland-cell types; what the adhesion assays of Bonay et al. 2002 and
  Parkhouse et al. 2008 measured (cells, controls); the 21-residue difference between the TSA-18 genotypes and the
  number of isolates in González et al. 2011; the lengths of the TSO45 splice variants and the assignment of
  AF267119, AF267122 and AF267124; the protection results of Flisser et al. 2004 and Gauci et al. 2012.
* Not listed in §5 as checked: Mayta et al. 2007 (M3, M4), Assana et al. 2010 (M8), J Parasitol
  2007;93:727 (M1), Liu et al. 2021 (M6) and Li et al. 2021 (A1). Statements resting on them need a citation check.
* The novelty statements of §4 and M6 rest on a targeted search, not a systematic one. Genome papers other than
  those named in M6 (for example those of *T. hydatigena* and *T. pisiformis*) were not examined.
* The 2026 references of the 2024 draft (minor concern 15), and whether that draft was ever posted as a preprint.

**Public data records.**

* The run accessions, labels and sizes in M7 and A1 come from SRA/ENA metadata. No run was downloaded. Not checked:
  the stage labels (including "activated" for the *T. multiceps* oncospheres), library type and strandedness, read
  quality, the number of specimens behind each WGS run, and whether SRR15522578/SRR15522579 come from the isolate of
  the assembly used here. The download sizes and run times are estimates.
* Which reads built which Peruvian assembly (M9). The conflict between the paper and the SRA labels cannot be
  settled from public records. The statement that the submitting laboratory overlaps with the present authors was
  not confirmed with the authors.
* Availability, accessions and annotation quality of the genomes requested in A7 and A8 (*D. caninum*, *M. expansa*,
  *H. diminuta*, *R. nana*, *T. hydatigena*).
* Whether any raw proteomics data for *T. solium* are public (A10).

**Analyses in this report.**

* The GP50 count (23 genes) is a blastp count from one query at one threshold, not a curated family. The fasciclin,
  glypican, syndecan and CD36 counts are Pfam or product-name counts.
* Signal peptides in M2 are DeepSig calls only. The "GPI-type" C-terminal tails in M2 and M4 are descriptions of the
  sequence; no GPI-predictor output is given for them.
* The origin of the ~17 % of egg read pairs that map outside gene models. Three explanations are offered in M3; none
  was tested.
* The coverage patterns described in M3 were read from Fig. C and the two support tables, not from the alignments.
* The product proposed in M4 for TsM_000120000 and TsM_000334200 (signal-peptide exon + FnIII + GPI-tail exon) is an
  inference. No read or cDNA links the three parts.
* Whether TsM_000235800 and TsM_000308000 are independent genes or terminal exons of neighbouring TSO45-type genes.
* The *E. multilocularis* expression values in A1 are quoted from Huang et al. 2016, not recomputed, and their
  orthology to particular *T. solium* members is not established. Nothing in A1–A10 was run.
* No structure was predicted. That Foldseek will recover an FnIII fold for TSOL18 is an expectation.
* No pipeline step was re-run (salmon, HISAT2, profile building, OrthoFinder, tree). The locus-level results are
  pending and could not be reviewed (§6).
* Journal fit in §9 is my judgement; I did not check current scope statements or article types.

---

## 9. Recommended framing, title direction and target journals

### What the results support as they stand

With no new analysis, and after the corrections of M1, M3–M5, M8 and M9, five results can be written up:

1. A gene-level census of adhesion-domain families in *T. solium* and 11 other flatworms: 356 permissive and 163
   strict genes, an ordinary repertoire for a flatworm, not expanded in Taeniidae, with few lectins and adhesion
   GPCRs as in other parasitic flatworms.
2. A thresholded census of the oncosphere-antigen family in seven taeniid gene sets and genomes: 15–67 annotated
   members per species, none detected in the non-taeniid genomes searched, most of them uncharacterised divergent
   paralogues.
3. Clade content: the 18-kDa, 16-kDa and 45W/Tso31 types have no *Echinococcus* member, and EG95-type genes are
   present in *Taenia*, including four loci in *T. solium* (with the backbone caveat).
4. The corrected TSOL18 gene model (3 exons, 130 aa; both public annotations are wrong) and the RNA-seq confirmation
   of its egg-specific expression.
5. Negative results, stated as such: draft assemblies collapse the family; copy number and isolate variation cannot
   be read from assemblies; the egg libraries do not support stage calls for members other than TSOL18.

They do not support, as they stand: the stage of expression of any member other than TSOL18, a copy number, a
statement on isolate variation, a function, or a ranking of candidates.

### Framing

The question of the brief (§1: which adhesion proteins are surface-exposed, lineage-specific and expressed in the
invasive stages) cannot be answered with these data, and a paper that asks it will be judged against it. The data
can answer a narrower question: *what is the complement of oncosphere-antigen-type genes in* T. solium *and the
other Taeniidae, which of them are intact and correctly modelled, where are they expressed, and how do they relate
to the antigens in the licensed vaccine?* I recommend a family-centred paper in this order:

1. Adhesion-domain census, short, as background, with the host-interface comparator panel (A3). Its message: among
   adhesion-domain families only this one is expanded in Taeniidae, and this is how the expansion compares with
   GP50, tetraspanins and the 8-kDa family.
2. Family census and clade structure; EG95-type genes in *Taenia*.
3. Gene models and isoforms with their evidence class (A5); the TSOL18 correction.
4. Expression: TSOL18 in eggs as a confirmation; cyst-expressed members shown with spliced reads; orthologue
   expression in oncospheres, activated oncospheres and adults (A1); the egg-specific secreted set (A3) as context.
5. Variation and copy number from reads (A2).
6. Structure and conservation (A4, A8).
7. Discussion: what is published on function (adhesion activity of the recombinant 18-kDa antigen; penetration-gland
   localisation) and what is unknown. No candidate claims.

The 2024 draft should not organise the paper. As far as I can tell it was never published, so readers have nothing
to be corrected about. One Methods paragraph and a supplementary table (the claim-by-claim table of the brief) are
enough; the general point, that HSP counts scale with database family size and not with gene content, takes one
sentence.

Vocabulary to fix before writing: "adhesion-domain repertoire" for the census ("adhesome" may be defined once in the
text in its cell-biological sense, and kept out of the title and abstract); "FnIII-like oncosphere antigens" for the
family; "secreted penetration-gland product" for TSOL18, TSOL16 and TSOL45; "predicted secreted or GPI-anchored" for
uncharacterised members; "not detected" in place of "absent"; "assembled loci" in place of "copies".

### Title direction

The title should name the family and the taxon and describe what was done. It should not name a function.

* As the results stand: "The oncosphere-antigen gene family of *Taenia solium* and other Taeniidae: a gene-level
  census and a corrected TSOL18 gene model".
* After A1–A5: "The oncosphere-antigen FnIII-like family of the Taeniidae: gene complement, corrected gene models,
  stage of expression and variation of the *Taenia solium* vaccine antigens and their paralogues".
* If the census must be in the title: "Cell-adhesion domain families and the oncosphere-antigen family of *Taenia
  solium*: a gene-level census".

Words to keep out of the title and abstract: adhesome (in the host-attachment sense), arsenal, redundant, reveals,
driving host attachment, adhesins, vaccine or drug targets, novel candidates, invariant, single-copy.

### Target journals

| State of the work | Realistic target | Reason |
|---|---|---|
| As it stands, text corrections only (M1, M3–M5, M8, M9) | *Parasitology Research*, *Molecular and Biochemical Parasitology*, *BMC Genomics* | A descriptive census and an annotation correction. No stage, variation or structural data; the main biological result rests on annotation. |
| Plus A3, A5, A6, A9 (about one week; no large download) | *Parasites & Vectors* | Evidence-tiered models, the family placed in the egg-specific secreted repertoire, clean provenance. |
| Plus A1 or A2, and A4 | *PLOS Neglected Tropical Diseases* | Stage or conservation data on the family behind the TSOL18 vaccine concern the readers of that journal directly. |
| Plus A1 and A2 | *International Journal for Parasitology* | As in §1. |

Not realistic: general or genome journals (no new genome, no experiment) and vaccine journals (no immunological
data). From the editor's chair, a computational paper with a functional title and no functional data is at risk
before review at PLOS NTD or IJP, and referees from the vaccine field will raise every item of M5 on first reading.
The framing above removes both risks at no cost in content.

Whatever the journal: report the TSOL18 model error to WormBase ParaSite, and deposit the evidence-tiered models
(Reviewer 3 covers deposits).

---

## 10. What the paper should not claim

This extends the last bullet of M8. Each row gives the claim to avoid, the section with the reason, and the
statement the data allow.

| Do not claim | Why | What can be said |
|---|---|---|
| That the census describes host-attachment machinery; that the 217 "surface candidates" are candidate host-binding proteins | M1 | "Adhesion-domain repertoire"; "n genes with an adhesion-type domain predicted extracellular". |
| "The one lineage-specific innovation"; "the only Taeniidae-specific expansion" (unscoped) | M1, M6: GP50, tetraspanins and the 8-kDa family were never in the list | "Among 22 predefined adhesion-domain families, only the OAF is expanded in Taeniidae"; after A3, its rank among host-interface families. |
| "Absent outside Taeniidae" | M6 | "Not detected in the n non-taeniid genomes searched", named. |
| That OAF proteins are adhesins, or that an uncharacterised paralogue acts in attachment or invasion. Equally, that no functional data exist | M5 item 1; §4 | "Cell-adhesion activity has been reported for the recombinant 18-kDa antigen of two species by one group; the native function of the family is undefined." |
| "Surface" for TSOL18, TSOL16 or TSOL45 | M5 item 2 | "Secreted penetration-gland products" (Jabbar et al. 2010); for other members, "predicted secreted or GPI-anchored". |
| "No host homologue"; absence or presence of molecular mimicry | M8; verdict table | "No host hit at E ≤ 1e-5 at sequence level"; the fold is FnIII-like. |
| Egg or oncosphere expression of members other than TSOL18 from the *T. solium* data ("16/34", "18 loci"); stage specificity beyond TSOL18; absence of expression from zero egg reads (Tso31) | M3 | "TSOL18 is egg-specific in RNA-seq, confirming Gauci et al. 2006"; TSOL16 in one library through a 3'-UTR intron; the rest from orthologues after A1. |
| Novelty for: oncosphere-specific transcription of TSOL18/TSOL16; TSOL18 conservation; non-oncosphere expression of family members at family level; FnIII content, GPI tails, tandem arrangement; collapse of the family in draft assemblies | M5 items 3, 4, 6; M6; §4 | "Confirms", with the citation; "new for *T. solium*" where that is the case. |
| "9/15 WBPS models are wrong"; a curated model as a correction where no RNA supports it | M4 | "n models differ from a homology model; n are validated by cDNA or spliced reads." |
| TSOL16 single-copy; any copy number; fewer members in *T. solium* than in other *Taenia* | M5 item 5; M7 | "Assembled loci", as lower bounds; depth-based estimates after A2. |
| Isolate invariance or geographic variation; differences between assemblies as differences between isolates; "pools two worms" | M5 item 6; M7; M9; §6 | Before A2, nothing beyond the published TSOL18 data. |
| A prioritisation or ranking; vaccine candidacy of any paralogue; that family membership or oncosphere expression predicts protection; drug targets | M8 | A descriptive table of members (A8). |
| That TSOL18, TSOL16 or TSOL45 are "EG95 homologues" in the sense of orthologues; the name "TSO45-4B" for the 252-aa product | M6; M5 item 7 | The three *Taenia* types and EG95 are separate clades of one family; names as in GenBank. |
| Anything about the adult tapeworm or the activated oncosphere of *T. solium*; anything about control of human neurocysticercosis beyond the pig-vaccine context | M8: no data | Orthologue data from other taeniids after A1, labelled as such. |
| "Depleted relative to hosts", "2.5× smaller than in hosts" as findings about parasitism; lectin gene counts as a measure of lectin-mediated adhesion | Minor concerns 8, 9 | Hosts as a methodological control; lectins and adhesion GPCRs "few, as in other parasitic flatworms". |

A practical test for the draft: any sentence that needs one of the words adhesin, surface, target, candidate, absent,
invariant or single-copy should be checked against this table.

---

## Companion file

`points.tsv` in this directory lists the 52 actionable points of this report (R2-01 to R2-52), one per row. Severity
is given per point, not per section. Where a point touches one made by Reviewer 1 or Reviewer 3, the row names it
(R1-01, R1-06, R1-08, R1-19, R1-20, R1-21, R1-23, R1-28 to R1-36, R1-38, R1-39; R3-16, R3-17).

| Section of this report | Points |
|---|---|
| M1 | R2-01 to R2-04 |
| M2 | R2-05, R2-06 |
| M3 | R2-07 to R2-10 |
| M4 | R2-11 to R2-13 |
| M5 (items 1–8) | R2-14 to R2-20 (items 3 and 4 share R2-16) |
| M6 | R2-21 to R2-23 |
| M7 | R2-24 |
| M8 | R2-25 to R2-28 |
| M9 | R2-29 to R2-32 |
| §3, minor concerns 1–15 | R2-33 to R2-47, in the same order |
| §6 | R2-48, R2-49 |
| A1 | R2-50 |
| A2 | R2-24 |
| A3 | R2-03, R2-05 |
| A4 | R2-51 |
| A5 | R2-11 to R2-13 |
| A6 | R2-07, R2-08 |
| A7 | R2-22 |
| A8 | R2-26 |
| A9 | R2-19, R2-29 to R2-32 |
| A10 | R2-52 |