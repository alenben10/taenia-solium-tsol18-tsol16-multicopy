# B — Nomenclature and literature (S2-09, S2-10, S2-18, S2-02, R2-44), round 2

## Numbers first

| item | count |
|---|---|
| names in the curated input `config/nomenclature_synonyms_curated.tsv` | 46 (19 protein, 16 transcript, 7 gene, 3 family name, 1 laboratory synonym) |
| names in the generated `nomenclature_synonyms.tsv` | 48 (2 derived only, 35 derived + curated, 11 curated only) |
| accession marks in the curated file | 108: **72 verified_locally**, **19 verified_online_2026-12-12**, **17 not_verified** |
| literature facts (`config/literature_facts.tsv`) | 22 rows: 8 rows whose leading level is `full_text_read` (11 rows cite at least one full text), 14 `abstract_read`, 2 rows that also carry `bibliographic_record_checked`; **0 rows `quoted_from_referee_not_checked`** |
| published experimental results (`config/published_experimental_results.tsv`) | 8 `gene_id` rows (4 with published trials, 4 "none published") |
| literature records downloaded | 107 files, 1.6 MB, under `data/literature_r2/` (101 HTTP 200, 5 HTTP 500, 1 HTTP 403; all refusals kept and renamed) |
| wording rules | 19 (W1–W9 kept, W2 replaced, W3 rewritten, W10–W19 new) |

Every accession marked `verified_locally` is checked by the generator against the file it names; every
`verified_online_<date>` mark must point at a downloaded record under `data/literature_r2/`. A curated name
without a `reference_verification_level`, with a level outside the vocabulary, without a primary reference, a
duplicate name, a missing required name or a false accession claim makes `e07` exit with a message.

## Table locations

* `config/nomenclature_synonyms_curated.tsv` + `config/nomenclature_synonyms_curated.README.md` (curated input).
* `config/literature_facts.tsv` → copied by `e07` to `results/integrated/gene_models/nomenclature_literature_facts.tsv`.
* `config/published_experimental_results.tsv` (joined into the member table by the other agent's script).
* `results/integrated/gene_models/nomenclature_synonyms.tsv` (merged), `nomenclature_wording_rules.tsv`,
  `nomenclature_label_occurrences.tsv`, `label_TsM_001089500.tsv` (unchanged logic).
* `data/literature_r2/` with `MANIFEST.tsv` (URL, retrieval time, HTTP status, size, md5) and `README.md`.

## (a) Localisation — LF01, LF02, LF03

**Jabbar et al. 2010** (Parasite Immunol 32(9-10):684-695, PMID 20691020, DOI 10.1111/j.1365-3024.2010.01230.x) —
`abstract_read`; **no open-access full text** (no PMCID in Europe PMC; the Crossref abstract is identical to
PubMed's). Established: in non-activated oncospheres TSA9 and TSOL45 are primarily in the cytoplasm of the
penetration gland type 1 cell with less intense staining in the quadri-nucleate type 2 cell; TSA18, TSOL16 and
TSOL18 are predominantly in the type 2 cell; in activated oncospheres that had escaped the oncospheral membrane
the antigens "other than TSA9" were in both the gland cells and throughout the parenchyma; TSOL16 and TSOL18
co-localise in the type 2 cell of oncospheres that had not escaped the membrane; "No positive staining was
observed on the surface of nonactivated or recently activated oncospheres". Method: immunohistochemistry and
immunofluorescence with confocal microscopy. **Not obtainable**: time points, and which further oncosphere states
were examined beyond "nonactivated", "within the oncospheral membrane", "recently activated" and "activated,
escaped" (full text paywalled).

**Martínez-Ocaña et al. 2011** (Parasit Vectors 4:3, PMID 21211050, PMC3024966) — `full_text_read`. TSOL18 and
TSOL45-1A "on the surface of T. solium oncospheres and not in tapeworms or cysticerci". Material and method,
which the referee's summary does not carry: oncospheres from gravid proglottids of **two human carriers from
Honduras**, freed with 10 % sodium hypochlorite and activated 45 min in artificial intestinal fluid; sections and
oncospheres **fixed in methanol-acetone, permeabilised with 0.2 % Triton X-100 and treated with pronase E**
before incubation with **purified IgG from the pigs vaccinated in Flisser et al. 2004** (not sera) and FITC
anti-pig IgG; adult scolex-neck, immature and mature proglottids (hamster model) and cysticerci of a naturally
infected pig negative. The authors themselves note that in T. ovis the homologues are in gland cells of freshly
hatched oncospheres and that a surface-like pattern appeared in oncospheres cultured for 7 days.

**Rule W2 as written** (replaces the one-sided round-1 rule): penetration-gland products in non-activated
oncospheres (TSOL18/TSOL16 predominantly type 2, TSOL45 mainly type 1; parenchyma-wide after escape from the
membrane; no surface staining of non-activated or recently activated oncospheres; Jabbar et al. 2010); staining
of the surface of activated oncospheres, and nothing in adults or cysticerci, reported by another group
(Martínez-Ocaña et al. 2011, on fixed and permeabilised preparations with IgG of vaccinated pigs); the location
at the time of antibody attack is unresolved.

Departures from the round-1 statement: the round-1 rule said "**secreted** penetration-gland products" — neither
paper shows secretion, so "secreted" is gone; it cited Jabbar only; and it is now explicit that the second
report's preparations were permeabilised, which is the reason the two results are not simply contradictory.

## (b) Adhesion — LF04, LF05

* **Parkhouse et al. 2008** (Parasitol Res 102(5):921-926, PMID 18214543) — `abstract_read`: the recombinant
  T. solium protein "functions as an adhesion molecule"; no full text, so **what was assayed (which cells, which
  substrate) could not be established**.
* **González et al. 2007** (Parasitol Res 100(3):519-528, PMID 17048003) — `abstract_read`: "These domains are
  presumably responsible for the demonstrated cell adhesion ... and the acronym TAF (Taenia adhesion family) is
  proposed", for Ts45W, Ts45S and Ts45W/2 of *T. saginata*. The assay itself is not in the abstract.
* **Bonay et al. 2002** (Mol Biochem Parasitol 121(2):269-273, PMID 12034461) — `bibliographic_record_checked`
  only: **no abstract in PubMed and none in Crossref**. Its title is "Genomic and functional characterisation of a
  secreted antigen of Taenia saginata oncospheres". **Therefore no adhesion result can be attributed to this
  paper in our text**; the referee's literature table lists it under adhesion, which I could not verify at any
  level. The sentence cites González 2007 and Parkhouse 2008 only, and cites Bonay 2002 separately as the genomic
  and functional characterisation of the T. saginata 18-kDa secreted antigen.

Sentence as adopted (rule W18): "cell adhesion of recombinant 18-kDa and 45W-type proteins was reported by one
group (González et al. 2007; Parkhouse et al. 2008); it is not independently confirmed and the function of the
native proteins is unknown." All three papers come from the Parkhouse / Gárate / Harrison group. Nothing was
assayed on native protein in any abstract read.

## (c) Two tsol16 genes — LF06

Gauci & Lightowlers 2003 (PMID 12672528, `abstract_read`): "Two closely related tsol16 genes were cloned from the
T. solium genome. Their corresponding transcripts were cloned from T. solium oncospheres." Gauci et al. 2012
(PMC3383989, `full_text_read`, Methods 2.1): TSOL16A and TSOL16B are two cDNAs that "differed at two positions in
their predicted amino acid sequences"; **TSOL16A was selected for the vaccine construct "since the substituted
amino acids were identical in sequence to To16 from T. ovis"**, and the construct lacks the 16 N-terminal
residues of the predicted secretory signal. Referee and triage wording confirmed in full: the study confirms, it
does not re-interpret (rule W13).

## (d) Which residue 69 the vaccine construct carries — LF07: **not established — for the owner**

What the public records have at residue 69 of the 130-aa precursor (local translations,
`data/antigen_family/refseqs/published_proteins.faa`; the four T. solium 18K records differ from the cDNA at
**exactly this one position**):

| record | residue 69 |
|---|---|
| GenBank AF017788.1 (cDNA, Gauci et al. 1998) and UniProt O96346 | **Y** |
| GenBank KY270461.2 "vaccine antigen (TSOL18) gene" (same laboratory, submitted 2016/2017) | **H** |
| GenBank AM774400.1 (HP6-Tsol, Parkhouse et al. 2008, Venezuelan worm) | H |
| GenBank HQ318713.1 (T. solium isolate 65, González et al. 2011) | H |

No public source I could read states the sequence of the registered vaccine (TSOL18 / "Cysvax") construct. What
Flisser et al. 2004 (full text) does say: the construct was PCR-amplified from "the TSOL18 cDNA (8)" — reference
8 is Gauci et al. 1998, whose cDNA is deposited as AF017788 — encoding "amino acids 17 to 130", with the primers
given; **neither primer covers codon 69** and residue 69 is never mentioned. So the 2004 trial construct derives
from the clone deposited with Y69, while the record the same laboratory later titled "vaccine antigen (TSOL18)
gene" carries H69. Gauci, Ito & Lightowlers 2006 ("Conservation of the vaccine antigen gene, TSOL18, among
genetically variant isolates") has no abstract in PubMed and was not read. Numbering note: position 69 counts
from the initiator Met; after removal of the 16-residue signal peptide used in all constructs the same residue is
53. A third-party epitope paper (PMC3124692) uses AF017788, i.e. the Y69 form, but says nothing about the
construct. Rule W14 therefore forbids any statement about which residue the vaccine carries.

## (e) Published immunisation results — LF08–LF12, and `config/published_experimental_results.tsv`

**Flisser et al. 2004** (PMC517464, `full_text_read`; both XML endpoints refuse this article, the PMC article page
was read) — Table 1, protection = % reduction of the group mean against the control group of the same trial,
Mann-Whitney:

* trial 1 (Mexico, 40,000 eggs): controls 167/206/234/262/415 (mean 256.8); TSOL18 all five pigs 0 → **100 %,
  P < 0.01**; TSOL45-1A 28/51/151/193/258 (mean 136.2) → **47 % lower, not significant, and the pigs raised no
  detectable antibody to the vaccine protein**; TSOL18+TSOL45-1A → 94.7 %, P < 0.01.
* trial 2 (Mexico, 9,000 eggs, two control groups = 12 pigs): TSOL18 **99.5 %** (one non-viable lesion in one
  pig), TSOL45-1A **97.1 %**, both P < 0.01.
* trial 3 (Cameroon, 5,000 Ecuadorian eggs): TSOL18 **100 %, P < 0.05**.

Difference from the referee / triage wording: "TSOL18 and TSOL45-1A protective (Flisser et al. 2004)" hides that
TSOL45-1A failed in trial 1 and was tested in two of the three trials; the member-table row carries the
per-trial values, n and significance.

**Gauci et al. 2012** (PMC3383989, `full_text_read`, Table 1): TSOL16 **99.8 %, P = 0.008**; TSOL45-1A **97.9 %,
P = 0.087 (not significant at the paper's own two-tailed threshold of P < 0.01)**; TSOL45-1B **18.8 %, P > 0.99**;
5 pigs per group, challenge with the eggs of a single gravid proglottid. The referee's values are confirmed
exactly, including P = 0.087. TSOL45-1B is the form lacking exon II, i.e. the 152-aa B-type product.

**Mayta et al. 2007** (PMC2082053, `full_text_read`, Table 1): 8 pigs rGST-Tso31 and **4** rGST controls; "only
two pigs were completely protected. However, one of them had degenerated cysticerci"; medians 861 vs 2348;
**P = 0.0894** (the abstract rounds to 0.09). SMART: two FnIII domains (aa 30-110, 127-208) and a **transmembrane
domain (aa 233-252)**; the discussion only says the protein "might be anchored in the cell membrane".
Differences from the referee's summary: the control group is 4 pigs, not 8, and one of the two "protected" pigs
carried degenerated cysts.

**Gauci & Lightowlers 2001** (PMID 11223124, `abstract_read`) confirms the GPI reading: the TSO45 proteins have
"a hydrophobic carboxy terminal sequence characteristic of GPI-anchored proteins"; Chow et al. 2001 describe the
same motif for EG95. Both are predictions → rule W11: "C-terminal hydrophobic segment, predicted GPI-anchor
signal; neither anchoring mode (GPI or transmembrane) has been shown experimentally."

Context rows: EG95 protects sheep (mean 96-98 %, Lightowlers et al. 1996, PMID 9226681); To45W gave "significant,
although not complete, immunity" (Johnson et al. 1989 — **no percentage is given**); TSA-9 + TSA-18 gave "up to
99.8 %" in cattle (Lightowlers et al. 1996, PMID 8948322); Assana et al. 2010: the protective antibody response
to TSOL18 is directed against conformational epitopes.

## (f) Stage statements — LF14–LF21

* Gauci et al. 2006 (PMID 16510142, `abstract_read`): RT-PCR and Southern blotting; stage-specific expression in
  the oncosphere; "**apparent** absence" of TSOL18 in the metacestode (the hedge is the paper's own).
* Waterkeyn et al. 1997 (PMID 9178269, `abstract_read`): all six 45W genes expressed during the life cycle,
  transcription correlated with egg embryogenesis and increased in activated eggs; "One family member, ToW3S, was
  expressed in the early larvae (cysticercus) stages". **ToW3S has no GenBank record**: an NCBI nuccore search for
  T. ovis ToW3S/W3S/ToW3 returned 0 hits on 2026-12-12; only ToW4, ToW5/7, ToW6 and the W1/2 transcript are
  deposited.
* Lundström et al. 2010 (PMC3006133, `full_text_read`, XML on disk): library "constructed from polyA+ selected
  mRNA from 1.75g cysticerci isolated from muscle of a naturally infected Peruvian pig"; Table 2: contig 491 HP6
  protein 39 ESTs (0.83 %), contig 492 "45W antigen ToW5/7 [Taenia ovis]/Tsol15" 40 ESTs (0.86 %), contig 478
  Tso31d 21 ESTs (0.45 %); Tsol15 is "a novel **proposed** surface protein with homology to T. ovis 45W antigen,
  ToW5/7 ... predicted to be 15 kDa ... (GenBank accession number, GU338867)" — a BLAST hit plus a predicted
  signal peptide, no experiment. Rule W17 carries this hedge and the L084 identity.
* Cougle et al. 1991 (PMID 2052033, `abstract_read`): oncA → the 62-kDa oncosphere antigen, oncB → the 34- and
  25-kDa antigens; distinct genes at low copy number. oncA is itself an oncosphere antigen (rule W10).
* Chow et al. 2001 (PMID 11704276, `abstract_read`): at least seven eg95 genes, one a pseudogene, four encoding an
  identical protein and all four expressed in the oncosphere; Gauci et al. 2018: draft assemblies cannot map them.
* González et al. 2011 (PMID 21232558, `abstract_read`): 23 T. saginata, 13 T. asiatica, 6 T. solium isolates; two
  TSA18 genotypes, 96 % DNA identity, 21 substitutions mainly in exon 2; **TASI18** is the paper's name for the
  T. asiatica gene; TSOL18 conserved among T. solium isolates.
* Mayta et al. 2007 / Vargas-Calla et al. 2019 (`full_text_read` / `abstract_read`): one Tso31 gene with four
  cDNAs, no sequence differences between clones; identical in 10 Peruvian T. solium, amplifies from T. multiceps,
  8.1 % difference. The referee's unverified point "the published nested PCR targets Tso31" **is** stated in the
  abstract of Mayta et al. 2008 (PMID 17989190) — now verified.

## Nomenclature additions (S2-09)

New names that round 1 lacked: **Tsol15** (GU338867.1, with the L084 identity and the paper's hedge), **TAF
(Taenia adhesion family)** as the earlier family name with its three T. saginata genes, **ToW3S** (with the
explicit statement that no accession exists), **TASI18** (HQ318712.1 — the only T. asiatica 18-kDa record in
nuccore), **Ts45W / Ts45S / Ts45W/2** (deposited under the clone names tovis13, tovis32, tovis7; the mapping
Ts45W = tovis13 (997 bp) and Ts45S = tovis32 (1004 bp) is **inferred from the lengths in the abstract**, not
stated), **Tso31** and **Tso31a-j (MK421576-MK421585** — these are *specimen* labels of partial gene fragments
from Vargas-Calla et al. 2019, not splice variants; their record translations are 27-28 aa), **eg95 gene
family**, **TSOL45**, and the two family names of this paper. `TSA-9 (Ts45W)` keeps its round-1 spelling but its
note now warns that TSA-9 and Ts45W are names from different laboratories and different clones. `TPO18` is
flagged: no publication was found that uses the name for KC337291.1 / M4QSH9.

## Corrected and new wording rules (`nomenclature_wording_rules.tsv`)

W2 replaced (both camps, see (a)). W3 no longer prescribes "no host hit at E <= 1e-5": it now allows only "no
adhesion-domain gene has high identity to a host protein over its full length (0 genes)" and forbids the E-value
class counts, the "no host homologue" fractions and the shared-peptide flag (triage S3-10). New: W10 family names
(two named groups, TAF once, the oncA sentence), W11 anchoring ("predicted GPI-anchor signal", neither mode
shown), W12 "predicted" before every topology term, W13 TSOL16B ("a copy carrying the two coding differences of
TSOL16B", confirms the two genes, never "re-interpreted"), W14 H69Y per ruling 5 plus the unestablished vaccine
residue, W15 never "restored" models, W16 "42 annotated gene models" never "42 genes", W17 Tsol15, W18 adhesion,
W19 the R2-44 statement.

## R2-44 statement (verbatim for the writers)

No family-wide sequon column is made (triage ruling R2-44, superseded by S1-13): no claim uses it and it invites
over-reading. The only descriptive item kept is the position of N73 relative to H69 on the TSOL18 model, and it
belongs to the structure team (S1-13), as an optional supplementary panel, described and not interpreted.

## Files created / changed

Created: `config/nomenclature_synonyms_curated.tsv`, `config/nomenclature_synonyms_curated.README.md`,
`config/literature_facts.tsv`, `config/published_experimental_results.tsv`,
`results/integrated/gene_models/nomenclature_literature_facts.tsv`, `data/literature_r2/` (107 records +
`MANIFEST.tsv` + `README.md`), this report.
Changed: `workflow/11_integration/gene_models/e07_nomenclature.py` (curated merge, validation, literature-fact
copy, new wording rules), `workflow/11_integration/gene_models/tests/test_gene_models.py` (5 new tests; the
forbidden-word test now exempts `nomenclature_synonyms.tsv` and `nomenclature_literature_facts.tsv`, which quote
"surface" from the sources by design), and the regenerated `nomenclature_synonyms.tsv`,
`nomenclature_wording_rules.tsv`, `nomenclature_label_occurrences.tsv`.

Run: `python3 workflow/11_integration/gene_models/e07_nomenclature.py` in env `adhesome`, one thread,
`nice -n 10`, first with `WPE_OUT=<scratch>` and finally into the real directory. **Only `nomenclature_*` files
changed** (md5 of all 48 result files compared before and after). The diff of
`nomenclature_label_occurrences.tsv` is only line-number shifts in `results/antigen_family/SUMMARY.md`, which
another team is rewriting, plus one new "unclear_check_by_hand" line there.

Tests: `workflow/11_integration/gene_models/tests/test_gene_models.py` 24/24 pass (including the 5 new ones);
`workflow/11_integration/tests/test_numbers_lint.py` 28/28 pass. `test_r2_gene_models.py` has 11 failures that
are **not mine**: they test `R2_GENE_MODELS_REPORT.md`, `family_member_table.tsv`, `r2_*` tables and key numbers,
which the other agent is regenerating right now (e.g. `test_wording_rules` trips on the word "restored" in their
report). None of them touches a `nomenclature_*` or `config/` file of mine.

## Open points, substitutions, unverified

1. **Vaccine-construct residue 69: not established** (see (d)). The owner must decide whether to say anything.
2. **Bonay et al. 2002**: no abstract anywhere; the adhesion result the referee attributes to it is unverified at
   any level, and our text does not use it for adhesion.
3. **Jabbar et al. 2010**: abstract only (no open access). Time points and the full list of oncosphere states are
   not established.
4. González et al. 2007, González et al. 2011, Gauci & Lightowlers 2003, Parkhouse et al. 2008, Waterkeyn 1995 and
   1997, Cougle 1991, Chow 2001, Johnson 1989, Lightowlers 1996 (both), Gauci 2006, Gauci 2008, Gauci 2013 and
   Gauci 2018: abstract level only (all paywalled); Benítez 1996, Bonay 2002 and Gauci, Ito & Lightowlers 2006
   have no abstract at all (bibliographic record only).
5. **Ts45W / Ts45S mapping to tovis13 / tovis32 is inferred** from the cDNA lengths given in the abstract.
6. **ToW3S has no accession**; **eg95 family-member accessions** of Chow et al. 2001 were not resolved (only
   AF134378.1 EG95-1 and AF359277.1 were checked); **EM95** has no primary publication identified.
7. `tsol_wbps:L119` is used as the `gene_id` of the gene-less TSO45-1-type locus row, as the brief prescribes; in
   `family_member_table.tsv` that row's `gene_id` is `NA` and the locus appears in `module10_loci`. **The joining
   script must map it** — worth one check.
8. `TsM_001033600` (cyst- and scolex-expressed) gets **no row**: it has no published name, and the rule is one row
   per published name. The member-table team should describe its transcript, not its protein (S2-18).
9. `TsM_000794200` (TSO45-type locus L014, probable pseudogene), `TsM_000203100` and `TsM_000819700` (Tso31-like)
   likewise get no row: their labels are module-10 labels, not published names.
10. Downloads: five Europe PMC `fullTextXML` requests returned HTTP 500 (PMC517464, PMC2082053, PMC3669159,
    PMC6980357, PMC2224258) and one Europe PMC PDF render returned 403; four of the five were recovered through
    NCBI PMC `efetch` and PMC517464 through its PMC article page. All kept and recorded in `MANIFEST.tsv`.
