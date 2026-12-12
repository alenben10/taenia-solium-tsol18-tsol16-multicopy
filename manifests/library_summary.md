# Protein reference library (02_library) - build summary

Generated 2026-12-11T18:40:39Z by `workflow/02_library/06_summary.py`. All numbers below are produced by the workflow; see `manifests/library_queries.tsv` for every REST query.

## Release

* UniProtKB release **2026_04** (release date 04-November-2026; pinned 2026-12-11T16:36:22Z; every response's `X-UniProt-Release` header checked against the pin).
* InterPro 111.0, Pfam 39.0 (signature checks: `manifests/library_signature_check.tsv`).
* UniProtKB size at this release: 154,222,205 entries (576,073 Swiss-Prot).

## Numbers at each step

| step | n |
|---|---|
| A: corrected name queries (all UniProtKB) | 836,859 |
| B: family Pfam signatures (route-B families only) | 1,662,737 |
| A u B | 2,025,265 |
| B restricted to Swiss-Prot u reference proteomes? | no (A u B <= 3,000,000; restriction would have kept 1,610,488 of B) |
| C: positive controls | 37 (1 already in A u B) |
| A u B u C | 2,025,301 |
| self set (taxid 6204; searched separately) | 318 |
| main library accessions (A u B u C minus taxid 6204) | 2,024,983 (1,640,701,943 residues) |
| unique sequences (nr100) | 1,966,162 (1,615,525,208 residues; 15,269 protected) |
| 90% identity representatives | 1,013,880 (688,216,066 residues) |
| 70% identity representatives | 627,922 (395,658,073 residues) |
| 50% identity representatives | 444,769 (268,904,741 residues) |

Route membership of main-library accessions: A 836,717; B 1,662,498; C 15. Exclusive combinations: A: 362,471, AB: 474,246, B: 1,188,251, BC: 1, C: 14.
Self set routes: A: 57, AB: 85, B: 154, C: 22.

Clustering: `mmseqs cluster` (MMseqs2 ae60ef6964f3de689139bcfe290d9fad18f70b06), hierarchical nr100 -> 90 -> 70 -> 50 % identity, coverage >= 0.8 of both sequences (`--cov-mode 0`), `--cluster-reassign 1`. Platyhelminthes sequences and route-C controls (15,269 unique sequences) are kept as singleton representatives at every level.

## Families

| family | tier | Pfam (route B if b_route=yes) | UniProtKB by Pfam | UniProtKB by name | library: domain | library: name | library: primary | c70: primary |
|---|---|---|---|---|---|---|---|---|
| taeniid_onco_antigen | core_adhesion | - | - | - | 0 | 19 | 15 | 15 |
| protocadherin | core_adhesion | PF08266;PF08374 | 35,029 | 35,142 | 35,018 | 35,093 | 37,113 | 5,429 |
| cadherin | core_adhesion | PF00028;PF01049 | 113,497 | 80,804 | 119,530 | 80,743 | 97,694 | 31,796 |
| integrin | core_adhesion | PF08441;PF00357;PF00362;PF07965;PF08725 | 32,802 | 46,966 | 37,377 | 46,818 | 50,765 | 10,266 |
| selectin | core_adhesion | - | - | 3,115 | 2,508 | 3,115 | 3,302 | 1,021 |
| adhesion_gpcr | core_adhesion | PF01825;PF16489 | 44,345 | 30,535 | 45,721 | 30,531 | 45,408 | 11,013 |
| icam | core_adhesion | PF03921 | 2,467 | 1,715 | 2,467 | 1,715 | 2,608 | 797 |
| claudin | core_adhesion | PF00822;PF13903 | 47,977 | 24,071 | 48,331 | 24,071 | 50,176 | 7,969 |
| laminin | core_adhesion | PF00055;PF00052;PF06008 | 28,414 | 27,131 | 28,645 | 27,119 | 36,836 | 10,353 |
| fibronectin_matrix | ecm | PF00039 | 3,871 | - | 4,072 | 2,906 | 4,162 | 392 |
| aggrecan_link | ecm | PF00193 | 14,083 | 1,860 | 14,096 | 1,860 | 14,480 | 2,787 |
| galectin | core_adhesion | PF00337 | 20,098 | 20,576 | 20,391 | 20,574 | 22,406 | 7,056 |
| lectin_ctype | core_adhesion | PF00059 | 111,294 | 66,974 | 120,118 | 66,972 | 119,916 | 56,750 |
| prok_invasin_intimin | core_adhesion | PF02369;PF07979;PF11924 | 2,965 | 1,750 | 3,098 | 1,750 | 3,810 | 2,547 |
| prok_adhesin | core_adhesion | PF00419;PF09222;PF03627;PF05658;PF03895;PF02986;PF05737;PF10425;PF09403 | 20,205 | 33,225 | 20,205 | 33,225 | 49,405 | 30,256 |
| collagen | ecm | PF01391;PF01410;PF01413 | 107,122 | 84,321 | 107,139 | 84,302 | 125,977 | 44,047 |
| alpha_catulin | junction_cytoplasmic | - | - | 1,867 | 2,173 | 1,867 | 2,192 | 389 |
| catenin | junction_cytoplasmic | - | - | 20,947 | 14,602 | 20,943 | 20,622 | 3,267 |
| vinculin_talin | junction_cytoplasmic | PF01044;PF09141;PF08913 | 17,253 | - | 17,248 | 6,870 | 9,594 | 1,541 |
| tsp1 | core_adhesion | PF00090 | 71,634 | - | 75,539 | 26,347 | 70,708 | 15,472 |
| cub | core_adhesion | PF00431 | 78,595 | - | 81,543 | 13,326 | 73,264 | 19,608 |
| ldla | core_adhesion | PF00057 | 72,968 | - | 75,190 | 21,055 | 50,015 | 16,371 |
| vwa | core_adhesion | PF00092 | 99,096 | - | 100,047 | 42,938 | 78,778 | 26,114 |
| igsf | core_adhesion | PF00047;PF07679;PF13927;PF07686;PF13895;PF08205 | 578,016 | 61,592 | 597,556 | 61,584 | 582,652 | 156,372 |
| fn3 | core_adhesion | PF00041 | 264,219 | 90,373 | 303,670 | 90,357 | 177,872 | 64,981 |
| egf | core_adhesion | PF00008;PF07645;PF00053 | 228,680 | - | 271,317 | 43,419 | 141,613 | 37,663 |
| cam_named | core_adhesion | - | - | 56,379 | 0 | 56,374 | 5,431 | 1,846 |
| lectin_other | core_adhesion | - | - | 168,539 | 0 | 168,442 | 90,074 | 49,544 |
| dystrophin | legacy_not_adhesion | PF00435;PF09068;PF09069 (not used for selection) | 60,238 | 7,978 | 7,726 | 7,976 | 7,222 | 1,635 |
| vimentin | legacy_not_adhesion | PF00038 (not used for selection) | 54,922 | 1,488 | 1,058 | 1,487 | 1,487 | 215 |
| ph_domain | legacy_not_adhesion | PF00169 (not used for selection) | 278,931 | 49,124 | 44,867 | 49,048 | 49,139 | 10,211 |
| unassigned |  |  |  |  |  |  | 247 | 199 |

'library: domain' counts InterPro as well as Pfam signatures listed for the family; 'primary' is the single additive label (see workflow/02_library/README.md for the precedence rule).

## Taxon composition

| taxon group | accessions n (%) | nr100 n (%) | c90 n (%) | c70 n (%) | c50 n (%) |
|---|---|---|---|---|---|
| Bacteria | 179,626 (8.9) | 177,335 (9.0) | 148,691 (14.7) | 106,199 (16.9) | 73,041 (16.4) |
| Archaea | 2,630 (0.1) | 2,615 (0.1) | 2,421 (0.2) | 2,027 (0.3) | 1,614 (0.4) |
| Viruses | 2,249 (0.1) | 2,065 (0.1) | 1,282 (0.1) | 957 (0.2) | 763 (0.2) |
| Fungi | 37,231 (1.8) | 36,605 (1.9) | 27,943 (2.8) | 19,480 (3.1) | 13,211 (3.0) |
| Viridiplantae | 48,399 (2.4) | 47,384 (2.4) | 34,001 (3.4) | 24,648 (3.9) | 17,151 (3.9) |
| Chordata-Mammalia | 383,059 (18.9) | 362,737 (18.4) | 110,435 (10.9) | 43,724 (7.0) | 26,250 (5.9) |
| Chordata-other | 992,512 (49.0) | 960,930 (48.9) | 410,711 (40.5) | 205,538 (32.7) | 128,362 (28.9) |
| Arthropoda | 168,078 (8.3) | 166,460 (8.5) | 107,540 (10.6) | 78,452 (12.5) | 59,370 (13.3) |
| Nematoda | 67,172 (3.3) | 66,395 (3.4) | 50,482 (5.0) | 39,557 (6.3) | 31,174 (7.0) |
| Platyhelminthes-Cestoda | 2,975 (0.1) | 2,974 (0.2) | 2,974 (0.3) | 2,974 (0.5) | 2,974 (0.7) |
| Platyhelminthes-other | 12,361 (0.6) | 12,295 (0.6) | 12,295 (1.2) | 12,295 (2.0) | 12,295 (2.8) |
| other Metazoa | 113,418 (5.6) | 113,208 (5.8) | 92,919 (9.2) | 81,733 (13.0) | 69,751 (15.7) |
| other non-metazoan eukaryote | 15,272 (0.8) | 15,158 (0.8) | 12,185 (1.2) | 10,337 (1.6) | 8,812 (2.0) |
| unclassified/other | 1 (0.0) | 1 (0.0) | 1 (0.0) | 1 (0.0) | 1 (0.0) |
| total | 2,024,983 | 1,966,162 | 1,013,880 | 627,922 | 444,769 |

## Tier composition (primary tier)

| tier | accessions n (%) | nr100 n (%) | c90 n (%) | c70 n (%) | c50 n (%) |
|---|---|---|---|---|---|
| core_adhesion | 1,789,861 (88.4) | 1,740,626 (88.5) | 906,416 (89.4) | 563,239 (89.7) | 400,374 (90.0) |
| ecm | 144,619 (7.1) | 140,103 (7.1) | 75,845 (7.5) | 47,226 (7.5) | 32,236 (7.2) |
| junction_cytoplasmic | 32,408 (1.6) | 29,742 (1.5) | 9,340 (0.9) | 5,197 (0.8) | 3,725 (0.8) |
| legacy_not_adhesion | 57,848 (2.9) | 55,445 (2.8) | 22,060 (2.2) | 12,061 (1.9) | 8,249 (1.9) |
| none | 247 (0.0) | 246 (0.0) | 219 (0.0) | 199 (0.0) | 185 (0.0) |

## 2024 keywords vs today

2024 = Table 2 family sizes of the 2024 library (exact queries/release unknown). 'verbatim' = the 2024 keyword as a UniProt protein_name phrase query today; 'corrected' = corrected query; 'library, 2024 regex' = entries of the new main library that the ORIGINAL 2024 header regexes would label with that keyword.

| 2024 keyword | 2024 Table 2 | UniProtKB verbatim today | UniProtKB corrected today | library, 2024 regex | new family | status |
|---|---|---|---|---|---|---|
| Lectin | 181,402 | 168,539 | 168,539 | 163,901 | lectin_other;lectin_ctype;galectin | split |
| Fibronectin | 165,900 | 90,373 | 90,373 | 88,851 | fn3 | kept |
| Adhesin | 105,320 | 33,225 | 33,225 | 32,617 | prok_adhesin | kept |
| Cadherin | 99,370 | 80,804 | 80,804 | 78,336 | cadherin | kept |
| Collagen | 97,047 | 84,320 | 84,320 | 79,547 | collagen | kept |
| Adhesion | 92,919 | 99,564 | 56,379 | 84,735 | cam_named | narrowed |
| Immunoglobulin | 65,949 | 61,592 | 61,592 | 55,129 | igsf | kept |
| Cell-cell adhesion | 56,181 | 16 | 49,130 | 16 | cam_named | merged |
| Integrin | 46,504 | 46,966 | 46,966 | 44,615 | integrin | kept |
| Laminin | 30,582 | 27,131 | 27,131 | 25,020 | laminin | kept |
| Protocadherin | 28,001 | 35,142 | 35,142 | 33,402 | protocadherin | kept |
| Adhesion GPCr | 23,972 | 5 | 30,507 | 1 | adhesion_gpcr | fixed |
| Claudin | 20,730 | 24,071 | 24,071 | 23,410 | claudin | kept |
| Catenin | 19,008 | 20,947 | 20,947 | 20,417 | catenin | kept |
| Triple Helix Repeat | 11,192 | 7,380 | 7,380 | 7,378 | collagen | merged |
| Dystrophin | 7,023 | 7,978 | 7,978 | 5,035 | dystrophin | retained_not_adhesion |
| Invasin | 5,374 | 1,232 | 1,750 | 1,147 | prok_invasin_intimin | kept |
| Selectin | 3,164 | 3,115 | 3,115 | 3,085 | selectin | kept |
| Vimentin | 1,646 | 1,488 | 1,488 | 1,363 | vimentin | retained_not_adhesion |
| Alpha catulin | 1,621 | 1,867 | 1,867 | 0 | alpha_catulin | fixed |
| Intercellular adhesion molecule | 1,596 | 1,715 | 1,715 | 1,713 | icam | kept |
| Aggrecan | 1,415 | 1,860 | 1,860 | 1,860 | aggrecan_link | kept |
| GAIN domain | 110 | 36 | 36 | 36 | adhesion_gpcr | merged |
| Bacteria adhesin | 3 | 0 | 33,225 | 0 | prok_adhesin | retired |
| Plekstrin Homology Domain | 1 | 1 | 49,124 | 0 | ph_domain | retained_not_adhesion |

## How this library differs from the 2024 library (draft text for Methods)

The 2024 library (~1.07 million UniProtKB sequences) was assembled from 25 protein-name keywords whose exact
queries and UniProt release were not recorded, and family labels were assigned afterwards by regular expressions on
FASTA headers. Several keywords never matched UniProt nomenclature ('Adhesion GPCr', 'Plekstrin Homology Domain',
'Bacteria adhesin', 'Cell-cell adhesion' as a phrase; 'Alpha catulin' failed at the header-regex step because UniProt
writes 'Alpha-catulin'), 'Adhesion' acted as a catch-all, four keywords (pleckstrin homology, vimentin, dystrophin,
catenin) denote intracellular proteins, proteins were counted under several families, and the validated taeniid
oncosphere vaccine antigens were absent. The new library was rebuilt reproducibly from UniProtKB release 2026_04
(InterPro 111.0, Pfam 39.0) by scripted REST queries whose URLs, counts and checksums are logged. Membership is the union of
(A) corrected name queries continuous with the 2024 keywords (836,859 entries), (B) entries carrying curated Pfam
signatures of 22 adhesion-related families (1,662,737 entries; non-adhesion legacy families are labelled but never used for
selection), giving 2,025,265 entries in A u B, and (C) 37 curated positive controls (T. solium oncosphere antigens and their
taeniid orthologues). Taenia solium entries (taxid 6204; 318 entries) were removed from the search library and placed
in a separate self set, to be searched only as a positive control. The main library contains 2,024,983 accessions
(1,966,162 unique sequences), reduced with MMseqs2 to 1,013,880, 627,922 and 444,769 representatives at 90, 70 and 50 % identity
(>= 80 % coverage of both sequences), while every flatworm sequence and every control was kept as its own representative.
Every entry carries domain-based family labels (Pfam/InterPro), name-based labels, the labels the 2024 regexes would have
given, and one primary family assigned by an explicit precedence rule, so that family counts are additive. The library
remains dominated by vertebrate sequences at the accession level (67.9 % Chordata; 8.9 % Bacteria; 0.1 % Cestoda),
which reflects database composition; at 70 % identity Chordata fall to 39.7 % and Cestoda make up 0.5 %
(all Platyhelminthes 2.4 %). Because domain families such as Ig, FnIII, EGF, vWA and C-type lectin are promiscuous, membership
of the library indicates the presence of an adhesion-associated module, not adhesion function.
