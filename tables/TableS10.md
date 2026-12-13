**Table S10.** Boundary of the family: sensitivity band and held-out specificity

| Held-out set, step, method or gene set | Units scored (n) | False OAF calls / units | Upper 95% binomial bound (%) | Floor used (bits) | Join level of the first non-cestode unit (bits) | Join level of the first non-taeniid cestode unit (bits) | OAF gene models at floor 32, margin 10 (range) | Gene models by robustness over the grid (n) | Note |
|:---|:---|:---|---:|:---|---:|---:|:---|:---|:---|
| **A. Held-out specificity: one non-cestode species left out** | | | | | | | | | |
| *Schistosoma mansoni* | 187 | 0/187 | 1.59 | 32 | – | – | – | – | species removed from the graph and the reference; L re-derived (component 756 units, 0 non-taeniid cestode units inside) |
| *Schmidtea mediterranea* | 224 | 0/224 | 1.33 | 32 | – | – | – | – | species removed from the graph and the reference; L re-derived (component 756 units, 0 non-taeniid cestode units inside) |
| *Macrostomum lignano* | 643 | 0/643 | 0.46 | 32 | – | – | – | – | species removed from the graph and the reference; L re-derived (component 756 units, 0 non-taeniid cestode units inside) |
| *Homo sapiens* | 803 | 0/803 | 0.37 | 30 | – | – | – | – | species removed from the graph and the reference; L re-derived (component 762 units, 6 non-taeniid cestode units inside) |
| *Sus scrofa* | 652 | 0/652 | 0.46 | 32 | – | – | – | – | species removed from the graph and the reference; L re-derived (component 756 units, 0 non-taeniid cestode units inside) |
| pooled over the 5 runs | 2,509 | 0/2,509 | 0.12 | 32, 32, 32, 30, 32 | – | – | – | – | each unit held out exactly once |
| **A. Held-out specificity: random half held out** | | | | | | | | | |
| non-cestode half (canonical split 0, seed 20261212) | 1,258 | 0/1,258 | 0.24 | 32 | – | – | – | – | one split; see the all-splits rows for the distribution |
| *Hymenolepis microstoma* and *Mesocestoides corti* generic FnIII half (canonical split 0, seed 20261212) | 265 | 0/265 | 1.12 | 32 | – | – | – | – | one split; see the all-splits rows for the distribution |
| both halves, distribution over 200 splits | median 1517 per split | median 0, max 0 per split; 0 distinct units ever called | – | 30–32 (median 30, 30: 111, 32: 89) | – | – | – | – | splits share units and are not independent; 3032 distinct units held out at least once |
| **A. Held-out specificity: gene sets never used** | | | | | | | | | |
| *Capitella teleta* (31824 proteins) | 393 | 0/393 | 0.76 | 32 | – | – | – | – | rule used in this study and reference; OAF minus best other class: median −34.3, 95th percentile −8.0; best OAF bits median 0.0 |
| *Lottia gigantea* (23656 proteins) | 268 | 0/268 | 1.11 | 32 | – | – | – | – | rule used in this study and reference; OAF minus best other class: median −44.3, 95th percentile −10.0; best OAF bits median 0.0 |
| *Magallana gigas* (30270 proteins) | 539 | 0/539 | 0.55 | 32 | – | – | – | – | rule used in this study and reference; OAF minus best other class: median −32.7, 95th percentile −8.1; best OAF bits median 0.0 |
| *Gyrodactylus salaris* (15411 proteins) | 137 | 0/137 | 2.16 | 32 | – | – | – | – | rule used in this study and reference; OAF minus best other class: median −34.1, 95th percentile −6.7; best OAF bits median 0.0 |
| *Fasciola hepatica* (15986 proteins) | 200 | 0/200 | 1.49 | 32 | – | – | – | – | rule used in this study and reference; OAF minus best other class: median −103.8, 95th percentile −18.8; best OAF bits median 0.0 |
| pooled 5 outgroup gene sets | 1,537 | 0/1,537 | 0.19 | 32 | – | – | – | – | 3 lophotrochozoans, 1 monogenean, 1 trematode |
| **A. Cestode gene sets outside the Taeniidae** | | | | | | | | | |
| *Hymenolepis microstoma* proteome (catalogue; in graph) | 221 | 0/221 | 1.35 | 32 | – | – | – | – | calls outside Taeniidae (not provably false) |
| *Mesocestoides corti* proteome (catalogue; in graph) | 309 | 0/309 | 0.96 | 32 | – | – | – | – | calls outside Taeniidae (not provably false) |
| *Hymenolepis diminuta* GCA proteome (not in graph) | 345 | 0/345 | 0.86 | 32 | – | – | – | – | calls outside Taeniidae (not provably false) |
| *Hymenolepis diminuta* WBPS proteome (not in graph) | 196 | 0/196 | 1.52 | 32 | – | – | – | – | calls outside Taeniidae (not provably false) |
| *Hymenolepis nana* proteome (not in graph) | 194 | 0/194 | 1.53 | 32 | – | – | – | – | calls outside Taeniidae (not provably false) |
| genome-locus candidate units: *Hymenolepis microstoma* 0, *Mesocestoides corti* 11, *Schistocephalus solidus* 12, *Dipylidium caninum* 1, *Hymenolepis diminuta* 1, *Hymenolepis nana* 0, *Moniezia expansa* 0 | 25 | 0/25 | 11.29 | 32 | – | – | – | – | locus proteins of family-candidate loci (miniprot/ORF), *Dipylidium caninum* T. multiceps-derived contigs excluded; candidate loci, not a random FnIII sample |
| pooled 5 non-taeniid cestode proteomes | 1,265 | 0/1,265 | 0.24 | 32 | – | – | – | – | calls outside Taeniidae (not provably false); observation, not by construction |
| **B. Successive removal of the bridging unit** | | | | | | | | | |
| step 0: no unit removed | – | – | – | – | 31.80 | 31.80 | – | – | first unit outside: *Homo sapiens* HGNC:2191 (residues 536–621) (non-cestode); *Hymenolepis microstoma* HmN\_000002700 (residues 898–990) (non-taeniid cestode) |
| step 1: removed *Hydatigera taeniaeformis* TTAC\_0001142401 (residues 3–93) | – | – | – | – | 29.60 | 29.80 | – | – | first unit outside: *Homo sapiens* HGNC:10249 (residues 562–652) (non-cestode); *Mesocestoides corti* MCU\_013283 (residues 39–130) (non-taeniid cestode) |
| step 2: removed *Taenia multiceps* Tm1G000158 (residues 19–113) | – | – | – | – | 29.50 | 29.80 | – | – | first unit outside: *Macrostomum lignano* BOX15\_Mlig008391g2 (residues 1336–1429) (non-cestode); *Mesocestoides corti* MCU\_013283 (residues 39–130) (non-taeniid cestode) |
| step 3: removed *Hydatigera taeniaeformis* TTAC\_0000962501 (residues 124–220) | – | – | – | – | 28.50 | 29.80 | – | – | first unit outside: *Homo sapiens* HGNC:9672 (residues 120–207) (non-cestode); *Mesocestoides corti* MCU\_013283 (residues 39–130) (non-taeniid cestode) |
| step 4: removed published GenBank record U75739.1\_cds1 (residues 116–212) | – | – | – | – | 28.10 | 29.80 | – | – | first unit outside: *Homo sapiens* HGNC:9672 (residues 28–116) (non-cestode); *Mesocestoides corti* MCU\_013283 (residues 39–130) (non-taeniid cestode) |
| step 5: removed published UniProt record A0ACN2Z462 (residues 125–220) | – | – | – | – | 28.10 | 29.80 | – | – | first unit outside: *Sus scrofa* ENSSSCG00000004484 (residues 1657–1738) (non-cestode); *Mesocestoides corti* MCU\_013283 (residues 39–130) (non-taeniid cestode) |
| **B. Single units left out** | | | | | | | | | |
| each of 59 units of the join path left out once | 59 | – | – | – | 29.60–31.80 | 29.80–31.80 | – | – | join level changed in 2/59 removals |
| **C. Linkage methods** | | | | | | | | | |
| single linkage; clusters without non-cestode units: component at > 31.8 bits (fixed reference class) | 756 | – | – | – | 31.80 | 31.80 | – | – | – |
| single linkage threshold 30; clusters without non-cestode units: >= 30 bits | 0 | – | – | – | 31.80 | 31.80 | – | – | – |
| single linkage threshold 30; all clusters: >= 30 bits | 5,128 | – | – | – | 31.80 | 31.80 | – | – | – |
| single linkage threshold 32; clusters without non-cestode units: >= 32 bits | 756 | – | – | – | 31.80 | 31.80 | – | – | – |
| single linkage threshold 32; all clusters: >= 32 bits | 756 | – | – | – | 31.80 | 31.80 | – | – | – |
| single linkage threshold 35; clusters without non-cestode units: >= 35 bits | 752 | – | – | – | 31.80 | 31.80 | – | – | – |
| single linkage threshold 35; all clusters: >= 35 bits | 752 | – | – | – | 31.80 | 31.80 | – | – | – |
| single linkage threshold 40; clusters without non-cestode units: >= 40 bits | 750 | – | – | – | 31.80 | 31.80 | – | – | – |
| single linkage threshold 40; all clusters: >= 40 bits | 750 | – | – | – | 31.80 | 31.80 | – | – | – |
| single linkage threshold 50; clusters without non-cestode units: >= 50 bits | 709 | – | – | – | 31.80 | 31.80 | – | – | – |
| single linkage threshold 50; all clusters: >= 50 bits | 709 | – | – | – | 31.80 | 31.80 | – | – | – |
| single linkage threshold 55; clusters without non-cestode units: >= 55 bits | 653 | – | – | – | 31.80 | 31.80 | – | – | – |
| single linkage threshold 55; all clusters: >= 55 bits | 653 | – | – | – | 31.80 | 31.80 | – | – | – |
| average linkage; clusters without non-cestode units: maximal clusters with >= 1 prototype and no non-cestode unit (merge levels of these clusters, bits: 0.8(n=473)) | 761 | – | – | – | 0.12 | 0.77 | – | – | – |
| complete linkage; clusters without non-cestode units: maximal clusters with >= 1 prototype and no non-cestode unit (merge levels of these clusters, bits: 46.8(n=60);12.9(n=58);15.7(n=35);31.4(n=34);20.2(n=16);13.7(n=13);77.5(n=6)) | 112 | – | – | – | 0.00 | 0.00 | – | – | – |
| MCL inflation 1.4; clusters without non-cestode units: MCL inflation 1.4 (edges >= 15 bits) | 0 | – | – | – | – | – | – | – | – |
| MCL inflation 1.4; all clusters: MCL inflation 1.4 (edges >= 15 bits) | 759 | – | – | – | – | – | – | – | – |
| MCL inflation 2.0; clusters without non-cestode units: MCL inflation 2.0 (edges >= 15 bits) | 34 | – | – | – | – | – | – | – | – |
| MCL inflation 2.0; all clusters: MCL inflation 2.0 (edges >= 15 bits) | 717 | – | – | – | – | – | – | – | – |
| MCL inflation 4.0; clusters without non-cestode units: MCL inflation 4.0 (edges >= 15 bits) | 211 | – | – | – | – | – | – | – | – |
| MCL inflation 4.0; all clusters: MCL inflation 4.0 (edges >= 15 bits) | 358 | – | – | – | – | – | – | – | – |
| average linkage normalised d0.5; clusters without non-cestode units: UPGMA on d = 1 - S\_ab/min(S\_aa,S\_bb) cut at d = 0.5 () | 113 | – | – | – | – | – | – | – | – |
| average linkage normalised d0.5; all clusters: UPGMA on d = 1 - S\_ab/min(S\_aa,S\_bb) cut at d = 0.5 () | 113 | – | – | – | – | – | – | – | – |
| average linkage normalised d0.6; clusters without non-cestode units: UPGMA on d = 1 - S\_ab/min(S\_aa,S\_bb) cut at d = 0.6 () | 114 | – | – | – | – | – | – | – | – |
| average linkage normalised d0.6; all clusters: UPGMA on d = 1 - S\_ab/min(S\_aa,S\_bb) cut at d = 0.6 () | 114 | – | – | – | – | – | – | – | – |
| average linkage normalised d0.7; clusters without non-cestode units: UPGMA on d = 1 - S\_ab/min(S\_aa,S\_bb) cut at d = 0.7 () | 114 | – | – | – | – | – | – | – | – |
| average linkage normalised d0.7; all clusters: UPGMA on d = 1 - S\_ab/min(S\_aa,S\_bb) cut at d = 0.7 () | 114 | – | – | – | – | – | – | – | – |
| average linkage normalised d0.8; clusters without non-cestode units: UPGMA on d = 1 - S\_ab/min(S\_aa,S\_bb) cut at d = 0.8 () | 162 | – | – | – | – | – | – | – | – |
| average linkage normalised d0.8; all clusters: UPGMA on d = 1 - S\_ab/min(S\_aa,S\_bb) cut at d = 0.8 () | 162 | – | – | – | – | – | – | – | – |
| average linkage normalised d0.9; clusters without non-cestode units: UPGMA on d = 1 - S\_ab/min(S\_aa,S\_bb) cut at d = 0.9 () | 483 | – | – | – | – | – | – | – | – |
| average linkage normalised d0.9; all clusters: UPGMA on d = 1 - S\_ab/min(S\_aa,S\_bb) cut at d = 0.9 () | 483 | – | – | – | – | – | – | – | – |
| average linkage normalised d0.95; clusters without non-cestode units: UPGMA on d = 1 - S\_ab/min(S\_aa,S\_bb) cut at d = 0.95 () | 752 | – | – | – | – | – | – | – | – |
| average linkage normalised d0.95; all clusters: UPGMA on d = 1 - S\_ab/min(S\_aa,S\_bb) cut at d = 0.95 () | 752 | – | – | – | – | – | – | – | – |
| **D. Floor and margin grid** | | | | | | | | | |
| *Taenia solium*, WBPS19 gene set | – | – | – | – | – | – | 42 (core band 42–42; grid 41–42) | robust 42 | – |
| *Taenia solium*, GenBank annotation | – | – | – | – | – | – | 38 (core band 38–38; grid 37–38) | robust 38 | – |
| *Taenia saginata* | – | – | – | – | – | – | 59 (core band 59–59; grid 59–59) | robust 59 | – |
| *Taenia asiatica* | – | – | – | – | – | – | 71 (core band 71–71; grid 70–71) | robust 71 | – |
| *Taenia multiceps* | – | – | – | – | – | – | 86 (core band 84–86; grid 84–86) | robust 84; boundary 2 | – |
| *Taenia crassiceps* | – | – | – | – | – | – | 19 (core band 18–19; grid 18–19) | robust 18; boundary 1 | – |
| *Hydatigera taeniaeformis* | – | – | – | – | – | – | 36 (core band 32–37; grid 25–38) | robust 32; boundary 4; outside noncore only 1; outside gained 1 | – |
| *Echinococcus multilocularis* | – | – | – | – | – | – | 16 (core band 16–16; grid 15–16) | robust 16 | – |
| *Echinococcus granulosus* | – | – | – | – | – | – | 23 (core band 19–23; grid 15–23) | robust 19; boundary 4 | – |
| *Hymenolepis microstoma* | – | – | – | – | – | – | 0 (core band 0–0; grid 0–0) | not detected | – |
| *Hymenolepis diminuta*, GenBank gene set | – | – | – | – | – | – | 0 (core band 0–0; grid 0–0) | not detected | – |
| *Hymenolepis diminuta*, WormBase ParaSite gene set | – | – | – | – | – | – | 0 (core band 0–0; grid 0–0) | not detected | – |
| *Hymenolepis nana* | – | – | – | – | – | – | 0 (core band 0–0; grid 0–0) | not detected | – |
| *Mesocestoides corti* | – | – | – | – | – | – | 0 (core band 0–2; grid 0–2) | never OAF in grid 4; outside gained 2 | – |
| *Schistosoma mansoni* | – | – | – | – | – | – | 0 (core band 0–0; grid 0–0) | not detected | – |
| *Schmidtea mediterranea* | – | – | – | – | – | – | 0 (core band 0–0; grid 0–0) | not detected | – |
| *Macrostomum lignano* | – | – | – | – | – | – | 0 (core band 0–1; grid 0–1) | outside gained 1 | – |
| *Homo sapiens* | – | – | – | – | – | – | 0 (core band 0–0; grid 0–0) | not detected | – |
| *Sus scrofa* | – | – | – | – | – | – | 0 (core band 0–0; grid 0–0) | not detected | – |

Part A: every unit of the held-out set is scored with the rule used in this study after the set is removed from the graph and the reference; upper bound: one-sided 95% binomial (Clopper-Pearson) bound on the call rate. Calls outside the Taeniidae are not provably false; they are shown as calls.

Parts B and C: single-linkage join level (bits) at which the first unit of a non-cestode species, or of a cestode outside the Taeniidae, joins the cluster of the published reference units; ranges are over the single-unit removals.

Part D: OAF gene models over floors 25–50 bits and margins 0–20 bits; core band: floors 28–40 bits and margins 5–15 bits. The rule is not re-tuned; the boundary is reported as this band. Robust: called at every core-band point; boundary: lost at some core-band point.

MCL, Markov clustering; OAF, FnIII-like oncosphere-antigen family; UPGMA, average linkage.

–, not applicable.

<!-- generated by workflow/18_figures/tables/ts_boundary.py via workflow/18_figures/tablelib.py at 2026-12-13T11:20:11-05:00; wording check: figstyle.wording.check_text; names: figstyle.names (species) + nomenclature_synonyms.tsv (gene, transcript and protein names); key numbers: figstyle.numbers; do not edit -->
