# Genome-wide variants, diversity, sample identity: headline numbers (agent C1, for the team lead)

Runs:
* SRR524725 = Mexico TsM, Illumina GA IIx 2x74
* SRR646564 = Peru HiSeq PE ("Huancayo" title)
* SRR650708 = Peru HiSeq mate-pair ("Puno" title)
* 454: SRR522868 and SRR522869 (Mexico TsM), SRR644531 (Peru; human DNA only)
* SRR14668031 (Zambia): mitochondrion only

Tables: `diversity_genomewide.tsv`, `variant_filter_cascade.tsv`, `callable_genome.tsv`, `sample_identity.tsv`
(+ `sample_identity_notes.md`), `mito_*.tsv`, `allele_fraction_replication.tsv`, plot data `fig_*_data.tsv`.
Methods: `workflow/12_reads/README_variants_genomewide.md`. CI = 95 % bootstrap over 100-kb blocks.

## 1. Callable single-copy genome

**Static mask: 96.56 Mb of the 122.22 Mb nuclear assembly (79 %).** It is nuclear, non-host, non-NUMT, in 1-kb
windows with depth ratio < 1.5 in all three Illumina runs, and has unique 74-mers. The collapsed-window
criterion alone removes 23.0 Mb (18.8 %).

| set | callable bp | % of nuclear | depth window |
|---|---|---|---|
| SRR524725 | 85.21 Mb | 70 % | 16-48 reads |
| SRR646564 | 91.41 Mb | 75 % | 11-31 |
| SRR650708 | 85.60 Mb | 70 % | 8-22 |
| joint, all three | 72.69 Mb | 59 % | |
| pairs | 76.4-81.4 Mb | | |

## 2. Within-run diversity (filtered calls; per kb, 95 % CI)

| run | het SNV / kb | hom-alt SNV / kb (vs WBPS19) | pi from allele counts / bp | het indel / kb | hom-alt indel / kb |
|---|---|---|---|---|---|
| SRR524725 | 0.0021 (0.0015-0.0028), n = 178 | 0.0209 (0.0176-0.0247), n = 1,784 | 1.2e-6 | 0.0034 | 0.0075 |
| SRR646564 | 0.0029 (0.0021-0.0039), n = 264 | 0.0272 (0.0210-0.0338), n = 2,482 | 1.4e-6 | 0.0017 | 0.0098 |
| SRR650708 | 0.0036 (0.0027-0.0047), n = 307 | 0.0257 (0.0198-0.0319), n = 2,197 | 2.0e-6 | 0.0019 | 0.0077 |

* **Het SNVs are 2-4 per Mb, and even this is an upper bound for true heterozygosity.**
  * Where SNVs fall: 162 of Mexico's 178 hets are intergenic. Het density by class:

    | class | het SNVs per bp |
    |---|---|
    | intergenic | 3.6-5.9e-6 |
    | intron | 2-4e-7 |
    | CDS | 0.8-2.2e-6 |
    | fourfold | 2-4e-6 (4-9 sites) |

  * Sharing between isolates: 58-76 % of Mexico's hets are also het in a Peruvian run.
  * Recurrence in another isolate: 65-84 % of intermediate-fraction (0.25-0.75) alleles recur in another isolate
    at about 0.45 fraction.
  * So most "hets" are paralogous sequence variants (PSVs) from copies that are not resolved by depth, not
    alleles. Two homozygous lineages 3.4e-5 apart would not share heterozygous sites at this rate.
  * Private hets: 0.3-0.7 per Mb.
  * Raw upper bound with no AB/strand/MQBZ filters: GT het with QUAL >= 30 is 0.02-0.04 per kb in windows at
    depth ratio 0.8-1.2.
* **Binomial het sensitivity** at these depths is 0.97-1.00. Low depth does not explain the low numbers.
* **Hom-alt in SRR524725 does NOT estimate WBPS19 consensus errors.** The premise "same isolate" fails at the
  genotype level:
  * The 454 Titanium TsM run SRR522869 carries the reference allele at 90.6 % of the 1,744 SRR524725 hom-alt
    sites it covers (>= 2 reads).
  * The reference consensus follows the SRR522869 genotype, which differs from the Illumina library.
  * Consensus errors are therefore at most ~9 % of 2.1e-5, i.e. <= ~2e-6 per bp of callable sequence (upper
    bound).

## 3. Allele balance: single individual or pool?

**Final het calls.** The minor-allele fraction is flat between 0.2 and 0.5, with no peak at 0.5:
29 / 27 / 22 / 26 / 27 / 40 / 7 sites in 0.05 bins from 0.20 to 0.55 (Mexico).

**Raw counts** (callable, top ALT >= 3 reads on both strands):

| fraction band | SRR524725 | SRR646564 | SRR650708 |
|---|---|---|---|
| 0.05-0.15 | 297 | 106 | 32 |
| 0.15-0.3 | 67 | 135 | 156 |
| 0.3-0.7 | 124 | 158 | 199 |

* A single diploid predicts 2-10 sites at 0.15-0.3, against the 67-156 observed.
* At 0.05-0.15, 297 / 106 / 32 sites are observed. The uniform error model predicts 1.2 / 0.3 / 14.5 sites over
  the wider band 0.05-0.25.
* **The low-fraction alleles are not material-specific.** Those of SRR524725 recur in Peru at 14-17 %, and those
  of Peru in the other Peru run at 29-30 %, against 23 % in Mexico. If the Peruvian pool held several genotypes,
  its low-fraction alleles should recur in the second library from that material but not in Mexico.

**Direct admixture test.** At sites where two known genotypes differ (Mexico vs Peru Illumina, the
reference/SRR522869 genotype, SRR644531), each Illumina library carries the other allele in 0.9e-4 to 2.7e-3 of
reads (8 of 9 values <= 8.7e-4). That is sequencing-error level, with an upper 95 % bound <= 4.3e-3.

**Reading:** each Illumina library behaves as ONE essentially homozygous genotype. A second genotype that differs
at these sites is absent at > ~0.1-0.4 %. The excess of low and intermediate fractions is shared between
isolates: PSVs and systematic errors, not pooled genotypes. This cannot exclude pools of genetically identical
cysts, such as siblings from one selfed, homozygous tapeworm.

**454 runs.**
* SRR522868 (Mexico TsM 454 GS20) is the one library that looks pooled. It has both alleles at 22-31 % of
  scored sites (vs 0-3 % for the other 454 runs), and 26 mitochondrial sites at 25-49 % that are a mixture of
  two TsM mitotypes.
* The TsM BioSample therefore contains at least two genotypes / maternal lineages, distributed over different
  libraries.

## 4. Mexico vs Peru

| comparison | opposite homozygotes per kb (CI) | d_xy per bp (allele counts, CI) | d_a | fourfold fixed per bp | CDS fixed per bp | intergenic fixed per bp |
|---|---|---|---|---|---|---|
| SRR524725 vs SRR646564 | 0.0345 (0.0270-0.0427), n = 2,789 / 80.9 Mb | 3.51e-5 (2.76-4.33e-5) | 3.45e-5 | 2.6e-5 | 2.1e-5 | 4.0e-5 |
| SRR524725 vs SRR650708 | 0.0334 (0.0262-0.0414), n = 2,552 / 76.4 Mb | 3.42e-5 (2.70-4.21e-5) | 3.35e-5 | 2.8e-5 | 2.0e-5 | 3.9e-5 |

Divergence is almost entirely homozygous differences between the (homozygous) genotypes. For comparison, two TsM libraries
(the SRR524725 genotype vs the reference/SRR522869 genotype) differ at about 2e-5 per bp: within-Mexico
material is not much less divergent than Mexico vs Peru.

## 5. Peru vs Peru (SRR646564 vs SRR650708)

* **0 opposite homozygotes in 81.38 Mb.**
* 2,067 of 2,069 hom-alt sites shared.
* d_xy 9.3e-7 = within-run pi (d_a 6e-8).
* Genotype concordance 96.3 % at 2,245 non-reference sites; the remaining discordances are het-vs-hom at low
  depth.
* Identical mitogenomes.

**Same genotype:** the same DNA, or genetically identical material.

**SRR644531 (Peru 454, human DNA) is a different, homozygous genotype:**
* At 1,002 Peru-Illumina hom-alt sites with >= 2 reads, 45 % show only the reference allele. It has both alleles
  at <= 2.6 % of sites.
* Its mitogenome differs from the Peru Illumina one at 7 positions.
* The Peru Illumina libraries contain none of its alleles: 3 of 15,672 reads.

This is consistent with the 2015 paper: Illumina = pig-cyst material, 454 = a proglottid from a human, i.e.
"Puno". It is inconsistent with the SRA titles and with the labels used in 2023 (OM967033 "Puno" = SRR650708).

## 6. Reads vs assemblies

Unique 1-to-1 minimap2 asm5 alignments. Entries are the assembly base equal to the read ALT / the WBPS19 base.

| site set | GCA_002082475.1 "Huancayo" | GCA_002221735.1 "Puno/Huancayo" | GCA_001870725.1 Mexico |
|---|---|---|---|
| SRR646564 hom-alt | 2,406 / 1 | 2,395 / 21 | 347 / 2,070 |
| SRR650708 hom-alt | 2,148 / 0 | 2,137 / 19 | 315 / 1,829 |
| SRR524725 hom-alt | 509 / 1,211 | 513 / 1,215 | 1,134 / 589 |
| Peru hom-alt where SRR644531 shows only REF | 444 / 0 | 428 / 17 | 35 / 409 |

* **GCA_002082475.1** = the Peruvian Illumina genotype (99.96 %).
* **GCA_002221735.1** also = the Peruvian Illumina genotype (99.1 %). It takes the SRR644531 allele at only 3.8 %
  of the sites where SRR644531 differs: the hybrid consensus is Illumina-dominated and does not represent the
  454 genotype. The two Peruvian assemblies are not independent of each other or of SRR646564/SRR650708.
* **GCA_001870725.1** agrees with SRR524725 at about two thirds of the sites where SRR524725 differs from
  WBPS19.
* Cannot prove: which reads an assembler used, that SRR644531 is the Puno worm, or one DNA extraction rather
  than genetically identical cysts.

## 7. Mitochondrion (re-mapped to NC_004022.1 alone; median depth 81-3,277x)

* **Lineage.** All seven runs are Afro/American: 154-177 SNVs vs the Asian NC_004022.1. Nearest Nakao 2002
  haplotypes are cox1 AB066490 Mexico (0-1 differences; SRR522869 is nearest Tanzania, 1) and cytb AB066575
  Mexico (0-1).
* **Pairwise SNV differences:**
  * Peru PE = Peru MP (0)
  * Mexico Illumina vs Peru Illumina 5
  * SRR644531 vs Peru Illumina 7
  * SRR522869 vs others 28-41
  * Zambia vs Latin America 9-11; vs MW718881 (Zambia, GenBank) 8
  * Japan haplogroup 232-266
* **Matches to published mitogenomes:** SRR524725 = BK061219 (0); SRR650708 = OM967033 (0);
  SRR644531 vs KT591612 1.
* **Heteroplasmy-like sites** (>= 2 %, >= 100x):

  | runs | sites |
  |---|---|
  | SRR524725, SRR644531 | 0 |
  | SRR646564 | 2 |
  | SRR650708 | 8 (clustered at ~3 %) |
  | SRR522869 | 9 |
  | Zambia | 9 (3 match the NUMT base) |
  | SRR522868 | 39 (a two-mitotype mixture) |

  Only the SRR522868 signal is interpreted, as several maternal lineages.

## 8. Het-looking density vs window depth ratio (paralogue contamination; `fig_het_vs_depth_data.tsv`)

GT het, QUAL >= 30, unique 74-mers, DP >= 8; het per kb, by the run's own window ratio:

| window ratio | SRR524725 | SRR646564 | SRR650708 |
|---|---|---|---|
| 0.8-1.2 | 0.026 | 0.038 | 0.019 |
| 1.2-1.5 | 0.24 | 0.93 | 0.35 |
| 1.5-2 | 2.4 | 4.5 | 4.0 |
| 2-3 | 4.5 | 5.5 | 4.1 |
| 3-5 | 11.0 | 15.7 | 13.6 |
| >= 5 | 23.1 | 26.4 | 25.2 |
| group 0.5-1.5 | 0.059 | 0.091 | 0.057 |
| group >= 1.5 | 11.1 | 14.0 | 13.0 |
| group >= 2 | 13.4 | 16.0 | 14.4 |

Het-looking sites are ~150-230x denser in windows >= 1.5x than in single-copy windows.

**MQBZ.** MQBZ < -4 (ALT reads of lower mapping quality) flags 56-80 % of het-looking patterns, against 0-3 % of
homozygous differences between genotypes.

## 9. Published comparisons (checked against the source unless stated)

* **Wang et al. 2016, Nat Commun 7:12845** (one individual per species; PMC5036155): 122 heterozygous SNVs per Mb
  in *T. saginata* and 362 per Mb in *T. asiatica*. Verified on the PMC page. The article has a correction notice
  (13469), which I did not read.
  * Our T. solium (2-4 per Mb filtered; <= 40 per Mb unfiltered) is 30-60x lower than T. saginata and 100-180x
    lower than T. asiatica (filtered). Pipelines differ, and theirs do not remove PSVs.
* **Maldonado et al. 2019, Front Genet 10:708** (reads mapped to own assembly, mostly heterozygous sites):
  "intraspecific SNPs" per kb are *E. multilocularis* 0.011, *E. canadensis* G7 0.095, *E. oligarthrus* 0.23,
  *E. granulosus* G1 0.65. Verified.
  * T. solium is at or below the *E. multilocularis* level.
* **Mitochondrial lineages.**
  * Jimenez-Avalos et al. 2023 Parasit Vectors 16:349: "at least 160 point mutations with respect to the Chinese
    reference" in each African/American genome (ours 154-177; 154 in the mixed SRR522868 with N). Also verified
    there: SRR524725 -> BK061219, SRR650708 -> OM967033 "Puno", SRR644531 -> KT591612 "Huancayo".
  * Nakao et al. 2002 Parasitology 124:657: Asian vs Latin America + Africa genotypes (abstract).
  * Hayashi et al. 2025 Int J Parasitol 55:497: a distinct Japanese haplogroup (abstract).
* **Not found / not verified:**
  * any published genome-wide nuclear heterozygosity or nucleotide diversity for *T. solium*. Tsai et al. 2013
    Nature 496:57 was not checked for such a number.
  * the statement that T. solium self-fertilises and has very low nuclear diversity: I did not verify a source
    with a number.

**Consistency:** our numbers fit a predominantly selfing species whose individuals are almost completely
homozygous. Divergence (2-3.5e-5) is carried by homozygous differences between the sequenced genotypes, not by heterozygosity.

## 10. Limits

* Pooled cyst material. "Single genotype" is tested only against genotypes that differ at known sites.
* One library per material, except Peru (two libraries, same genotype) and Mexico (three libraries, at least two
  genotypes).
* Depth 15-32x, and 0.43x for Zambia (nuclear not used).
* About 21 % of the nuclear assembly is not assessed:
  * collapsed windows >= 1.5x: 23 Mb, where het-looking sites are PSVs
  * non-unique 74-mers: 2.6 Mb
  * depth windows: a further 5-11 Mb per run
* Reference bias: the reference is a third TsM genotype.
* SRR646564 and SRR650708 are 30 M-pair subsamples.
* 454 runs are 2-10x, scored only at Illumina-discovered sites. No genome-wide per-kb divergence can be given
  for them.
* Diploid genotype model; strand, AB and MQBZ thresholds are my choices (cascade counts in
  `variant_filter_cascade.tsv`).
* Sequencing-error model for low fractions is uniform and underestimates systematic errors.
* Mitochondrial circularity ignored; indels ignored in pairwise counts.
* Genetics cannot distinguish one DNA extraction from genetically identical sibling cysts.
