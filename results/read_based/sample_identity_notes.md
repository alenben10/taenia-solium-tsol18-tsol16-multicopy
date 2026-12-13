# Sample identity and provenance from reads (agent C1; R2-24, R2-29)

All counts: `results/read_based/sample_identity.tsv` (long table), per-site data
`data/reads/variants/identity/identity_sites.tsv.gz`, mitochondrial results in `mito_summary.tsv`,
`mito_pairwise.tsv`, `mito_variants.tsv`. Methods: `workflow/12_reads/README_variants_genomewide.md`.
Site sets are SNVs inside the single-copy, unique-k-mer, depth-window callable mask (biallelic, site filters
passed). The three 454 runs are scored only at SNV sites discovered in the Illumina runs (call set CS2),
from allele counts (no genotypes), at sites with >= 2 reads.

## (a) Are SRR646564 and SRR650708 the same biological material?

| comparison | joint callable bp | opposite homozygotes (per kb, 95 % CI) | d_xy per bp (allele counts) | hom-alt shared | hets shared |
|---|---|---|---|---|---|
| SRR646564 vs SRR650708 (Peru PE vs Peru MP) | 81.38 Mb | **0** (0.000) | 9.3e-7 (= within-run pi 8.3e-7 / 9.1e-7; d_a 6e-8) | 2,067 / 2,069 (99.9 %) | 94 shared, 43 + 43 private (69-70 %) |
| SRR524725 vs SRR646564 (Mexico vs Peru) | 80.93 Mb | 2,789 (0.0345; 0.0270-0.0427) | 3.51e-5 (2.76-4.33e-5) | 31 % | 58 % / 52 % |
| SRR524725 vs SRR650708 | 76.41 Mb | 2,552 (0.0334; 0.0262-0.0414) | 3.42e-5 (2.70-4.21e-5) | 30 % | 76 % / 54 % |

Genotype concordance at sites non-reference in either run: 96.3 % (2,245 sites) Peru-Peru vs 16-17 % Mexico-Peru.
The 84 Peru-Peru het-vs-hom discordances are what 15-21x depth and the 0.2 allele-balance cut produce; none is
an opposite homozygote. The mitochondrial consensus sequences of the two runs are identical (0 differences in
13,686 bp).

**Plain reading:** SRR646564 and SRR650708 carry the same nuclear and mitochondrial genotype: the same DNA, or
material that is genetically identical. Genetics cannot separate "one DNA extraction" from "two cyst samples
from one pig infected by a single, self-fertilised (homozygous) tapeworm", whose offspring would be near-identical.
The shared BioSample (SAMN01840458) and the 2015 paper's single Huancayo Illumina source favour the first.

**SRR644531 (Peru 454, 2x; carries human, not pig, DNA)** is a DIFFERENT genotype:
* At the 1,002 sites where both Peruvian Illumina runs are homozygous non-reference and SRR644531 has >= 2 reads,
  448 (45 %) show only the reference allele in SRR644531.
* SRR644531 shows both alleles at 0-2.6 % of scored sites. It is therefore one homozygous genotype, not a mix.
* At the same 448 sites, the Peruvian Illumina libraries carry 1 of 9,565 and 2 of 6,107 reads with the
  SRR644531 allele (upper 95 % 5.8e-4 and 1.2e-3). The Illumina material therefore contains no detectable
  SRR644531-like genotype.
* Its mitogenome differs from the Peruvian Illumina one at 7 positions (12,375 bp called) and from
  KT591612.2 ("Huancayo", assembled from SRR644531 per Jimenez-Avalos et al. 2023) at 1 position.
* At the homozygous differences between the Mexican and the Peruvian Illumina genotypes, SRR644531 carries the Peru-Illumina allele at about half the sites where
  the reference has the Mexican allele (ALT read fraction 0.51). Where the reference has the Peruvian allele it
  mostly carries that allele (ALT 0.16). It is a third genotype, not a Mexico/Peru-Illumina mixture.

This fits the 2015 paper's description and the host DNA: pig-derived Illumina cyst material vs a 454-sequenced
proglottid from a human. Under that reading SRR644531 is the "Puno" adult worm. That identification is
inference. The SRA/BioSample labels say the opposite ("Puno" = SRR650708, "Huancayo" = SRR644531), and so do the
labels used by Jimenez-Avalos et al. 2023 (OM967033 "Puno" from SRR650708, which our SRR650708 consensus matches
at 0 differences; KT591612 "Huancayo" from SRR644531).

## (a') Mexican TsM read sets are not one genotype (unexpected; bears on "hom-alt in SRR524725 = reference errors")

* **SRR522869 (454 Titanium).** At the 1,048 sites where SRR524725 is homozygous non-reference and both Peru
  runs are homozygous reference, SRR522869 reads carry the reference allele (ALT read fraction 0.013).
  Over all 1,744 SRR524725 hom-alt sites with >= 2 SRR522869 reads, 90.6 % show only the reference allele.
  The WBPS19 reference consensus therefore follows the genotype sequenced in SRR522869, not the one in the
  Illumina run SRR524725.
* **Consequence for "SRR524725 hom-alt = reference errors".** SRR524725 differs from the reference at
  2.1e-5 per bp; Mexico vs Peru is 3.4e-5. At least ~90 % of these differences are differences between TsM
  libraries, not consensus errors. Only the remaining <= ~9 % (<= ~2e-6 per bp of callable sequence) can be
  consensus errors, and that is an upper bound.
* **SRR522868 (454 GS20; library ".sin_pig")** shows both alleles at 22-31 % of scored sites (about 5 reads per
  site), against 0-3 % for SRR522869 and SRR644531. Its mitochondrial reads are a mixture: 39 heteroplasmy-like
  sites, 26 of them at 25-49 %, and at all 26 the minor allele is the SRR522869 consensus base or the consensus
  base of SRR524725 and the other runs.
  SRR522868 is a pool of at least two TsM genotypes / maternal lineages.
* **Mitogenomes.** SRR522869 differs from SRR524725 at 36 positions. The WBPS19 mito contigs are closer to
  SRR524725 (8 differences) than to SRR522869 (43).
* **Illumina libraries.** No admixture is detectable at sites where another known genotype differs. Minor-allele
  read fraction at the site sets of homozygous differences between genotypes is 0.9e-4 to 2.7e-3 (8 of 9 values <= 8.7e-4; upper 95 %
  <= 4.3e-3), at sequencing-error level. Each Illumina library is one genotype, or several genetically identical cysts.

## (b) Which reads match which assembly?

Assemblies aligned to WBPS19 with minimap2 2.31 `-x asm5 -c --cs --secondary=no`. A site is used only if exactly
one alignment covers it and that alignment has MAPQ >= 20. Counts are sites where the assembly base equals the
read allele (ALT) or the WBPS19 base (REF), among uniquely aligned sites:

| site set (n) | tsol_hua GCA_002082475.1 ALT/REF | tsol_pun GCA_002221735.1 ALT/REF | tsol_mex GCA_001870725.1 ALT/REF |
|---|---|---|---|
| SRR646564 hom-alt (2,482) | 2,406 / 1 | 2,395 / 21 | 347 / 2,070 |
| SRR650708 hom-alt (2,194) | 2,148 / 0 | 2,137 / 19 | 315 / 1,829 |
| SRR524725 hom-alt (1,783) | 509 / 1,211 | 513 / 1,215 | 1,134 / 589 |
| Mexico hom-ref, both Peru hom-alt (1,374) | 1,369 / 0 | 1,358 / 12 | 4 / 1,360 |
| Mexico hom-alt, both Peru hom-ref (1,048) | 0 / 1,046 | 2 / 1,044 | 684 / 349 |
| all three Illumina hom-alt (446) | 426 / 0 | 429 / 1 | 282 / 140 |
| Peru Illumina hom-alt, SRR644531 >= 2 reads all REF (448) | 444 / 0 | 428 / 17 | 35 / 409 |
| Peru Illumina hom-alt, SRR644531 >= 2 reads all ALT (543) | 542 / 0 | 543 / 0 | 110 / 421 |
| Peru runs het-vs-hom discordant (84) | 2 / 39 | 1 / 42 | 0 / 47 |

No site with opposite homozygotes between the two Peruvian Illumina runs exists, so the two runs cannot be
told apart through either assembly.

**Plain reading:**
* **GCA_002082475.1 ("Huancayo").** Its consensus is the Peruvian Illumina genotype at 99.96 % of informative
  sites. It was built from these reads, or from genetically identical material.
* **GCA_002221735.1 ("Puno/Huancayo", hybrid).** It also carries the Peruvian Illumina genotype: 99.1 % of
  SRR646564 hom-alt sites. Where the SRR644531 genotype differs, it carries the SRR644531 allele at only
  17 of 445 sites (3.8 %), against a background of 0.9 % reference alleles elsewhere. Its consensus is dominated by
  the Illumina reads. It does not represent the 454/SRR644531 genotype, although a small 454 contribution
  cannot be excluded. Both Peruvian assemblies are therefore not independent of each other, nor of SRR646564/SRR650708.
* **GCA_001870725.1 (Mexico).** It agrees with SRR524725 at 64-66 % of the sites where SRR524725 differs from
  WBPS19, and with WBPS19 at the rest. It is a mixture of the two TsM genotypes, or a re-assembly that partly
  inherited WBPS19 sequence. Which reads built it cannot be told from this.

**What this cannot prove:**
* that SRR644531 is the Puno proglottid (no Puno-labelled genotype independent of these runs exists);
* that the two Peruvian Illumina runs come from one DNA extraction rather than from genetically identical
  sibling cysts;
* which read sets an assembler actually used. Agreement with a genotype shows consistency, not provenance.
  A hybrid consensus dominated by high-depth Illumina reads would look the same whether or not 454 reads were
  included.
* Sites in collapsed repeats (~15-19 % of the assembly), non-unique k-mers, and SNVs absent from all
  Illumina runs (private to SRR644531) were not tested.

## (c) Mitochondrial genome (re-mapped to NC_004022.1 alone)

* **Lineage.** All seven runs are the Afro/American lineage: 154-177 SNV differences from NC_004022.1 (Asian,
  China); Jimenez-Avalos et al. 2023 report ">= 160" for American/African genomes. Nearest Nakao et al. 2002
  haplotypes:
  * cox1: AB066490 Mexico (0-1 of 1,610-1,620 bp) for six runs; SRR522869 nearest Tanzania AB066493 (1 diff);
    Zambia nearest Brazil AB066492 (1 diff)
  * cytb: AB066575 Mexico (0-1 / 1,068) except SRR522869 (AB066576 Ecuador, 0)
* **Distances.** The Japanese wild-boar haplogroup (LC847175, Hayashi et al. 2025) is 232-266 differences away
  from every run.
* **Pairwise SNV differences** (NC coordinates; indels ignored; positions with depth >= 10 and major allele
  >= 0.8):
  * SRR646564 = SRR650708 (0)
  * SRR524725 = BK061219 (0)
  * SRR650708 = OM967033 (0)
  * SRR644531 vs Peru Illumina 7
  * SRR524725 vs Peru Illumina 5
  * SRR522869 vs everything else 28-41
  * Zambia SRR14668031 vs Latin American runs 9-11; vs MW718881 (Zambia, GenBank) 8
  * SRR522868 values (2-8) are underestimates: its mixed positions are N
* **Heteroplasmy-like sites** (depth >= 100, minor >= 2 % and >= 5 reads, >= 2 per strand):
  * SRR524725 0, SRR644531 0
  * SRR646564 2 (adjacent, 11-18 %)
  * SRR650708 8, in two clusters at about 3 % (10,418-10,436; 10,873-10,888): an alignment artefact
    pattern
  * SRR522869 9 (3-20 %)
  * SRR14668031 9 (2.6-8.6 %; 3 match the NUMT base, 2 match the consensus of all other runs)
  * SRR522868 39: a two-lineage mixture (see a')

  Only the SRR522868 signal is interpretable as several maternal lineages in one library. The low-level sites in
  the other runs cannot be told apart from NUMT reads, mis-mapping or contamination at this level and are not
  claimed.
