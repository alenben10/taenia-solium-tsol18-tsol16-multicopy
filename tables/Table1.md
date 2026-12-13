**Table 1.** *Taenia solium* material: assemblies, genomic libraries and RNA-seq libraries

**A. Assemblies**

| Assembly | Genotype<sup>a</sup> | Accessions | Size (Mb) | Sequences (n) | N50 (kb) | BUSCO complete (%) | Built from the runs | Independence |
|:---|:---|:---|---:|---:|---:|---:|:---|:---|
| WBPS19 (PRJNA170813) | Mexican reference genotype | BioProject PRJNA170813; publication: PRJNA16816<sup>b</sup> | 122.4 | 11,237 | 68.0 | 71.9 | SRR522869, SRR524725, SRR522868 | reference assembly and gene set |
| GCA\_001870725.1 | Mexican reference genotype | BioProject PRJNA170813; BioSample SAMN01090682 | 129.6 | 12,834 | 166.0 | 72.5 | SRR522869, SRR524725, SRR522868 | – |
| GCA\_002082475.1 | Peruvian material | BioProject PRJNA183343; BioSample SAMN01840458 | 114.4 | 17,126 | 39.8 | 71.2 | SRR646564, SRR650708 | – |
| GCA\_002221735.1 | Peruvian material | BioProject PRJNA183343; BioSample SAMN03144737 | 116.4 | 17,275 | 44.0 | 70.7 | SRR646564, SRR650708, SRR644531 | not independent of GCA\_002082475.1 |

**B. Genomic libraries**

| Library | Run | Material as the source states it | BioSample; BioProject | Instrument; reads; insert | Bases (Gb) | Single-copy depth (reads per base)<sup>c</sup> | Host reads (%)<sup>d</sup> | Used for |
|:---|:---|:---|:---|:---|---:|---:|---:|:---|
| **Mexican reference genotype** | | | | | | | | |
| 454 Titanium | SRR522869 | cysticerci from one infected pig (BioSample); the number of cysts pooled is not stated | BioSample SAMN01090682; BioProject PRJNA170813 | 454 GS FLX Titanium; single, mean 544 nt | 3.5 | 9.25<br>(9.12–9.45) | 0.03 | read depth; read counts at variant sites; assemblies WBPS19 (PRJNA170813), GCA\_001870725.1 |
| **Mexican genotype A** | | | | | | | | |
| GA IIx | SRR524725 | cysticerci from one infected pig (BioSample); the number of cysts pooled is not stated | BioSample SAMN01090682; BioProject PRJNA170813 | Illumina Genome Analyzer IIx; paired, 2 × 74 nt; nominal insert 560 bp; measured insert median 506 bp | 9.3 | 32.23<br>(31.64–32.80) | 0.04 | read depth (GC-linked excess at the TSOL18 locus); read counts at variant sites; assemblies WBPS19 (PRJNA170813), GCA\_001870725.1 |
| **Mexican pool** | | | | | | | | |
| 454 GS20 | SRR522868 | cysticerci from one infected pig (BioSample); the number of cysts pooled is not stated | BioSample SAMN01090682; BioProject PRJNA170813 | 454 GS 20; single, mean 104 nt | 1.7 | 5.35<br>(5.28–5.41) | 0.29 | read depth; read counts at variant sites; assemblies WBPS19 (PRJNA170813), GCA\_001870725.1 |
| **Peruvian genotype 1** | | | | | | | | |
| HiSeq paired-end | SRR646564 | publication: cysticerci from one naturally infected pig, DNA of the cysts pooled; the BioSample describes a tapeworm from a human host (conflicting records) | BioSample SAMN01840458; BioProject PRJNA183343 | Illumina HiSeq 2000; paired, 2 × 104 nt; nominal insert 350 bp; measured insert median 307 bp | 26.8 | 21.43<br>(21.21–21.62) | 0.13 | read depth; read counts at variant sites; assemblies GCA\_002082475.1, GCA\_002221735.1 |
| HiSeq mate-pair | SRR650708 | publication: cysticerci from one naturally infected pig, DNA of the cysts pooled; the BioSample describes a tapeworm from a human host (conflicting records) | BioSample SAMN01840458; BioProject PRJNA183343 | Illumina HiSeq 2000; paired, 104 + 100 nt; nominal insert 3,500 bp; measured insert median 324 bp | 100.1 | 15.43<br>(15.25–15.59) | 0.16 | read depth; read counts at variant sites; assemblies GCA\_002082475.1, GCA\_002221735.1 |
| **Peruvian genotype 2** | | | | | | | | |
| 454 | SRR644531 | publication: one tapeworm segment (gravid proglottid) for the 454 data; SRA title and BioSample give conflicting origins | BioSample SAMN01840459; BioProject PRJNA183343 | 454 GS FLX; single, mean 502 nt | 1.7 | 4.11<br>(3.62–4.74) | 0.01 | read counts at variant sites; assemblies GCA\_002221735.1; not used for depth: too uneven for locus copy number |
| **Zambian material** | | | | | | | | |
| Zambian genomic run | SRR14668031<sup>e</sup> | proglottids of a tapeworm expelled after treatment of a carrier (publication); one or several proglottids not stated | BioSample SAMN19369456; BioProject PRJNA733169 | Illumina MiSeq; paired, 2 × 251 nt; measured insert median 189 bp | 1.0 | 0.43<br>(0.39–0.46) | 0.01 | read counts at variant sites; not used for depth: single-copy depth too low for depth |

**C. RNA-seq and EST libraries**

| Stage group | Libraries (n) | Material and host | Accessions | Instrument; reads; library preparation | Note |
|:---|---:|:---|:---|:---|:---|
| **Sadlowski et al. 2021** | | | | | |
| egg, stool-derived<sup>f</sup> | 2 | egg (contains oncosphere); 2 eggs per library; host: human stool (eggs shed by tapeworm carrier), Zambia | BioProject PRJNA733169; GEO GSE175668; runs SRR14668032–SRR14668033 | BGISEQ-500; paired, mean 100 nt; SMART-Seq2 (oligo-dT, non-stranded) on 2 manually disrupted eggs; whole-transcriptome amplification | read counts at variant sites: Zambian egg library 1, Zambian egg library 2 |
| **Castaneda-Carpio et al. 2025** | | | | | |
| cysticercus, not cultured | 3 | whole cyst, not cultured; host: pig skeletal muscle (naturally infected, Peru) | BioProject PRJNA1218421; GEO GSE288552; runs SRR32203151, SRR32203158–SRR32203159 | NextSeq 500; paired, mean 72–73 nt; Illumina Stranded mRNA Prep (polyA); each library = pool of 4 cysts | each library pools four cysts |
| cysticercus, 6 h in culture, not evaginated | 6 | whole cyst, cultured, non-evaginated; host: pig skeletal muscle (naturally infected, Peru) | BioProject PRJNA1218421; GEO GSE288552; runs SRR32203152–SRR32203157 | NextSeq 500; paired, mean 72–73 nt; Illumina Stranded mRNA Prep (polyA); each library = pool of 4 cysts | each library pools four cysts |
| cysticercus, evaginated, 24–48 h | 6 | whole cyst, cultured, evaginated; host: pig skeletal muscle (naturally infected, Peru) | BioProject PRJNA1218421; GEO GSE288552; runs SRR32203145–SRR32203150 | NextSeq 500; paired, mean 70–73 nt; Illumina Stranded mRNA Prep (polyA); each library = pool of 4 cysts | each library pools four cysts |
| cysticercus, evaginated, 120 h | 6 | whole cyst, cultured, evaginated; host: pig skeletal muscle (naturally infected, Peru) | BioProject PRJNA1218421; GEO GSE288552; runs SRR32203139–SRR32203144 | NextSeq 500; paired, mean 72 nt; Illumina Stranded mRNA Prep (polyA); each library = pool of 4 cysts | each library pools four cysts |
| **Orrego et al. 2024** | | | | | |
| vesicular cyst, bladder wall | 3 | vesicular (parenchymal-type) cyst bladder wall; host: pig skeletal muscle (naturally infected, Peru) | BioProject PRJNA1108604; GEO GSE266860; runs SRR28957000–SRR28957002 | Illumina HiSeq 4000; paired, mean 150 nt; QIAseq FastSelect rRNA HMR removal (human/mouse/rat rRNA probes) + NEBNext Ultra II RNA (non-directional) | scolex and bladder-wall libraries come from the same three cysts; the pairing is not stated in the records |
| scolex | 3 | scolex dissected from vesicular cyst; host: pig skeletal muscle (naturally infected, Peru) | BioProject PRJNA1108604; GEO GSE266860; runs SRR28956998–SRR28956999, SRR28957006 | Illumina HiSeq 4000; paired, mean 150 nt; QIAseq FastSelect rRNA HMR removal (human/mouse/rat rRNA probes) + NEBNext Ultra II RNA (non-directional) | scolex and bladder-wall libraries come from the same three cysts; the pairing is not stated in the records |
| racemose cyst, bladder wall | 3 | racemose (subarachnoid) cyst bladder wall; host: human (neurosurgical resection, INCN Lima, Peru) | BioProject PRJNA1108604; GEO GSE266860; runs SRR28957003–SRR28957005 | Illumina HiSeq 4000; paired, mean 150 nt; QIAseq FastSelect rRNA HMR removal (human/mouse/rat rRNA probes) + NEBNext Ultra II RNA (non-directional) | – |
| **Wang et al. 2021** | | | | | |
| cysticercus, not cultured, second study | 1 | whole cysticercus (*Cysticercus cellulosae*); host: pig (*Cysticercus cellulosae*; China; host tissue not stated in GEO) | BioProject PRJNA328007; GEO GSE84086; runs SRR3745304 | Illumina HiSeq 4000; paired, mean 125 nt; not described (Illumina HiSeq 4000 PE) | – |
| **Expressed sequence tags (dbEST)** | | | | | |
| dbEST libraries | 7 | stage as labelled in dbEST: cysticercus 5 libraries; adult 2 libraries | BioSamples SAMN00152688, SAMN00152689, SAMN00153491, SAMN00153492, SAMN00168303, SAMN00168559, SAMN01125803 | Sanger; 74,730 sequences | – |

SRA, ENA, GenBank and WormBase ParaSite records retrieved between 2026-12-11 and 2026-12-12.

<sup>a</sup> Genotype labels follow the reads, not the records: libraries of one genotype carry the same homozygous bases at sites where the Mexican and Peruvian Illumina libraries are homozygous for different bases, and the 454 GS20 library carries both bases at such sites (a pool) (Table S7); the three Mexican libraries share one BioSample. 'Mexican' and 'Peruvian' name genotypes by the accession; the provenance of the Peruvian material cannot be verified.

<sup>b</sup> BioProject cited by the genome publication; it holds no runs.

<sup>c</sup> Mean read depth over the coding sequence of 678 single-copy genes (BUSCO metazoa odb10 set); second line: 95% bootstrap interval over genes. The five libraries used for read depth are the 'five interpretable libraries'; Mexican genotype A, GA IIx and the two Peruvian genotype 1 HiSeq libraries are the 'three Illumina libraries'.

<sup>d</sup> Share of all reads (or read pairs) assigned to pig or human, from a sample of the reads not mapped to the *T. solium* assembly.

<sup>e</sup> The TSOL18 unit of this run is at 29 times its single-copy depth, which is not explained; its count at the Y69 site shows only that Y69 is not at the fraction seen in the three genotypes with usable depth.

<sup>f</sup> Stool-derived eggs; the libraries contain the oncosphere and mostly genomic DNA. No oncosphere or adult RNA-seq of *T. solium* exists in the public archives; the genotype of the RNA-seq material was not determined.

–, not applicable; GA IIx, Illumina Genome Analyzer IIx; EST, expressed sequence tag; GEO, Gene Expression Omnibus; N50, length such that sequences of at least this length hold half of the assembly; BUSCO, benchmarking universal single-copy orthologues.

<!-- generated by workflow/18_figures/tables/t_material.py via workflow/18_figures/tablelib.py at 2026-12-13T11:20:01-05:00; wording check: figstyle.wording.check_text; names: figstyle.names (species) + nomenclature_synonyms.tsv (gene, transcript and protein names); key numbers: figstyle.numbers; do not edit -->
