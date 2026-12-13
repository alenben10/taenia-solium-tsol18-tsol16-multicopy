# Figure: read-backed variation in *T. solium* (fig_read_variants.png / .pdf)

Script: `workflow/12_reads/28_fig_variants.py` (agent F). Every plotted value is in
`fig_read_variants_data.tsv` (columns `panel`, `element`, `series`, `x`, `y`, `ci95_lo`, `ci95_hi`, `n`, `extra`,
`source`). Nothing is recomputed from reads; the figure re-plots tables of agents B, C1 and C2.

**Libraries and colours.** The same library styles as agent B2's depth figures (`18_figlib.py`): hue = isolate /
genotype group, marker shape and fill = library. Blue filled circle: SRR524725, Mexico TsM, Illumina GA IIx.
Aqua: the Mexican 454 libraries (SRR522869 Titanium, filled circle — the reference genotype; SRR522868 GS20, open
triangle — a pool). Orange: the Peruvian pig-cyst Illumina genotype, two libraries of one genotype (SRR646564 HiSeq
paired-end "PE", filled circle / filled bars / solid line; SRR650708 HiSeq mate-pair "MP", open square / open bars /
dashed line). Grey open diamond: SRR644531, Peruvian 454, a second Peruvian genotype. Black star: the WBPS19
reference assembly. Blue, orange and aqua are the three hues of the repository palette that pass the
colour-vision-deficiency check for all pairs (dataviz validator, `--pairs all`); libraries sharing a hue are
separated by marker, fill and line style, and every library is also named in text.

**(a) Heterozygous-looking SNVs concentrate in collapsed sequence.** Density of SNVs called heterozygous (diploid
`bcftools call -m`, call set CS1, QUAL ≥ 30, GT het) per kb of sequence, by the GC-corrected depth ratio of the
library's own 1-kb window (ratio 1 = single-copy BUSCO depth). Mask: nuclear contigs, not host-like, not the NUMT
candidate, > 5 bp from an indel, per-sample DP ≥ 8 (no upper bound), every overlapping 74-mer unique in the genome.
Lines with markers: GT het only; thin dotted lines: additionally allele balance 0.2–0.8 and both alleles on
both strands. Grey band:
single-copy windows (0.5–1.5). The inset gives the density in all windows ≥ 1.5× divided by the density in
0.5–1.5× windows: 189× (Mexico), 154× (Peru PE), 227× (Peru MP) for GT het (source group rows; 11.1 vs 0.059,
14.0 vs 0.091, 13.0 vs 0.057 per kb), and 271× / 196× / 265× with the allele-balance/strand filter (derived here as
Σ sites / Σ bp over the bins). GT-het density in the single-copy bins 0.018–0.93 per kb; ≥ 5× windows 23–26 per kb.
n per bin (sites and bp) is in the data table: 4.3 kb to 90.4 Mb per bin (Mexico 0.8–1.2 bin: 1,785 sites in
69.1 Mb).
Reading: intermediate-frequency "heterozygous" calls are overwhelmingly paralogous sequence variants (PSVs) from
copies collapsed onto one assembled locus, not alleles. The < 0.5 bin is very small (0.21 Mb Mexico; 8.4 kb and
4.3 kb in the Peruvian libraries) and its high values (0.64, 11.4, 13.9 per kb) are not interpreted.
Source: `fig_het_vs_depth_data.tsv` (agent C1).

**(b) Genome-wide diversity and divergence in the callable single-copy genome.** Points = SNVs per Mb, bars =
95 % block-bootstrap intervals (1,000 resamples of 100-kb blocks; agent C1), labels = value (CI) and n sites.
Callable = static mask (nuclear, non-host, non-NUMT, 1-kb window depth ratio < 1.5 in all three Illumina runs,
unique 74-mers; 96.56 Mb) ∩ per-run depth window ∩ > 5 bp from indels. Top: filtered heterozygous SNVs within one
library (QUAL ≥ 30, MQBZ ≥ −4, GQ ≥ 20, minor allele ≥ 0.2, both alleles on both strands, SP ≤ 30): 2.1
(1.5–2.8, n = 178), 2.9 (2.1–3.9, n = 264), 3.6 (2.7–4.7, n = 307) per Mb; per-run callable 85.2 / 91.4 / 85.6 Mb;
these are upper bounds for true heterozygosity (panel a). Middle: fixed differences (opposite homozygotes) on the
jointly callable sequence of each pair: Mexico Illumina vs Peru PE 34.5 (27.0–42.7, n = 2,789 in 80.9 Mb), vs
Peru MP 33.4 (26.2–41.4, n = 2,552 in 76.4 Mb), Peru PE vs Peru MP 0 (0 in 81.4 Mb). Bottom: homozygous
non-reference SNVs of each library, i.e. differences from the WBPS19 reference genotype (per-run callable sequence;
not a joint comparison): Mexico Illumina 20.9 (17.6–24.7, n = 1,784), Peru PE 27.2 (21.0–33.8), Peru MP 25.7
(19.8–31.9). The WBPS19 consensus follows the genotype of the Mexican 454 Titanium library SRR522869, not that of the
Mexican Illumina library, so the 20.9 per Mb are mostly differences between two TsM genotypes (≤ ~2 per Mb can be
consensus errors; agent C1).
Lower block ("which libraries carry the same genotype"): a qualitative summary of the identity tests, one column per
genotype; the right-hand notes give the deciding number from `sample_identity.tsv` / `sample_identity_notes.md`:
SRR522869 shows only the reference allele at 91 % of 1,744 Mexican-Illumina hom-alt sites (≥ 2 reads); SRR522868
shows both alleles at 22–31 % of scored sites and carries two mitotypes, so it is drawn as a pool of the two TsM
genotypes (open symbols; which genotypes exactly is an inference from the mitochondrial minor alleles);
SRR646564 and SRR650708 have 0 fixed differences in 81.4 Mb and identical mitogenomes; SRR644531 shows only the
reference allele at 45 % of 1,002 sites where both Peruvian Illumina libraries are hom-alt. 454 libraries are
scored only at Illumina-discovered sites (2–10× depth) and have no per-Mb values.
Source: `diversity_genomewide.tsv` (rows `site_class = all`), `sample_identity.tsv` (agent C1).

**(c) Coding variable sites of the named antigens on the protein.** One track per locus: TSOL18 (L050), TSOL16
(L079), Tso31 (L012) and the four TSO45-type loci L011, L014, L047, L119 (WBPS19 coordinates, curated models of
`results/antigen_family/family_loci.tsv`; model status under each name: L011 is cut by the contig edge, L014 is a
disrupted model, L119 an incomplete alignment). The grey bar is the protein (SP = signal peptide 1..cleavage site,
deepsig, else sigcleave; FnIII = OAF FnIII domains of `fnIII_domains_OAF`; light = linker; C-term = after the last
domain), the same region rule as agent C2's annotator. Plotted: every variable site whose consequence on the
WBPS19 model is synonymous (circle), nonsynonymous (triangle) or frameshift (cross) — 53 site-alleles at 51
positions (41 nonsynonymous, 8 synonymous, 4 frameshift indels; L050 1, L079 2, L011 23, L014 2, L047 1, L119 24).
Sites = union of bcftools and freebayes calls (MAPQ ≥ 0 and ≥ 20) over locus ± 2 kb in the three Illumina runs
(agent C2). Symbols are spread horizontally to avoid overlap; a thin line leads to the true residue (indels: the
residue in the label of `aa_change`). Below each symbol, three bars give the allele fraction (0–1; dashed guide =
0.5) in Mexico Illumina / Peru PE / Peru MP: fragment-level counts, base quality ≥ 20, duplicates excluded,
non-proper pairs kept, all MAPQ (`AF_<run>` of `named_antigen_site_matrix.tsv`; read depth per site in the data
table, column `n`). Fill = site class, derived from agent C2's per-run classes: **filled** = variant present at
intermediate fraction (PSV, single-copy-polymorphic, depth-ambiguous, multimap-only or fixed class) in the Mexican
Illumina library and in ≥ 1 Peruvian library ("paralogous variant shared by Mexico and Peru"; 38, of which 35 are
C2's `psv_shared_all_illumina`; the other 3 are V179F and A177A of L011, absent in Peru MP at its low depth, and
T154A, MAPQ-0-only in Mexico); **open** = `library_discordant_in_collapsed` in a Peruvian library (13: present in
Peruvian Illumina reads and in a Mexican 454 library, absent from the Mexican Illumina library — not an isolate
difference); **pink** = variable in one isolate's Illumina library only (2: L047 V68G, Mexico AF 0.11 of 28 reads, Peru PE 0 of 10
reads, Peru MP 0.11 of 9 reads (`low_depth`); L119 S71S, Mexico `sample_specific_in_collapsed`, AF 0.11). Bold labels =
read-supported published variants: TSOL18 H69Y (AF017788), TSOL16 T37M + Y38H (TSOL16B-type, always on one
fragment), TSO45-1A E20K + E91K (L119). Left of each track: GC-corrected all-alignment CDS-union depth ratio
(1 = single copy) in Mexico / Peru PE / Peru MP (`locus_depth_copy_number.tsv`, agent B; 95 % CIs in the data
table). Tso31 (L012, ratio 1.04–1.22) has no variable site in any of the seven runs over the locus ± 2 kb. No
coding site is a fixed Mexico-vs-Peru difference (0 of 53; across all 91 family/oncA-like regions agent C2 finds
4 fixed SNVs, none in a CDS, and one 4.6-kb deletion of L013 in Peru).

**What the figure does not show.**
* (a)/(b): the 454 and Zambian runs (no genome-wide calls), collapsed sequence (~21 % of the assembly is outside
  the callable mask), indels, d_xy/π (they agree with the fixed-difference counts; `diversity_genomewide.tsv`),
  and site classes (CDS/intron/intergenic).
* (b): whether two genetically identical libraries come from one DNA extraction or from identical sibling cysts;
  which reads built which assembly. "Genotype" means one homozygous genotype at the tested sites, not a pedigree.
* (c): non-coding sites at these loci (57 flank/UTR and 6 intron site-alleles), other family loci (Tso31-like
  L013/L111, the 168-bp TSO45-type fragment O185 whose variation is MAPQ-0-only), allele fractions of the 454 and
  Zambian runs and at MAPQ ≥ 20 (both in `named_antigen_site_matrix.tsv`), confidence intervals of allele
  fractions, which assembled or unassembled copy carries each variant, and phasing beyond single fragments.
  Consequences are relative to the WBPS19 models; for partial/disrupted models (L011, L014, L119) residue numbers
  are model residues, not necessarily those of the published proteins. Depth ratios are relative dosage, not copy
  counts; between-library differences exceed the per-library CIs (agent B).
* The locus depth ratios are read from agent B's table at run time; if that table is regenerated, re-run the
  script.
