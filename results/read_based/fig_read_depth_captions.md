# Captions: read-depth figures (agent B2)

Scripts: `workflow/12_reads/18_fig_depth_tracks.py`, `workflow/12_reads/18_fig_copy_number_overview.py`
(style: `18_figlib.py`, which imports `workflow/10_antigen_family/figstyle.py`). Plotted data:
`fig_read_depth_loci_data.tsv` (+ `fig_read_depth_loci_null.tsv`), `fig_copy_number_overview_data.tsv`.

Library encoding, used in both figures. Hue marks the isolate/genotype group and marker or line style marks the
library. Only three hues are used because the colour-blind check (`validate_palette.js --pairs all`) fails for
four or more.
* blue, filled circle, solid line: Mexico TsM genotype A, Illumina GA IIx 2x74 (SRR524725)
* aqua, filled circle, solid line: Mexico TsM reference genotype, 454 Titanium (SRR522869)
* aqua, open triangle, dashed line: Mexico TsM pool of >= 2 genotypes, 454 GS20 (SRR522868)
* orange, filled circle, solid line: Peru genotype 1, HiSeq paired-end (SRR646564)
* orange, open square, dashed line: Peru genotype 1, HiSeq mate-pair (SRR650708). This is the same genotype as
  SRR646564, in a second library.
* light grey diamond, dotted line: Peru genotype 2, 454 (SRR644531). Shown for completeness but not
  interpretable: single-copy genes in this library range from 0.04x to 4.0x (2.5-97.5 %).

## fig_read_depth_loci (normalised read depth along the TSOL18, TSOL16 and Tso31/TSO45 contigs)

**Plotted quantity.** Normalised read depth along three WBPS19 contigs in six libraries.

**Normalisation.**
* Depth: mean read depth per bin, counting all alignments (MAPQ >= 0). Unmapped, secondary, QC-fail and
  duplicate-marked reads are excluded, and overlapping mates are counted once (mosdepth -F 1796).
* Divisor: the library's single-copy baseline, i.e. the median depth over the CDS of 678 complete single-copy
  BUSCO metazoa_odb10 genes.
* GC correction: the result is also divided by the library's GC curve (window scale), evaluated at the GC of
  the 1-kb context centred on the bin.
* Ratio 1 = the dosage of single-copy genes, i.e. one copy per haploid genome.

**Bins.** 200 bp for the Illumina libraries and 500 bp for the 454 libraries.

**Unique-only depth.** Depth at MAPQ >= 20 (Illumina libraries only; own baseline and GC curve) is drawn as a
short dotted segment only in bins where it differs from the all-alignment ratio by more than 10 %. This happens
in just three bins, all at contig_00794:36.4-36.8 kb inside L014 (multimap group with L004):
* GA IIx: 4.07 all alignments vs 2.76 unique;
* mate-pair: 3.10 vs 0.87 and 2.68 vs 1.27.

Everywhere else on these contigs (TSOL18, TSOL16, Tso31, L013) unique-only depth equals all-alignment depth.

**Grey band (single-copy null).** The 2.5-97.5 % range of the same binned ratio in 400 random single-copy
BUSCO gene spans, combined over the five interpretable libraries at each library's own bin size: 0.52-1.59.
Per library (`fig_read_depth_loci_null.tsv`):

| library | bin size | null range |
|---|---|---|
| SRR524725 | 200 bp | 0.62-1.53 |
| SRR646564 | 200 bp | 0.69-1.37 |
| SRR650708 | 200 bp | 0.63-1.48 |
| SRR522869 | 500 bp | 0.52-1.59 |
| SRR522868 | 500 bp | 0.64-1.45 |
| SRR644531 | 500 bp | 0-6.3 |

**Annotation.** Triangles at the top edge mark bins clipped at the axis maximum. Black boxes are CDS exons of
the modelled loci (tsol_curated.gff3), with the strand shown by > or <.

**Panels.**
* **(a) contig_01408.** TSOL18 (L050) and the H69Y site (position 2,240). The shaded segment is the 5,363-bp
  head-to-tail tandem repeat unit (contig positions 1-5,363). The vertical line is the junction: reads
  soft-clipped at 5,364 continue at contig position 2 (`tandem_junction_evidence.tsv`).
* **(b) contig_02541.** TSOL16 (L079) and the two TSOL16B-type sites (4,602 and 4,604). The whole 6.7-kb contig
  is at 4-5x; no junction lies inside it.
* **(c) contig_00794.** Tso31/TSO45 array with L011, O158, L012, L013 and L014. The shaded block
  (22,629-27,211, 1-based) is the 4,585-bp homozygous deletion in Peru genotype 1 (`structural_family_loci.tsv`).

## fig_copy_number_overview (per-locus ratios, genome-wide context, library reproducibility)

**(a) Per-locus ratios.**
* Loci: every OAF locus (52 modelled + 19 ORF-only fragments) and the 18 oncA-like genes, n = 89.
* Quantity: the GC-corrected all-alignment depth ratio over the locus CDS union (`copy_number_cross_library.tsv`),
  one marker per library.
* Grey vertical bar: the range over the five interpretable libraries (SRR644531 excluded).
* Order: loci are grouped by tier, then sorted by median ratio. The tiers are named-subfamily core loci (10),
  other complete models (11), other modelled loci (32; partial or incomplete), ORF-only fragments (18; O185 is
  in the core tier) and oncA-like (18).
* Named antigens are labelled on the x axis. Black squares below the axis mark loci whose CDS is >= 50 %
  RepeatMasker-annotated.
* Grey band: 2.5-97.5 % of the same ratio for the 678 single-copy BUSCO odb10 genes, combined over the five
  interpretable libraries (0.63-1.48).
* Log scale. Values below 0.05 are drawn at 0.05.

**(b) Genome-wide context.** Empirical cumulative distribution of the per-gene CDS ratio, taken as the median
of the three Illumina libraries, for four sets:

| set | n |
|---|---|
| all WBPS protein-coding genes | 12,356 |
| genes in T. solium orthogroups with >= 10 WBPS members (`tsol_gene_orthology.tsv`) | 1,159 |
| OAF loci | 71 |
| oncA-like loci | 18 |

Grey band = the single-copy null as in (a). Dotted line = 1.5. The Illumina median is used because the
454 libraries are noisier; per-library numbers are in `gene_ratio_context.tsv`.

**(c) Library-to-library reproducibility.**
* Quantity: median (marker) and 2.5-97.5 % range (bar) of log2(ratio in library A / ratio in library B) over
  non-overlapping 1-kb windows with >= 500 ACGT bases. Mitochondrial contigs are excluded, as are windows
  with zero depth in either library.
* Binning: windows are binned by the geometric mean of the two ratios. Window counts per bin are 2,316-94,125
  (`library_reproducibility.tsv`).
* Pairs:
  * Peru genotype 1 mate-pair vs paired-end: same genotype, so the difference is technical only.
  * Mexico 454 Titanium vs GA IIx, and Mexico 454 GS20 pool vs GA IIx: these differ in platform AND
    genotype.
  * Peru genotype 1 PE vs Mexico GA IIx: these differ in Illumina platform AND genotype.

**Why panel (c).** It was chosen over a spike-in or a window-histogram panel because it shows two things the
text relies on:
* the technical error of a single-library ratio at each copy level;
* the systematic offset between the 454 libraries and the GA IIx library, which appears only in collapsed
  sequence and is roughly constant across ratio bins.

The genome-wide window fractions are given in `collapsed_summary.tsv` and `depth_headlines.md`.
