# Reviewer 1, round 2 - verification scratch (read-only use of repository data)

All commands were run from the repository root with <= 4 threads and `nice -n 10`; nothing outside
`reviews/round2/reviewer1/` was written (temporary jellyfish hashes were kept in a session scratch directory
and are not part of the repository).

| file | what |
|---|---|
| `01_boundary_reads_bam.py` -> `boundary_reads_bam.txt` | reads at the TSOL18 unit boundary (contig_01408:5363/5364): junction (unit end -> unit start), continuous (unit end -> flank), other |
| `02_depth_and_clip_profile.py` -> `depth_clip_profile.txt` | 500-bp depth ratio along contig_01408 and clusters of soft-clip positions |
| `03_clip_landing.py` | where the clipped parts of the internal clip clusters map (SA tags) |
| `04_h69y_counts.py` | base counts at contig_01408:2240 (H69Y) per library |
| `05_make_target_kmers.py`, `06_kmer_copy_ratio.py` -> `kmer_copy_ratio.txt` | mapping-free copy number: 25-mers unique in the assembly from 678 single-copy BUSCO CDS (baseline), contig_01408, contig_02541 (TSOL16) and the Tso31 locus, counted in the trimmed reads of SRR646564 and SRR524725 with `jellyfish count -m 25 -C --if` |
| `07_junction_kmers.py`, `junction_kmers.fa` -> `junction_kmer_counts.txt` | copy number of each junction (25-mers spanning the breakpoint, >= 8 nt each side) relative to the BUSCO k-mer baseline |
| `tsol_contig01408_vs_tmul_To18_array.paf` | minimap2 (asm20) of T. solium contig_01408 against the T. multiceps To18 array region (LG5:18,170,001-18,270,000; `data/antigen_family/synteny/adhoc/tmul_18K_array.fa`) |

jellyfish commands (per library `R`):
`jellyfish count -m 25 -C -s 5M -t 4 --if targets.fa -o R.jf <(zcat data/reads/trimmed/R_1.fastq.gz) <(zcat data/reads/trimmed/R_2.fastq.gz)`

Further files:

| file | what |
|---|---|
| `08_bottleneck_sensitivity.py` -> `bottleneck_sensitivity.txt` | minimax join levels from the OAF prototype units to the nearest non-cestode and non-taeniid cestode unit on `data/antigen_family/r1/cluster/unit_edges.tsv.gz`, with successive removal of the bridging unit |
| `09_gc_diagnostic.py` -> `gc_diagnostic.txt` | GA IIx / Peru PE depth ratio per 500-bp window of contig_01408 against window GC; binomial checks of the Y69 fraction |

Notes. Scripts 05-07 take the scratch directory that holds `targets.fa`, `targets.tsv`, `asm.counts` and the
per-library `*.counts` / `*.junc.counts` dumps as first argument (06 also the run accession). The junction
sequences in `junction_kmers.fa` are 50-nt consensus sequences of reads soft-clipped at the named positions of
contig_01408 (25 nt each side of the breakpoint; SRR646564 and SRR524725 pooled); ten 25-mers per junction with
at least 8 nt on each side. The reference has an N at 5,364: reads continuing into the flank carry a 1-bp
deletion there, so the unit-to-flank junction was built without that base.
