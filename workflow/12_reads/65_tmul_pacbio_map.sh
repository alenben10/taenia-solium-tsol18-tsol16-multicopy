#!/usr/bin/env bash
# 65_tmul_pacbio_map.sh [stage ...]     stages: stats genome probe bait realign   (default: all, in this order)
#
# Task 3 of round 2 (sub-team B2): T. multiceps PacBio Sequel subreads of the assembled isolate (SRR6902695-97,
# BioSample SAMN04413755 = the BioSample of assembly GCA_001923025.3 / WBPS19 PRJNA307624) against the To18 array.
# Reads are streamed from the verified .sra files (fastq-dump -Z); no whole-run FASTQ is written.
#
#   stats   : per-read length table from the .sra (vdb-dump READ_LEN) -> tmul_pacbio/read_lengths/<RUN>.len.tsv.gz
#   genome  : all reads -> minimap2 -x map-pb --secondary=no (chaining coordinates, no base-level alignment) against
#             the whole T. multiceps genome -> tmul_pacbio/paf/<RUN>.genome.paf.gz  (depth baseline, read placement)
#   probe   : all reads -> minimap2 -x map-pb -c against a small probe set only (assembly-independent bait and unit
#             count): tmul_unit_A1u2 = LG5:18184033-18189398 (arm-1 unit 2, 5,366 bp, unit start defined by the
#             T. solium unit, see 61_xsp_unit_align.py), tsol_unit_1-5363 (contig_01408:1-5363) and 40 single-copy
#             control windows of 5,366 bp (ctrl_<gene>, from 64_tmul_control_windows.py)
#             -> tmul_pacbio/probe/<RUN>.probe.paf.gz   (reads are the queries, so every unit copy on a read is reported)
#   bait    : reads with a hit to either unit probe, or with a genome alignment in LG5:17,900,001-18,460,000 (the 18K array
#             region +-200 kb), LG5:15,240,001-15,660,000 (single unit + flank, locus L357, +-200 kb) or on
#             tig00000413_pilon (locus L423) -> tmul_pacbio/baited/tmul_18K_baited.fq.gz (+ .ids.txt)
#   realign : baited reads -> minimap2 -ax map-pb (base-level, with secondaries off) against the whole genome ->
#             tmul_pacbio/bam/baited_vs_genome.bam (sorted, indexed); region BAM LG5:17,900,001-18,460,000.
#
# Threads: minimap2 -t 2 in 'genome' and 'realign', -t 1 in 'probe' (+1 for fastq-dump); everything at nice -n 10.
# Command: bash workflow/12_reads/65_tmul_pacbio_map.sh            (re-runnable; finished stages are skipped
#          because each writes a .done marker; delete the marker to redo a stage)
set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
. "$(dirname "${BASH_SOURCE[0]}")/_env.sh"
export PATH="$ENVBIN:$PATH"
X="$REPO/data/reads_xspecies"; P="$X/tmul_pacbio"
GEN="$REPO/data/antigen_family/genomes/tmul.fa"
TSOLREF="$REPO/data/reads/ref/tsol_wbps_mt.fa"
RUNS=(SRR6902695 SRR6902696 SRR6902697)
mkdir -p "$P"/{read_lengths,paf,probe,baited,bam,logs,ref}
LOGF="$P/logs/65_map.log"
STAGES=("$@"); [ ${#STAGES[@]} -gt 0 ] || STAGES=(stats genome probe bait realign)
say() { echo "$(date -Is) $*" | tee -a "$LOGF"; }
dump() { nice -n 10 fastq-dump -Z --defline-seq '@$ac.$si' --defline-qual '+' "$X/sra/$1.sra" 2>>"$P/logs/fastq-dump_$1.log"; }

for st in "${STAGES[@]}"; do
case "$st" in
stats)
  [ -f "$P/read_lengths/stats.done" ] && { say "stats: done before"; continue; }
  for r in "${RUNS[@]}"; do
    say "stats $r"
    nice -n 10 vdb-dump -T SEQUENCE -C SPOT_ID,READ_LEN -f tab "$X/sra/$r.sra" | gzip -1 > "$P/read_lengths/$r.len.tsv.gz"
  done
  touch "$P/read_lengths/stats.done" ;;
genome)
  [ -f "$P/ref/tmul.map-pb.mmi" ] || nice -n 10 minimap2 -x map-pb -t 2 -d "$P/ref/tmul.map-pb.mmi" "$GEN" 2>>"$LOGF"
  for r in "${RUNS[@]}"; do
    [ -f "$P/paf/$r.genome.done" ] && { say "genome $r: done before"; continue; }
    say "genome $r start"
    dump "$r" | nice -n 10 minimap2 -x map-pb -t 2 --secondary=no "$P/ref/tmul.map-pb.mmi" - 2>>"$P/logs/minimap2_genome_$r.log" \
      | gzip -1 > "$P/paf/$r.genome.paf.gz"
    touch "$P/paf/$r.genome.done"; say "genome $r end"
  done ;;
probe)
  # probes.fa (unit probes + 40 single-copy control windows of the same length) is written by 64_tmul_control_windows.py
  [ -s "$P/ref/probes.fa" ] || "$ENVBIN/python" "$REPO/workflow/12_reads/64_tmul_control_windows.py"
  for r in "${RUNS[@]}"; do
    [ -f "$P/probe/$r.probe.done" ] && { say "probe $r: done before"; continue; }
    say "probe $r start"
    dump "$r" | nice -n 10 minimap2 -x map-pb -c -t 1 "$P/ref/probes.fa" - 2>>"$P/logs/minimap2_probe_$r.log" \
      | gzip -1 > "$P/probe/$r.probe.paf.gz"
    touch "$P/probe/$r.probe.done"; say "probe $r end"
  done ;;
bait)
  [ -f "$P/baited/bait.done" ] && { say "bait: done before"; continue; }
  say "bait ids"
  { for r in "${RUNS[@]}"; do zcat "$P/probe/$r.probe.paf.gz" | awk -F'\t' '$6 ~ /_unit/' | cut -f1; done
    for r in "${RUNS[@]}"; do zcat "$P/paf/$r.genome.paf.gz" | awk -F'\t' '
      ($6=="LG5" && $9>17900000 && $8<18460000) || ($6=="LG5" && $9>15240000 && $8<15660000) || $6=="tig00000413_pilon" {print $1}'; done
  } | sort -u > "$P/baited/tmul_18K_baited.ids.txt"
  say "bait: $(wc -l < "$P/baited/tmul_18K_baited.ids.txt") read ids"
  rm -f "$P/baited/tmul_18K_baited.fq.gz"
  for r in "${RUNS[@]}"; do
    dump "$r" | nice -n 10 seqkit grep -j 1 -f "$P/baited/tmul_18K_baited.ids.txt" | gzip -6 >> "$P/baited/tmul_18K_baited.fq.gz"
  done
  seqkit stats -T "$P/baited/tmul_18K_baited.fq.gz" | tee -a "$LOGF"
  touch "$P/baited/bait.done" ;;
realign)
  say "realign start"
  nice -n 10 minimap2 -ax map-pb -t 2 --secondary=no -Y "$P/ref/tmul.map-pb.mmi" "$P/baited/tmul_18K_baited.fq.gz" 2>>"$P/logs/minimap2_realign.log" \
    | nice -n 10 samtools sort -@ 0 -m 1500M -T "$P/bam/tmp_sort" -o "$P/bam/baited_vs_genome.bam" -
  samtools index "$P/bam/baited_vs_genome.bam"
  samtools view -b -o "$P/bam/region_LG5_17.90-18.46Mb.bam" "$P/bam/baited_vs_genome.bam" LG5:17900001-18460000
  samtools index "$P/bam/region_LG5_17.90-18.46Mb.bam"
  say "realign end" ;;
*) echo "unknown stage $st"; exit 1 ;;
esac
done
