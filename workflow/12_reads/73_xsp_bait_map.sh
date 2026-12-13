#!/usr/bin/env bash
# 73: bait read pairs that share sequence with the named-type loci (+-20 kb), the 18K units / flanks (+-20 kb) and
#     300 single-copy BUSCO genes (+-2 kb), then map ALL baited pairs to the WHOLE assembly with bwa-mem2 so that
#     placement competes genome-wide (round 2, S2-06 mapping check; S1-04 TSA18 read support).
#
# Stage 'regions' (python 74 regions <sp>) makes data/reads_xspecies/<sp>/bait/bait.fa.
# Per run (both mates; nothing written as a whole-run FASTQ):
#   pass 1  fastq-dump -Z --split-spot <RUN>.sra | minimap2 -x sr -t 1 --secondary=no bait.fa -   -> spot names
#           with any hit (either mate)                                  -> bait/<RUN>.ids
#   pass 2  fastq-dump -Z --split-spot <RUN>.sra | awk (keep both mates of every listed spot) | gzip
#                                                                       -> bait/<RUN>.baited.fq.gz (interleaved)
#   map     bwa-mem2 mem -p -t $THREADS (whole assembly) | samtools fixmate -m | sort | markdup -> bam/<RUN>.bam(.bai)
#           (duplicates MARKED, not removed). The baited FASTQ is then deleted (the BAM keeps every baited read,
#           mapped or not) and the deletion logged in data/reads_xspecies/logs/deleted_files.tsv.
# The bwa-mem2 index (data/reads_xspecies/<sp>/bwaidx/) is deleted, and logged, after the last run of the species.
# Inputs : data/reads_xspecies/sra/<RUN>.sra; data/antigen_family/genomes/<sp>.fa; outputs of 70 (targets) for 74 regions
# Outputs: data/reads_xspecies/<sp>/bait/<RUN>.ids, <RUN>.bait_stats.tsv; data/reads_xspecies/<sp>/bam/<RUN>.bam(.bai),
#          <RUN>.flagstat.txt, <RUN>.markdup.txt; logs data/reads_xspecies/logs/73_<sp>_<RUN>.log
# Command (repo root): THREADS=1 bash workflow/12_reads/73_xsp_bait_map.sh <sp> [RUN ...]
#   Threads: minimap2 1, bwa-mem2 $THREADS (default 1; 2 only when nothing else of this work runs), samtools 1.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd "$HERE/../.." && pwd)"
. "$HERE/_env.sh"
SP="$1"; shift || true
THREADS="${THREADS:-1}"
case "$SP" in
  tmul) RUNS_DEFAULT="SRR3103080" ;;
  tsag) RUNS_DEFAULT="SRR2890401 SRR2890402" ;;
  tasi) RUNS_DEFAULT="SRR2890209 SRR2890205" ;;
  *) echo "species must be tmul, tsag or tasi" >&2; exit 1 ;;
esac
RUNS="${*:-$RUNS_DEFAULT}"
W="$REPO/data/reads_xspecies/$SP"
BD="$W/bait"; MD="$W/bam"; ID="$W/bwaidx"; LOGD="$REPO/data/reads_xspecies/logs"
mkdir -p "$BD" "$MD" "$LOGD"
PY="$ENVBIN/python"
GENOME="$REPO/data/antigen_family/genomes/$SP.fa"
[ -s "$BD/bait.fa" ] || nice -n 10 "$PY" "$HERE/74_xsp_depth_named.py" regions "$SP"

logdel () {  # path reason
  local p="$1" r="$2" sz
  [ -e "$p" ] || return 0
  sz=$(du -sb "$p" | cut -f1)
  [ -s "$LOGD/deleted_files.tsv" ] || printf "path\tbytes\tmd5_or_n_reads\tdate\treason\n" > "$LOGD/deleted_files.tsv"
  printf "%s\t%s\t%s\t%s\t%s\n" "${p#$REPO/}" "$sz" "not recorded" "$(date -Is)" "$r" >> "$LOGD/deleted_files.tsv"
  rm -rf "$p"
}

for RUN in $RUNS; do
  L="$LOGD/73_${SP}_$RUN.log"
  SRA="$REPO/data/reads_xspecies/sra/$RUN.sra"
  if [ -s "$MD/$RUN.bam.bai" ]; then echo "[73] $RUN: BAM exists, skipped" >&2; continue; fi
  if [ ! -s "$BD/$RUN.ids" ]; then
    echo "[73] $RUN pass 1 (bait) $(date -Is)" | tee -a "$L" >&2
    nice -n 10 "$ENVBIN/fastq-dump" -Z --split-spot "$SRA" 2>>"$L" \
      | nice -n 10 "$ENVBIN/minimap2" -x sr -t 1 --secondary=no "$BD/bait.fa" - 2>>"$L" \
      | cut -f1 | sed 's#/[12]$##' | uniq > "$BD/$RUN.ids.tmp"   # minimap2 appends /1 /2 to paired names
    sort -u "$BD/$RUN.ids.tmp" > "$BD/$RUN.ids"; rm -f "$BD/$RUN.ids.tmp"
  fi
  if [ ! -s "$BD/$RUN.baited.fq.gz" ]; then
    echo "[73] $RUN pass 2 (extract $(wc -l < "$BD/$RUN.ids") spots) $(date -Is)" | tee -a "$L" >&2
    nice -n 10 "$ENVBIN/fastq-dump" -Z --split-spot "$SRA" 2>>"$L" \
      | nice -n 10 awk 'NR==FNR{k[$1]=1; next} FNR%4==1{n=substr($1,2); keep=(n in k)} keep' "$BD/$RUN.ids" - \
      | nice -n 10 gzip -1 > "$BD/$RUN.baited.fq.gz.tmp"
    mv "$BD/$RUN.baited.fq.gz.tmp" "$BD/$RUN.baited.fq.gz"
  fi
  NREC=$(nice -n 10 zcat "$BD/$RUN.baited.fq.gz" | awk 'END{print NR/4}')
  printf "run\tspots_baited\treads_baited\tbait_bp\n%s\t%s\t%s\t%s\n" "$RUN" "$(wc -l < "$BD/$RUN.ids")" "$NREC" \
    "$(awk -F'\t' '{s+=$3-$2} END{print s}' "$BD/bait_regions.bed")" > "$BD/$RUN.bait_stats.tsv"
  if [ ! -s "$ID/$SP.fa.bwt.2bit.64" ]; then
    echo "[73] bwa-mem2 index $(date -Is)" | tee -a "$L" >&2
    mkdir -p "$ID"; ln -sf "$GENOME" "$ID/$SP.fa"
    nice -n 10 "$ENVBIN/bwa-mem2" index "$ID/$SP.fa" >>"$L" 2>&1
  fi
  echo "[73] $RUN map $(date -Is)" | tee -a "$L" >&2
  nice -n 10 "$ENVBIN/bwa-mem2" mem -t "$THREADS" -p -R "@RG\tID:$RUN\tSM:${SP}_$RUN\tPL:ILLUMINA" "$ID/$SP.fa" \
      "$BD/$RUN.baited.fq.gz" 2>>"$L" \
    | nice -n 10 "$ENVBIN/samtools" fixmate -m - - \
    | nice -n 10 "$ENVBIN/samtools" sort -m 1500M -T "$MD/$RUN.sorttmp" -o "$MD/$RUN.fixmate.bam" -
  nice -n 10 "$ENVBIN/samtools" markdup -s "$MD/$RUN.fixmate.bam" "$MD/$RUN.bam" 2> "$MD/$RUN.markdup.txt"
  rm -f "$MD/$RUN.fixmate.bam"
  nice -n 10 "$ENVBIN/samtools" index "$MD/$RUN.bam"
  nice -n 10 "$ENVBIN/samtools" flagstat "$MD/$RUN.bam" > "$MD/$RUN.flagstat.txt"
  logdel "$BD/$RUN.baited.fq.gz" "baited interleaved FASTQ of $RUN ($NREC reads); every read is in bam/$RUN.bam (mapped or unmapped); regenerable by 73 pass 2"
  echo "[73] $RUN done $(date -Is)" | tee -a "$L" >&2
done
# delete the index after the last run of the species
ALL=1; for RUN in $RUNS_DEFAULT; do [ -s "$MD/$RUN.bam.bai" ] || ALL=0; done
if [ "$ALL" = 1 ] && [ -d "$ID" ]; then
  logdel "$ID" "bwa-mem2 index of $SP.fa (regenerable: bwa-mem2 index); all runs of $SP mapped"
fi
