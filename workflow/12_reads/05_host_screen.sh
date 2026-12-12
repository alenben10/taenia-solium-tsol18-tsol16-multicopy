#!/usr/bin/env bash
# 05_host_screen.sh index            - download check + combined pig/human minimap2 index (low-memory: -I 1G parts)
# 05_host_screen.sh refcheck [threads] - reference contigs vs host index (threads default 3)
# 05_host_screen.sh <run> [threads]  - host / contaminant screen of reads NOT mapped to T. solium
#
# Host references (Ensembl release 116, verified with the BSD `sum` values in Ensembl CHECKSUMS):
#   Sus_scrofa.Sscrofa11.1.dna.toplevel.fa.gz, Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz
#   combined into one index with sequence-name prefixes ssc_ / hsa_ so each read is aligned to both genomes at once.
# Per run:
#   1. pairs with BOTH mates unmapped to tsol_wbps_mt.fa (primary records, flag 12 set; SE: flag 4), read from the
#      BAM's unplaced section ('*'); pairs with >=1 mapped mate count as T. solium-mapped.
#   2. seeded random subsample of those pairs: samtools view --subsample-seed 11 --subsample f, f = min(1, 1e6/n)
#      (selection by read-name hash, so mates stay together); converted to FASTQ.
#   3. minimap2 -ax sr --secondary=yes -N 10 against the combined index (--split-prefix for correct merging).
#   4. 05_classify_host.py: per pair, best alignment score (AS) per species summed over mates; a mate counts only if
#      AS >= read length (e.g. >= ~90% identity over the full read, or a perfect match over >= half the read);
#      pig if S_pig - S_human >= 10, human if S_human - S_pig >= 10, ambiguous otherwise, unclassified if neither
#      species has a qualifying alignment. Unclassified reads: GC, low-complexity, adapter checks.
# threads: minimap2 -t; default 3 as run by agent A (pass 2 under a 2-thread cap). The index step uses -t 2.
# Output: data/reads/host/screen/<run>.* and a row in results/read_based/host_fraction.tsv
set -euo pipefail
REPO="$(cd "$(dirname "$0")/../.." && pwd)"
. "$(dirname "${BASH_SOURCE[0]}")/_env.sh"  # sets ENVBIN (override: ADHESOME_READS_BIN)
ENVB="$ENVBIN"; export PATH="$ENVB:$PATH"
H="$REPO/data/reads/host"; S="$H/screen"; LOG="$REPO/data/reads/logs"; mkdir -p "$S" "$LOG"
PIG=Sus_scrofa.Sscrofa11.1.dna.toplevel.fa.gz
HUM=Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz
MMI="$H/host_ssc11_grch38.sr.I1G.mmi"

if [[ "$1" == index ]]; then
  exec >> "$LOG/05_host_index.log" 2>&1
  echo "=== $(date -Is) index"
  cd "$H"
  B=https://ftp.ensembl.org/pub/release-116/fasta
  [[ -s CHECKSUMS.sus_scrofa ]] || curl -s -o CHECKSUMS.sus_scrofa $B/sus_scrofa/dna/CHECKSUMS
  [[ -s CHECKSUMS.homo_sapiens ]] || curl -s -o CHECKSUMS.homo_sapiens $B/homo_sapiens/dna/CHECKSUMS
  [[ -s $PIG ]] || nice -n 10 curl -sS -C - --retry 5 -O $B/sus_scrofa/dna/$PIG
  [[ -s $HUM ]] || nice -n 10 curl -sS -C - --retry 5 -O $B/homo_sapiens/dna/$HUM
  for pair in "$PIG CHECKSUMS.sus_scrofa" "$HUM CHECKSUMS.homo_sapiens"; do
    set -- $pair
    exp=$(awk -v f="$1" '$3==f{print $1, $2}' "$2"); got=$(sum "$1" | awk '{print $1+0, $2}')
    exp=$(echo "$exp" | awk '{print $1+0, $2}')
    echo "$1 expected(sum,blocks)=$exp got=$got"
    [[ "$exp" == "$got" ]] || { echo "CHECKSUM MISMATCH $1"; exit 2; }
    echo -e "$1\tensembl_release_116\tsum_expected=$exp\tsum_got=$got\tmd5=$(md5sum "$1" | cut -d' ' -f1)" >> host_checksums_verified.tsv
  done
  if [[ ! -s "$MMI" ]]; then
    t0=$(date +%s)
    nice -n 10 minimap2 -t 2 -x sr -I 1G -d "$MMI" \
      <( { zcat $PIG | sed 's/^>/>ssc_/'; zcat $HUM | sed 's/^>/>hsa_/'; } )
    echo "index seconds=$(( $(date +%s) - t0 ))"
  fi
  touch "$H/HOST_INDEX.done"
  exit 0
fi

if [[ "$1" == refcheck ]]; then
  # Does the T. solium reference itself contain host-derived sequence? (host reads would then map to T. solium
  # and be missed by the unmapped-read screen.) Each reference contig is aligned to the host index
  # (minimap2 -x asm5, using the sr-built index; --split-prefix); contigs with >= 50% of their length aligned
  # at >= 95% identity are listed in data/reads/host/screen/reference_host_like_contigs.tsv
  exec >> "$LOG/05_host_refcheck.log" 2>&1
  T=${2:-3}
  [[ -s "$S/reference_vs_host.paf" ]] || nice -n 10 minimap2 -t "$T" -x asm5 --split-prefix "$S/refcheck.split" "$MMI" \
      "$REPO/data/reads/ref/tsol_wbps_mt.fa" > "$S/reference_vs_host.paf"
  python -I - "$S/reference_vs_host.paf" "$S/reference_host_like_contigs.tsv" <<'PY'
import sys, collections
paf, out = sys.argv[1], sys.argv[2]
cov = collections.defaultdict(lambda: collections.defaultdict(list)); L = {}
for line in open(paf):
    f = line.split("\t")
    q, ql, qs, qe, t, nm, bl = f[0], int(f[1]), int(f[2]), int(f[3]), f[5], int(f[9]), int(f[10])
    if bl == 0 or nm / bl < 0.95: continue
    L[q] = ql; cov[q][t[:3]].append((qs, qe))
def merged(iv):
    iv.sort(); s = 0; cs, ce = -1, -1
    for a, b in iv:
        if a > ce:
            s += max(0, ce - cs); cs, ce = a, b
        else:
            ce = max(ce, b)
    return s + max(0, ce - cs)
with open(out, "w") as fh:
    fh.write("contig\tlength\tbp_aligned_pig_ge95id\tbp_aligned_human_ge95id\tflag_host_like_ge50pct\n")
    n = 0; nbp = 0
    for q in sorted(cov):
        p, h = merged(cov[q].get("ssc", [])), merged(cov[q].get("hsa", []))
        flag = "yes" if max(p, h) >= 0.5 * L[q] else "no"
        if flag == "yes": n += 1; nbp += L[q]
        fh.write(f"{q}\t{L[q]}\t{p}\t{h}\t{flag}\n")
print(f"reference contigs with >=50% host-like sequence: {n} ({nbp} bp)")
PY
  exit 0
fi

RUN=$1; T=${2:-3}
BAM="$REPO/data/reads/bam/$RUN.bam"
exec >> "$LOG/05_host_screen_${RUN}.log" 2>&1
echo "=== $(date -Is) host screen $RUN threads=$T"
[[ -f "$H/HOST_INDEX.done" && -f "$REPO/data/reads/bam/$RUN.done" ]] || { echo "missing index or BAM"; exit 1; }
FS="$REPO/data/reads/bam/stats/$RUN.flagstat.tsv"
if awk -F'\t' '$3=="paired in sequencing"{exit !($1>0)}' "$FS"; then PE=1; else PE=0; fi
if [[ ! -s "$S/$RUN.sample.done" ]]; then
  if (( PE )); then FLT="-f 12 -F 0x900"; else FLT="-f 4 -F 0x900"; fi
  nice -n 10 samtools view -u $FLT "$BAM" '*' > "$S/$RUN.unmapped.bam"
  NU=$(samtools view -c "$S/$RUN.unmapped.bam"); NUP=$(( PE ? NU/2 : NU ))
  FRAC=$(python -c "print(min(1.0, 1e6/$NUP) if $NUP else 1.0)")
  if [[ "$FRAC" == "1.0" ]]; then SUB=""; else SUB="--subsample-seed 11 --subsample $FRAC"; fi
  if (( PE )); then
    nice -n 10 samtools view -u $SUB "$S/$RUN.unmapped.bam" | samtools collate -u -O - "$S/$RUN.collate" \
      | samtools fastq -1 "$S/$RUN.sample_1.fq" -2 "$S/$RUN.sample_2.fq" -0 /dev/null -s /dev/null -
  else
    nice -n 10 samtools view -u $SUB "$S/$RUN.unmapped.bam" | samtools fastq - > "$S/$RUN.sample_SE.fq"
  fi
  printf "unmapped_units\t%s\nsubsample_fraction\t%s\nseed\t11\n" "$NUP" "$FRAC" > "$S/$RUN.sample.done"
  rm -f "$S/$RUN.unmapped.bam"
fi
if [[ ! -s "$S/$RUN.host.sam.gz" ]]; then
  t0=$(date +%s)
  if (( PE )); then IN=("$S/$RUN.sample_1.fq" "$S/$RUN.sample_2.fq"); else IN=("$S/$RUN.sample_SE.fq"); fi
  nice -n 10 minimap2 -t "$T" -ax sr --secondary=yes -N 10 --split-prefix "$S/$RUN.split" "$MMI" "${IN[@]}" \
    | samtools view -h -F 4 - | gzip -1 > "$S/$RUN.host.sam.gz.tmp"
  mv "$S/$RUN.host.sam.gz.tmp" "$S/$RUN.host.sam.gz"
  echo "minimap2 seconds=$(( $(date +%s) - t0 ))"
fi
nice -n 10 python -I "$(dirname "$0")/05_classify_host.py" "$RUN" "$PE"
echo "=== $(date -Is) finished"
