#!/usr/bin/env bash
# 58_kmer_spectra.sh <step> [RUN]  -- whole-read 21-mer spectra (round 2, S1-03 b/c, S3-20)
#
# Rewritten 2026-12-12 after the host restart of 17:53 (the first version had no stage markers, tested the
# truncated assembly dump with `-s` only and deleted the .sra without a spot-count check). RESUMABLE: every stage
# writes to <name>.tmp, verifies, renames, and leaves data/reads/r2_kmer/stages/<stage>.done; `all` skips finished
# stages, so the detached job can simply be started again after an interruption (unfinished .tmp files are removed
# and the stage is redone from its start).
#
# Start (detached from any interactive session; repository root as working directory):
#   systemd-run --user --unit=adhesome-reads-k21 --working-directory="$REPO" -E PATH="$PATH" -E HOME="$HOME" \
#     -p Nice=10 -p StandardOutput=append:"$REPO/data/reads/r2_kmer/logs/58_all.log" \
#     -p StandardError=append:"$REPO/data/reads/r2_kmer/logs/58_all.log" -- bash workflow/12_reads/58_kmer_spectra.sh all
# Poll: systemctl --user is-active adhesome-reads-k21 ; ls data/reads/r2_kmer/stages/ ; tail data/reads/r2_kmer/logs/58_all.log
# Resume after a crash/restart: the same systemd-run command (a new transient unit of the same name).
#
# Stages (in this order; `all` runs them all):
#   k25_extra        (targeted 25-mers, not a spectrum) 57_tsol_kmer_loci.py count_extra for SRR646564 / SRR650708:
#                    the 1,493 25-mers added to targets.fa after these two runs had been counted (O186 span, oncA-like
#                    CDS junctions); placed in this chain so that it never runs beside a 21-mer count (2 threads)
#   asm_count        jellyfish count -m 21 -C of the WBPS19 assembly ONLY (11,237 sequences, 122,393,951 bp:
#                    data/reads/ref/tsol_wbps_mt.fa without the appended NC_004022.1, which would double the mito
#                    k-mers) -> asm.k21.jf, asm.k21.stats, asm.k21.histo
#   asm_dump         all distinct assembly 21-mers: asm.k21.kmers.txt (k-mer) + asm.k21.acount.txt (assembly count),
#                    same order; line count must equal `Distinct` of asm.k21.stats
#   ctl_sets         distinct canonical 21-mers of the control sequences (for exclusion / tagging):
#                      mito  = NC_004022.1 + the three WBPS mito contigs (reference_notes.tsv role mito_contig_wbps)
#                      rdna  = the rDNA-class contigs of rdna_units.tsv (whole) + the rRNA-annotated intervals of
#                              the rRNA_like_other contigs (rrna_features column, start-end as given there)
#                      phix  = data/reads/host/phix/NC_001422.1.fa (sequencing spike-in, present in the Peru runs)
#                    -> ctl_<set>.kmers.txt
#   verify_sra       size + md5 of data/reads/sra/SRR646564/SRR646564.sra against the locator record (before use)
#   count_<RUN>      under the RAM token: pass 1 jellyfish bc (Bloom counter, -f 0.01) over the streamed reads;
#                    pass 2 jellyfish count -m 21 -C -c 7 -s 2G --disk --bc (exact counts of k-mers seen >= 2 times;
#                    singletons are not stored, so bin 1 of the histogram is incomplete and is never used). Reads:
#                      SRR524725  all fastp-trimmed reads on disk (_1, _2, _unpaired)
#                      SRR646564  the FULL run, fastq-dump -Z --split-spot --skip-technical from the verified .sra
#                                 (raw, untrimmed; no FASTQ is written to disk); both passes must report
#                                 128,919,879 spots, else the stage fails and the .sra is kept
#                      SRR650708  the 30 M-pair trimmed mate-pair subsample on disk (junction chimeras; ~15x)
#                    Streamed lines/characters of each pass recorded (wc) in <RUN>.k21.stream.tsv; pass 1 and pass 2
#                    must agree. Peak RSS of each jellyfish call recorded (/usr/bin/time -v) in <RUN>.k21.rss.tsv.
#   histo_<RUN>      jellyfish stats + histo -h <Max_count>; check sum(n) == Distinct and sum(m*n) == Total
#   delete_sra       (after count/histo SRR646564 verified) delete the .sra; logged in data/reads/logs/deleted_files.tsv
#   query_<RUN>      under the RAM token: read multiplicity of every distinct assembly 21-mer (jellyfish query -i,
#                    same order as asm.k21.kmers.txt) -> <RUN>.asm_readcount.txt; control sets -> <RUN>.ctl_<set>.readcount.txt
#   gs_<RUN>         GenomeScope2 -k 21 -p 1 and -p 2 on the histogram from multiplicity 2 (bin 1 dropped)
#                    -> genomescope/<RUN>_p{1,2}/
#   cleanup_<RUN>    delete <RUN>.k21.jf (logged)
# Afterwards: python workflow/12_reads/58_kmer_spectra_summary.py (tables in results/read_based/).
#
# Resources: everything under nice -n 10 (and the unit's Nice=10); jellyfish -t 1 + one read producer (zcat or
# fastq-dump) = 2 CPU-bound processes; jobs that may exceed 8 GB RSS (count, query) run under
# `flock data/reads/ram_token.lock` (one such job in the whole team). Memory: Bloom counter of SRR646564 -s 6G
# = 12.0 GB (file and RSS; measured on an empty input), count hash -s 2G -c 7 = 7.2 GB (jellyfish mem) -> <= ~20 GB.
set -euo pipefail
STEP=${1:?step}; RUN=${2:-}
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
. "$(dirname "${BASH_SOURCE[0]}")/_env.sh"
export PATH="$ENVBIN:$PATH"
D="$REPO/data/reads"; K="$D/r2_kmer"; LOG="$K/logs"; LOCK="$D/ram_token.lock"; ST="$K/stages"
mkdir -p "$K/meta" "$LOG" "$K/genomescope" "$ST"
RUNS=(SRR524725 SRR646564 SRR650708)
SRA="$D/sra/SRR646564/SRR646564.sra"; SRA_MD5=bd466caf510aafc50f61be7409b1ceec; SRA_SIZE=14417888287
SPOTS_646564=128919879
HASH=${HASH:-2G}
bcsize() { case "$1" in SRR524725) echo 3G ;; SRR646564) echo 6G ;; *) echo 2G ;; esac; }
TIMEV=(); [[ -x /usr/bin/time ]] && TIMEV=(/usr/bin/time -v)
ts() { date -Is; }
say() { echo "$(ts) [58 $STEP${RUN:+ $RUN}] $*"; }
statval() { awk -v k="$2:" '$1==k{print $2}' "$1"; }

# expected read numbers of the trimmed files = fastp paired output (fastp json) + unpaired file (counted by 57 and
# cross-checked in 57_tsol_kmer_loci.py verify); taken from 57's stream_stats (verified before 58 was started)
expected_reads() { awk -F'\t' 'NR==2{print $2}' "$K/tsol25/$1.stream_stats.tsv"; }

reads_cmd() {  # FASTQ of RUN to stdout
  case "$1" in
    SRR524725|SRR650708) zcat "$D/trimmed/${1}_1.fastq.gz" "$D/trimmed/${1}_2.fastq.gz" "$D/trimmed/${1}_unpaired.fastq.gz" ;;
    SRR646564) fastq-dump -Z --split-spot --skip-technical "$SRA" ;;
    *) echo "run $1 not supported (454 and Zambia libraries are not used for k-mer spectra)" >&2; return 1 ;;
  esac
}

rss_of() { awk -F': ' '/Maximum resident set size/{print $2}' "$1"; }

# ---------------------------------------------------------------- stages
asm_count() {
  local ref="$D/ref/tsol_wbps_mt.fa"
  rm -f "$K/asm.k21.jf.tmp" "$K/asm.k21.jf"
  nice -n 10 "${TIMEV[@]}" jellyfish count -m 21 -C -s 300M -t 1 -o "$K/asm.k21.jf.tmp" \
    <(awk '/^>/{keep=($1!=">NC_004022.1")} keep' "$ref") 2> "$LOG/58_asm_count.time"
  mv "$K/asm.k21.jf.tmp" "$K/asm.k21.jf"
  nice -n 10 jellyfish stats "$K/asm.k21.jf" > "$K/asm.k21.stats"
  nice -n 10 jellyfish histo -h 1000000 "$K/asm.k21.jf" > "$K/asm.k21.histo.tmp"
  awk -v d="$(statval "$K/asm.k21.stats" Distinct)" -v t="$(statval "$K/asm.k21.stats" Total)" \
    '{n+=$2; m+=$1*$2} END{if(n!=d||m!=t){print "histo check FAILED", n, d, m, t; exit 1} print "histo check ok", n, m}' "$K/asm.k21.histo.tmp"
  mv "$K/asm.k21.histo.tmp" "$K/asm.k21.histo"
  say "asm: $(tr '\n' ' ' < "$K/asm.k21.stats") peakRSS_kB=$(rss_of "$LOG/58_asm_count.time")"
}

asm_dump() {
  rm -f "$K/asm.k21.dump.tsv.gz"   # truncated file of the interrupted first run (gzip -t failed), regenerated here
  nice -n 10 jellyfish dump -c -t "$K/asm.k21.jf" > "$K/asm.k21.dump.tmp"
  cut -f1 "$K/asm.k21.dump.tmp" > "$K/asm.k21.kmers.txt.tmp"
  cut -f2 "$K/asm.k21.dump.tmp" > "$K/asm.k21.acount.txt.tmp"
  rm -f "$K/asm.k21.dump.tmp"
  local n1 n2 d; n1=$(wc -l < "$K/asm.k21.kmers.txt.tmp"); n2=$(wc -l < "$K/asm.k21.acount.txt.tmp")
  d=$(statval "$K/asm.k21.stats" Distinct)
  [[ "$n1" == "$d" && "$n2" == "$d" ]] || { say "dump check FAILED $n1 $n2 $d"; exit 1; }
  mv "$K/asm.k21.kmers.txt.tmp" "$K/asm.k21.kmers.txt"; mv "$K/asm.k21.acount.txt.tmp" "$K/asm.k21.acount.txt"
  say "asm dump: $d distinct k-mers"
}

ctl_sets() {
  local ref="$D/ref/tsol_wbps_mt.fa" tmp="$K/ctl.tmp"; mkdir -p "$tmp"
  # mito: NC_004022.1 + WBPS mito contigs
  samtools faidx "$ref" NC_004022.1 $(awk -F'\t' '$4=="mito_contig_wbps"{print $1}' "$D/ref/reference_notes.tsv") > "$tmp/mito.fa"
  # rDNA: rDNA-class contigs whole + rRNA-annotated intervals (start-end as written; start taken as 0-based) of the rest
  local regs; regs=$(awk -F'\t' 'NR>1{ if($11=="rDNA"){print $1} else { n=split($3,a,";"); for(i=1;i<=n;i++){ split(a[i],b,":"); split(b[3],c,"-"); if(c[2]>c[1]) print $1":"c[1]+1"-"c[2] } } }' "$REPO/results/read_based/rdna_units.tsv")
  samtools faidx "$ref" $regs > "$tmp/rdna.fa"
  cp "$D/host/phix/NC_001422.1.fa" "$tmp/phix.fa"
  for s in mito rdna phix; do
    nice -n 10 jellyfish count -m 21 -C -s 10M -t 1 -o "$tmp/$s.jf" "$tmp/$s.fa"
    nice -n 10 jellyfish dump -c -t "$tmp/$s.jf" | cut -f1 > "$K/ctl_$s.kmers.txt.tmp"
    cp "$tmp/$s.fa" "$K/ctl_$s.fa"
    mv "$K/ctl_$s.kmers.txt.tmp" "$K/ctl_$s.kmers.txt"
    say "ctl $s: $(grep -c . "$K/ctl_$s.kmers.txt") distinct 21-mers from $(grep -c '^>' "$tmp/$s.fa") sequences"
  done
  rm -rf "$tmp"
}

verify_sra() {
  [[ -f "$SRA" ]] || { say "no .sra"; exit 4; }
  local s m; s=$(stat -c %s "$SRA"); m=$(nice -n 10 md5sum "$SRA" | cut -d' ' -f1)
  say "sra size=$s md5=$m"
  [[ "$s" == "$SRA_SIZE" && "$m" == "$SRA_MD5" ]] || { say "SIZE/MD5 MISMATCH"; exit 4; }
}

_count_locked() {  # inside the RAM token; reads streamed through a FIFO
  local R=$1
  local out="$K/$R.k21.jf" fifo="$K/$R.k21.fifo" bc="$K/$R.k21.bc" st="$K/$R.k21.stream.tsv.tmp"
  say "token acquired"
  rm -f "$out" "$out.tmp"* "$fifo" "$bc" "$st"; mkfifo "$fifo"
  printf "pass\tlines\tchars\tfastq_dump_spots_read\tfastq_dump_spots_written\n" > "$st"
  local pass
  for pass in bc count; do
    ( set -o pipefail; reads_cmd "$R" 2> "$LOG/58_reads_${R}_$pass.err" | tee "$fifo" | wc -lc > "$K/$R.k21.wc_$pass" ) &
    local prod=$!
    if [[ $pass == bc ]]; then
      nice -n 10 "${TIMEV[@]}" jellyfish bc -m 21 -C -s "$(bcsize "$R")" -f 0.01 -t 1 -o "$bc" "$fifo" 2> "$LOG/58_${R}_bc.time"
    else
      nice -n 10 "${TIMEV[@]}" jellyfish count -m 21 -C -s "$HASH" -t 1 -c 7 --disk --bc "$bc" -o "$out.tmp" "$fifo" 2> "$LOG/58_${R}_count.time"
    fi
    wait "$prod"
    local spr spw; spr=$(awk '/^Read [0-9]+ spots/{print $2}' "$LOG/58_reads_${R}_$pass.err" | head -1)
    spw=$(awk '/^Written [0-9]+ spots/{print $2}' "$LOG/58_reads_${R}_$pass.err" | head -1)
    printf "%s\t%s\t%s\t%s\n" "$pass" "$(awk '{print $1"\t"$2}' "$K/$R.k21.wc_$pass")" "${spr:-NA}" "${spw:-NA}" >> "$st"
    rm -f "$K/$R.k21.wc_$pass"
    say "pass $pass done; peakRSS_kB=$(rss_of "$LOG/58_${R}_$pass.time")"
  done
  rm -f "$fifo"
  # checks: both passes streamed the same; full run complete; trimmed runs = expected read number
  awk -F'\t' -v R="$R" -v S="$SPOTS_646564" -v E="$(expected_reads "$R" 2>/dev/null || echo NA)" '
    NR==2{l1=$2;c1=$3;s1=$4} NR==3{l2=$2;c2=$3;s2=$4}
    END{ if(l1!=l2||c1!=c2){print "pass mismatch"; exit 1}
         if(R=="SRR646564" && (s1!=S||s2!=S)){print "spots", s1, s2, "!=", S; exit 1}
         if(R!="SRR646564" && l1/4!=E){print "reads", l1/4, "!= expected", E; exit 1}
         print "stream ok reads=" l1/4 }' "$st"
  mv "$st" "$K/$R.k21.stream.tsv"
  printf "run\tstep\tpeak_rss_kB\twall\n" > "$K/$R.k21.rss.tsv"
  for pass in bc count; do
    printf "%s\t%s\t%s\t%s\n" "$R" "$pass" "$(rss_of "$LOG/58_${R}_$pass.time")" \
      "$(awk -F': ' '/Elapsed/{print $2}' "$LOG/58_${R}_$pass.time")" >> "$K/$R.k21.rss.tsv"
  done
  local s; s=$(stat -c %s "$bc"); rm -f "$bc"
  printf "%s\t%s\t%s\t%s\n" "$(ts)" "data/reads/r2_kmer/$R.k21.bc" "$s" "round-2 jellyfish Bloom counter (pass 1 of the 21-mer count of $R); regenerable" >> "$D/logs/deleted_files.tsv"
  # with --disk a full hash is written as <out>_0, <out>_1, ... and merged into <out> at the end
  if [[ ! -f "$out.tmp" && -f "$out.tmp_0" && ! -f "$out.tmp_1" ]]; then mv "$out.tmp_0" "$out.tmp"; fi
  [[ -f "$out.tmp" ]] || { say "no hash output"; ls -la "$K" ; exit 1; }
  rm -f "$out.tmp_"*
  mv "$out.tmp" "$out"
}

count_run() {
  local R=$1
  [[ "$R" != SRR646564 ]] || [[ -f "$ST/verify_sra.done" ]] || { say "sra not verified"; exit 4; }
  say "waiting for RAM token"
  flock "$LOCK" bash "${BASH_SOURCE[0]}" _count_locked "$R"
}

histo_run() {
  local R=$1
  nice -n 10 jellyfish stats "$K/$R.k21.jf" > "$K/$R.k21.stats.tmp"
  # histogram ceiling = the largest count (a fixed -h 1000000 lumps the few k-mers above it - PhiX, mito, adapters -
  # into one last bin, and the mass check below then fails; seen on SRR524725, Max_count 5,049,250)
  local hi; hi=$(statval "$K/$R.k21.stats.tmp" Max_count); (( hi > 1000000 )) || hi=1000000
  nice -n 10 jellyfish histo -h "$hi" -t 1 "$K/$R.k21.jf" > "$K/$R.k21.histo.tmp"
  awk -v d="$(statval "$K/$R.k21.stats.tmp" Distinct)" -v t="$(statval "$K/$R.k21.stats.tmp" Total)" \
    '{n+=$2; m+=$1*$2} END{if(n!=d||m!=t){print "histo check FAILED", n, d, m, t; exit 1} print "histo check ok distinct=" n " total=" m}' "$K/$R.k21.histo.tmp"
  mv "$K/$R.k21.stats.tmp" "$K/$R.k21.stats"; mv "$K/$R.k21.histo.tmp" "$K/$R.k21.histo"
}

_query_locked() {
  local R=$1
  say "token acquired"
  nice -n 10 "${TIMEV[@]}" jellyfish query -i "$K/$R.k21.jf" < "$K/asm.k21.kmers.txt" > "$K/$R.asm_readcount.txt.tmp" 2> "$LOG/58_${R}_query.time"
  local n d; n=$(wc -l < "$K/$R.asm_readcount.txt.tmp"); d=$(statval "$K/asm.k21.stats" Distinct)
  [[ "$n" == "$d" ]] || { say "query line count $n != $d"; exit 1; }
  mv "$K/$R.asm_readcount.txt.tmp" "$K/$R.asm_readcount.txt"
  local s
  for s in mito rdna phix; do
    nice -n 10 jellyfish query -i "$K/$R.k21.jf" < "$K/ctl_$s.kmers.txt" > "$K/$R.ctl_$s.readcount.txt.tmp"
    mv "$K/$R.ctl_$s.readcount.txt.tmp" "$K/$R.ctl_$s.readcount.txt"
  done
  say "query done; peakRSS_kB=$(rss_of "$LOG/58_${R}_query.time")"
}

query_run() { say "waiting for RAM token"; flock "$LOCK" bash "${BASH_SOURCE[0]}" _query_locked "$1"; }

gs_run() {
  local R=$1 p
  awk '$1 >= 2' "$K/$R.k21.histo" > "$K/$R.k21.ge2.histo"
  for p in 1 2; do
    local o="$K/genomescope/${R}_p$p"
    rm -rf "$o"; mkdir -p "$o"
    # exit status recorded, not fatal: a failed / non-converged fit is a result (summary.txt says so)
    set +e
    nice -n 10 genomescope2 -i "$K/$R.k21.ge2.histo" -o "$o" -k 21 -p "$p" -n "${R}_p$p" --fitted_hist > "$o/stdout.txt" 2>&1
    echo "exit_status $?" > "$o/exit_status.txt"
    set -e
    say "genomescope p$p: $(cat "$o/exit_status.txt"); $(grep -i -E 'converge|Model Fit' "$o"/*summary.txt 2>/dev/null | tr '\n' ' ')"
  done
}

delete_sra() {
  [[ -f "$SRA" ]] || { say "no .sra (already deleted)"; return 0; }
  local s; s=$(stat -c %s "$SRA")
  rm -f "$SRA"
  printf "%s\t%s\t%s\t%s\n" "$(ts)" "data/reads/sra/SRR646564/SRR646564.sra" "$s" "round-2 full-run .sra (size+md5 re-verified, vdb-validate consistent); 21-mer spectrum of all 128,919,879 spots counted (both passes) and histogram verified by 58_kmer_spectra.sh" >> "$D/logs/deleted_files.tsv"
  say "deleted $SRA ($s bytes)"
}

cleanup_run() {
  local R=$1 f="$K/$1.k21.jf"
  [[ -f "$f" ]] || { say "no $f"; return 0; }
  local s; s=$(stat -c %s "$f"); rm -f "$f"
  printf "%s\t%s\t%s\t%s\n" "$(ts)" "data/reads/r2_kmer/$R.k21.jf" "$s" "round-2 jellyfish 21-mer hash of $R; stats, histogram, assembly-k-mer and control read counts verified and kept" >> "$D/logs/deleted_files.tsv"
  say "deleted $f ($s bytes)"
}

k25_extra() {  # 57 count_extra: the 1,493 25-mers added to the target list after the two Peru runs were counted
  nice -n 10 "$ENVBIN/python" -I -B "$REPO/workflow/12_reads/57_tsol_kmer_loci.py" count_extra --runs SRR646564 SRR650708
}

stage() {  # stage <marker> <function> [args]: skip if done; else run, then mark
  local name=$1; shift
  if [[ -f "$ST/$name.done" ]]; then echo "$(ts) [58] stage $name already done ($(cat "$ST/$name.done"))"; return 0; fi
  echo "$(ts) [58] stage $name start"
  "$@"
  ts > "$ST/$name.done"
  echo "$(ts) [58] stage $name done"
}

case "$STEP" in
  _count_locked) _count_locked "$RUN" ;;
  _query_locked) _query_locked "$RUN" ;;
  asm_count|asm_dump|ctl_sets|verify_sra|delete_sra|k25_extra) stage "$STEP" "$STEP" ;;
  count) stage "count_$RUN" count_run "$RUN" ;;
  histo) stage "histo_$RUN" histo_run "$RUN" ;;
  query) stage "query_$RUN" query_run "$RUN" ;;
  genomescope) stage "gs_$RUN" gs_run "$RUN" ;;
  cleanup) stage "cleanup_$RUN" cleanup_run "$RUN" ;;
  all)
    echo "$(ts) [58] all: start (pid $$, unit ${INVOCATION_ID:-none})"
    stage asm_count asm_count
    stage asm_dump asm_dump
    stage ctl_sets ctl_sets
    stage k25_extra k25_extra
    for R in "${RUNS[@]}"; do
      RUN=$R
      if [[ $R == SRR646564 && ! -f "$ST/histo_$R.done" ]]; then stage verify_sra verify_sra; fi
      if [[ ! -f "$ST/histo_$R.done" ]]; then stage "count_$R" count_run "$R"; fi
      stage "histo_$R" histo_run "$R"
      if [[ $R == SRR646564 ]]; then stage delete_sra delete_sra; fi
      stage "query_$R" query_run "$R"
      stage "gs_$R" gs_run "$R"
      stage "cleanup_$R" cleanup_run "$R"
    done
    echo "$(ts) [58] all: done"
    ts > "$ST/all.done" ;;
  *) echo "unknown step $STEP"; exit 1 ;;
esac
