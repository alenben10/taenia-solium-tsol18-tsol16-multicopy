#!/usr/bin/env bash
# 60_xspecies_download.sh [RUN ...]
#
# Cross-species reads for the 18K-unit / copy-number work of round 2 (sub-team B2).
# For each run (default: all nine, in the order below, PacBio first, T. hydatigena last):
#   1. metadata, plain HTTPS with a generic user agent (no EDirect, no e-mail, no names):
#        NCBI SRA Data Locator  https://locate.ncbi.nlm.nih.gov/sdl/2/retrieve?acc=RUN&location=s3.us-east-1&filetype=run
#        ENA portal filereport   https://www.ebi.ac.uk/ena/portal/api/filereport?accession=RUN&result=read_run&...
#        SRA runinfo (CSV)       https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=RUN
#        NCBI Datasets v2        https://api.ncbi.nlm.nih.gov/datasets/v2/genome/bioproject/<BP>/dataset_report
#      and checks organism, BioProject, BioSample (= BioSample of the assembly), platform and layout against the
#      expectation table below. Any mismatch: the run is NOT downloaded, status written to the manifest, exit code 5.
#   2. download of the .sra object with curl -C - (resumable) from the locator link, one at a time, nice -n 10;
#   3. size + md5 against the locator record; vdb-validate.
#   4. manifests/reads_xspecies_runs.tsv regenerated from the per-run records (all runs seen so far).
#
# Inputs : network only.
# Outputs: data/reads_xspecies/sra/<RUN>.sra            (KEPT: needed by the k-mer copy-number agent)
#          data/reads_xspecies/meta/<RUN>.{sdl.json,ena.tsv,runinfo.csv}, meta/assembly_<BP>.json
#          data/reads_xspecies/meta/<RUN>.record.tsv     (one row: verification record)
#          data/reads_xspecies/logs/60_download.log, logs/60_vdbvalidate_<RUN>.log
#          manifests/reads_xspecies_runs.tsv
# Command: bash workflow/12_reads/60_xspecies_download.sh            # all runs, re-runnable (verified runs are skipped)
#          bash workflow/12_reads/60_xspecies_download.sh SRR6902695 # one run
set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
. "$(dirname "${BASH_SOURCE[0]}")/_env.sh"
export PATH="$ENVBIN:$PATH"
D="$REPO/data/reads_xspecies"; SRA="$D/sra"; META="$D/meta"; LOG="$D/logs"
mkdir -p "$SRA" "$META" "$LOG"
UA="curl"   # generic user agent

# run  species  assembly_bioproject  expected_platform  expected_layout  purpose
EXPECT="$(cat <<'TSV'
SRR6902695	Taenia multiceps	PRJNA307624	PACBIO_SMRT	SINGLE	long reads of the assembled isolate: direct test of the To18 array (Task 3)
SRR6902696	Taenia multiceps	PRJNA307624	PACBIO_SMRT	SINGLE	long reads of the assembled isolate: direct test of the To18 array (Task 3)
SRR6902697	Taenia multiceps	PRJNA307624	PACBIO_SMRT	SINGLE	long reads of the assembled isolate: direct test of the To18 array (Task 3)
SRR3103080	Taenia multiceps	PRJNA307624	ILLUMINA	PAIRED	k-mer copy number of 18K/16K/45W/Tso31 (positive control; later agent)
SRR2890401	Taenia saginata	PRJNA71493	ILLUMINA	PAIRED	k-mer copy number of 18K/16K/45W/Tso31 (later agent)
SRR2890402	Taenia saginata	PRJNA71493	ILLUMINA	PAIRED	k-mer copy number of 18K/16K/45W/Tso31 (later agent)
SRR2890209	Taenia asiatica	PRJNA299871	ILLUMINA	PAIRED	k-mer copy number of 18K/16K/45W/Tso31 (later agent)
SRR2890205	Taenia asiatica	PRJNA299871	ILLUMINA	PAIRED	k-mer copy number of 18K/16K/45W/Tso31 (later agent)
SRR13396652	Taenia hydatigena	PRJNA671790	ILLUMINA	PAIRED	T. hydatigena duplication test / copy number (later agent)
TSV
)"

RUNS=("$@")
if [ ${#RUNS[@]} -eq 0 ]; then mapfile -t RUNS < <(printf '%s\n' "$EXPECT" | cut -f1); fi

exec >> "$LOG/60_download.log" 2>&1
echo "=== $(date -Is) 60_xspecies_download.sh ${RUNS[*]}"

getj() { # url outfile ; retries, generic UA, 60 s max per attempt
  local i
  for i in 1 2 3 4 5; do
    if curl -sS -A "$UA" --max-time 60 -o "$2.tmp" "$1" && [ -s "$2.tmp" ]; then mv "$2.tmp" "$2"; return 0; fi
    echo "  retry $i for $1"; sleep $((i*10))
  done
  return 1
}

rc_all=0
for RUN in "${RUNS[@]}"; do
  line="$(printf '%s\n' "$EXPECT" | awk -F'\t' -v r="$RUN" '$1==r')"
  [ -n "$line" ] || { echo "$RUN: not in the expectation table"; rc_all=1; continue; }
  IFS=$'\t' read -r _ SPECIES BP PLAT LAYOUT PURPOSE <<<"$line"
  REC="$META/$RUN.record.tsv"
  if [ -f "$REC" ] && grep -q $'\tPASS\t' "$REC" && [ -f "$SRA/$RUN.sra" ]; then echo "$RUN: already verified"; continue; fi
  echo "--- $RUN ($SPECIES) $(date -Is)"
  getj "https://locate.ncbi.nlm.nih.gov/sdl/2/retrieve?acc=$RUN&location=s3.us-east-1&filetype=run" "$META/$RUN.sdl.json"
  getj "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=$RUN&result=read_run&fields=run_accession,scientific_name,study_accession,sample_accession,secondary_sample_accession,instrument_platform,instrument_model,library_layout,library_strategy,library_source,read_count,base_count&format=tsv" "$META/$RUN.ena.tsv" || echo "  ENA unavailable for $RUN (runinfo used)"
  getj "https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=$RUN" "$META/$RUN.runinfo.csv"
  [ -f "$META/assembly_$BP.json" ] || getj "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/bioproject/$BP/dataset_report" "$META/assembly_$BP.json"

  # metadata check -> prints: status url size md5 biosample asm_biosample platform model layout spots bases sciname note
  read -r -d '' CHK < <("$ENVBIN/python" -I - "$RUN" "$SPECIES" "$BP" "$PLAT" "$LAYOUT" "$META" <<'PY'
import sys, json, csv, os
run, species, bp, plat, layout, meta = sys.argv[1:7]
sdl = json.load(open(f"{meta}/{run}.sdl.json"))
f = [f for r in sdl["result"] for f in r.get("files", []) if f["type"] == "sra"][0]
url, size, md5 = f["locations"][0]["link"], f["size"], f["md5"]
ri = list(csv.DictReader(open(f"{meta}/{run}.runinfo.csv")))
ri = [r for r in ri if r.get("Run") == run][0]
asm = json.load(open(f"{meta}/assembly_{bp}.json"))
asm_bs = sorted({r["assembly_info"]["biosample"]["accession"] for r in asm.get("reports", [])})
ena = {}
p = f"{meta}/{run}.ena.tsv"
if os.path.exists(p):
    rows = list(csv.DictReader(open(p), delimiter="\t"))
    ena = rows[0] if rows else {}
notes = []
if ri["ScientificName"] != species: notes.append(f"organism {ri['ScientificName']}!={species}")
if ri["BioProject"] != bp: notes.append(f"bioproject {ri['BioProject']}!={bp}")
if ri["BioSample"] not in asm_bs: notes.append(f"biosample {ri['BioSample']} not assembly biosample {asm_bs}")
if ri["Platform"] != plat: notes.append(f"platform {ri['Platform']}!={plat}")
if ri["LibraryLayout"] != layout: notes.append(f"layout {ri['LibraryLayout']}!={layout}")
if ena:
    if ena.get("scientific_name") != species: notes.append("ENA organism differs")
    if ena.get("sample_accession") != ri["BioSample"]: notes.append("ENA biosample differs")
    if ena.get("read_count") != ri["spots"] or ena.get("base_count") != ri["bases"]: notes.append("ENA spots/bases differ from SRA runinfo")
status = "META_OK" if not notes else "META_MISMATCH"
print("\t".join(map(str, [status, url, size, md5, ri["BioSample"], ",".join(asm_bs), ri["Platform"], ri["Model"],
      ri["LibraryLayout"], ri["spots"], ri["bases"], ri["ScientificName"], ";".join(notes) or "all checks agree (SRA runinfo, ENA, locator, NCBI Datasets)"])))
PY
  ) || true
  IFS=$'\t' read -r MSTAT URL SIZE MD5 BS ASMBS PLATF MODEL LAY SPOTS BASES SCI NOTE <<<"$CHK"
  echo "  $MSTAT size=$SIZE md5=$MD5 biosample=$BS asm=$ASMBS $PLATF $MODEL $LAY spots=$SPOTS bases=$BASES | $NOTE"
  rowpre="$RUN	$SCI	$BP	$BS	$PLATF $MODEL	$LAY	$SPOTS	$BASES	$URL	$SIZE	$MD5"
  if [ "$MSTAT" != "META_OK" ]; then
    printf "%s\tNA\tNA\tNA\tnot_run\tNA\t%s\tMETA_MISMATCH\t%s\t%s\n" "$rowpre" "$(date -Is)" "$NOTE" "$PURPOSE" > "$REC"
    rc_all=5; continue
  fi
  t0=$(date +%s)
  nice -n 10 curl -sS -A "$UA" -C - --retry 10 --retry-delay 30 -o "$SRA/$RUN.sra" "$URL" || true
  t1=$(date +%s)
  gsize=$(stat -c %s "$SRA/$RUN.sra" 2>/dev/null || echo 0)
  gmd5=$(nice -n 10 md5sum "$SRA/$RUN.sra" 2>/dev/null | cut -d' ' -f1 || echo NA)
  match=no; [[ "$gsize" == "$SIZE" && "$gmd5" == "$MD5" ]] && match=yes
  vdb=not_run
  if [ "$match" = yes ]; then
    if nice -n 10 vdb-validate "$SRA/$RUN.sra" > "$LOG/60_vdbvalidate_${RUN}.log" 2>&1; then vdb=ok; else vdb=FAILED; fi
  fi
  st=FAIL; [[ "$match" == yes && "$vdb" == ok ]] && st=PASS
  # columns after rowpre: size_downloaded md5_downloaded match vdb_validate seconds date status note purpose
  printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "$rowpre" "$gsize" "$gmd5" "$match" "$vdb" "$((t1-t0))" "$(date -Is)" "$st" "$NOTE" "$PURPOSE" > "$REC"
  echo "  downloaded size=$gsize md5=$gmd5 match=$match vdb=$vdb seconds=$((t1-t0)) status=$st"
  [ "$st" = PASS ] || rc_all=2
done

# manifest from all per-run records
{
  printf "run\tspecies\tassembly_bioproject\tbiosample\tplatform\tlayout\tspots\tbases\turl\tsize_published\tmd5_published\tsize_downloaded\tmd5_downloaded\tmatch\tvdb_validate\tseconds\tdate\tstatus\tmetadata_note\tpurpose\n"
  printf '%s\n' "$EXPECT" | cut -f1 | while read -r r; do if [ -f "$META/$r.record.tsv" ]; then cat "$META/$r.record.tsv"; fi; done
} > "$REPO/manifests/reads_xspecies_runs.tsv"
echo "=== $(date -Is) finished rc=$rc_all"
exit $rc_all
