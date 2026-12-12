#!/usr/bin/env bash
# 02_reference.sh - mapping reference data/reads/ref/tsol_wbps_mt.fa
#   = WBPS19 T. solium PRJNA170813 genome (contig names/coordinates unchanged) + NC_004022.1 (T. solium mtDNA,
#     China, 13,709 bp) appended as an extra contig, because the WBPS assembly holds the mitogenome only as
#     overlapping fragments with gaps (see reference_notes.tsv).
# Also: samtools faidx, bwa-mem2 index, reference_notes.tsv (mito intervals, md5).
# NOTE: the source FASTA (WBPS 'genomic.fa', not 'genomic_softmasked.fa') contains no lower-case bases, so there
#       is no soft-masking to keep; the sequence is copied byte-for-byte apart from line endings.
set -euo pipefail
REPO="$(cd "$(dirname "$0")/../.." && pwd)"
. "$(dirname "${BASH_SOURCE[0]}")/_env.sh"  # sets ENVBIN (override: ADHESOME_READS_BIN)
ENVB="$ENVBIN"; export PATH="$ENVB:$PATH"
REF="$REPO/data/reads/ref"; mkdir -p "$REF"; cd "$REF"
SRC="$REPO/data/genomes/raw/wbps/taenia_solium.PRJNA170813.WBPS19.genomic.fa.gz"
E=https://eutils.ncbi.nlm.nih.gov/entrez/eutils

# 1. inputs and checks
read -r N L < <(seqkit stats -T "$SRC" | awk 'NR==2{print $4, $5}')
[[ "$N" == 11237 && "$L" == 122393951 ]] || { echo "unexpected WBPS stats $N $L"; exit 1; }
[[ -s NC_004022.1.fa ]] || curl -s "$E/efetch.fcgi?db=nuccore&id=NC_004022.1&rettype=fasta&retmode=text" -o NC_004022.1.fa
[[ -s NC_004022.1.gb ]] || curl -s "$E/efetch.fcgi?db=nuccore&id=NC_004022.1&rettype=gb&retmode=text" -o NC_004022.1.gb
[[ $(seqkit stats -T NC_004022.1.fa | awk 'NR==2{print $5}') == 13709 ]] || { echo "NC_004022.1 length"; exit 1; }

# 2. is the mitogenome in the assembly?  (minimap2 asm20, both directions)
zcat "$SRC" > wbps_tmp.fa
nice -n 10 minimap2 -t 1 -cx asm20 --secondary=yes -N 50 wbps_tmp.fa NC_004022.1.fa 2>/dev/null | cut -f1-12 | sort -k3,3n > mt_vs_wbps.paf
nice -n 10 minimap2 -t 1 -cx asm20 NC_004022.1.fa wbps_tmp.fa 2>/dev/null | cut -f1-12 > wbps_vs_mt.paf

# 3. final FASTA
if [[ ! -s tsol_wbps_mt.fa ]]; then
  { cat wbps_tmp.fa; printf ">NC_004022.1\n"; grep -v '^>' NC_004022.1.fa; } > tsol_wbps_mt.fa
fi
rm -f wbps_tmp.fa
samtools faidx tsol_wbps_mt.fa
MD5=$(md5sum tsol_wbps_mt.fa | cut -d' ' -f1)

# 4. notes
{
  echo "# reference: data/reads/ref/tsol_wbps_mt.fa  md5=$MD5  sequences=$(wc -l < tsol_wbps_mt.fa.fai)  bp=$(awk '{s+=$2}END{print s}' tsol_wbps_mt.fa.fai)"
  echo "# source: $SRC (11,237 seq, 122,393,951 bp; no lower-case bases, i.e. not soft-masked) + NC_004022.1 appended"
  echo "# mito check: minimap2 -cx asm20 NC_004022.1 vs WBPS (mt_vs_wbps.paf) and WBPS vs NC_004022.1 (wbps_vs_mt.paf)"
  echo "# NC_004022.1 is the Chinese (Asian-genotype) T. solium mitogenome; the Mexican TsM mito contigs align at ~97% identity"
  printf "contig\tstart_1based\tend\trole\tNC_004022.1_interval\tidentity\tnote\n"
  awk -F'\t' 'BEGIN{OFS="\t"}{
     id=sprintf("%.3f",$10/$11);
     role=($2-($4-$3) < 500 || ($4-$3)/$2 > 0.8) ? "mito_contig_wbps" : "mito_like_interval_in_nuclear_scaffold";
     note=(role=="mito_contig_wbps") ? "contig is (almost) entirely mitochondrial; treated as mitochondrial (excluded from nuclear depth)" : "NUMT candidate or mis-joined scaffold; kept as nuclear";
     print $1, $3+1, $4, role, $8+1"-"$9, id, note" (contig length "$2")"}' wbps_vs_mt.paf
  printf "NC_004022.1\t1\t13709\tmito_appended\t1-13709\t1.000\tappended GenBank NC_004022.1 (efetch, md5 %s); WBPS mito contigs leave NC_004022.1 1-55 and the interval between the 02247 and 03831 hits uncovered and overlap each other; reads from mtDNA will be shared (MAPQ 0) between NC_004022.1 and the WBPS mito contigs\n" "$(md5sum NC_004022.1.fa | cut -d' ' -f1)"
} > reference_notes.tsv

# 5. bwa-mem2 index
if [[ ! -f BWA_INDEX.done ]]; then
  nice -n 10 bwa-mem2 index tsol_wbps_mt.fa > "$REPO/data/reads/logs/02_bwamem2_index.log" 2>&1
  touch BWA_INDEX.done
fi
cat reference_notes.tsv
