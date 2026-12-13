#!/usr/bin/env bash
# R3-21: host-augmented salmon index.
#   TARGETS: WBPS19 T. solium mRNA (original names, unchanged)
#          + pig (Sscrofa11.1) and human (GRCh38) Ensembl 116 cDNA + ncRNA   (prefix SS| / HS|)
#          + human 45S rDNA U13369.1                                         (prefix HSrDNA|)
#          + Taenia rRNA (50 INSDC 18S/28S/ITS records) and T. solium mtDNA  (prefix TAENIArRNA| / TSOLMT|)
#   DECOYS:  the whole WBPS19 genome (same decoy list as the original index), -k 31.
# The parasite rRNA/mtDNA targets are added because the cyst-type libraries keep 40-55 % parasite
# rRNA (human/mouse/rat depletion probes) and so that no host-like read is forced onto a parasite
# model for lack of a better target. Writes a transcript -> origin map next to the index.
# Usage: 14_host_decoy_index.sh            (THREADS=2 default; run through slots.py 2)
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
ENVBIN="${ENVBIN:-${ADHESOME_CONDA_BASE:-$(conda info --base)}/envs/${ADHESOME_ENV_ADHESOME_QUANT:-adhesome-quant}/bin}"; export PATH="$ENVBIN:$PATH"
REF="$ROOT/data/rnaseq/ref"; H="$REF/host"; PFX=taenia_solium.PRJNA170813.WBPS19
IDX="$ROOT/data/rnaseq/index/salmon_wbps19_hostdecoy"; T="${THREADS:-2}"
WORK="$ROOT/data/rnaseq/host_decoy/ref"; mkdir -p "$WORK"
[[ -f "$IDX/versionInfo.json" ]] && { echo "index exists: $IDX"; exit 0; }

G="$WORK/gentrome_hostdecoy.fa.gz"; MAP="$ROOT/data/rnaseq/index/salmon_wbps19_hostdecoy.origin.tsv"
{ zcat "$REF/$PFX.mRNA_transcripts.fa.gz" | cut -d' ' -f1
  zcat "$H/Sus_scrofa.Sscrofa11.1.cdna.all.fa.gz" "$H/Sus_scrofa.Sscrofa11.1.ncrna.fa.gz" | cut -d' ' -f1 | sed 's/^>/>SS|/'
  zcat "$H/Homo_sapiens.GRCh38.cdna.all.fa.gz" "$H/Homo_sapiens.GRCh38.ncrna.fa.gz" | cut -d' ' -f1 | sed 's/^>/>HS|/'
  cut -d' ' -f1 "$H/Hsapiens_45S_rDNA_U13369.fa" | sed 's/^>/>HSrDNA|/'
  cut -d' ' -f1 "$H/Taenia_rRNA.fa" | sed 's/^>/>TAENIArRNA|/'
  cut -d' ' -f1 "$H/Tsolium_mtDNA.fa" | sed 's/^>/>TSOLMT|/'
  zcat "$REF/$PFX.genomic.fa.gz" | cut -d' ' -f1; } | gzip -1 > "$G.part"
mv "$G.part" "$G"
# origin map of every target (decoys excluded)
zcat "$G" | grep '^>' | sed 's/^>//' | grep -vxF -f "$REF/decoys.txt" | awk 'BEGIN{OFS="\t";print "target_id","origin"}
  { o="parasite_mRNA"; if($1~/^SS\|/)o="pig"; else if($1~/^HS\|/)o="human"; else if($1~/^HSrDNA\|/)o="human_rDNA";
    else if($1~/^TAENIArRNA\|/)o="parasite_rRNA"; else if($1~/^TSOLMT\|/)o="parasite_mtDNA"; print $1,o }' > "$MAP"
salmon index -t "$G" -d "$REF/decoys.txt" -i "$IDX.tmp" -k 31 -p "$T" > "$IDX.log" 2>&1
rm -rf "$IDX"; mv "$IDX.tmp" "$IDX"; rm -f "$G"
md5sum "$H"/*.fa* "$REF/$PFX".*.gz > "$ROOT/data/rnaseq/index/salmon_wbps19_hostdecoy.inputs.md5"
echo "host-decoy index ready: $IDX"
