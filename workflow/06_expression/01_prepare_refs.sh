#!/usr/bin/env bash
# Reference preparation for module 06.
#  1. WormBase ParaSite WBPS19 T. solium PRJNA170813 mRNA transcripts, genome, GFF3
#  2. tx2gene from the GFF3 (+ FASTA headers as fallback)
#  3. salmon selective-alignment index: transcripts + whole genome as decoys
#  4. contamination-screen index: T. solium transcripts + T. solium genome contigs
#     (as targets, catches intronic/unannotated parasite reads) + T. solium mtDNA
#     + pig and human Ensembl cDNA/ncRNA + human 45S rDNA + Taenia rRNA
# Idempotent: every step is skipped when its output exists.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
ENVBIN="${ENVBIN:-${ADHESOME_CONDA_BASE:-$(conda info --base)}/envs/${ADHESOME_ENV_ADHESOME_QUANT:-adhesome-quant}/bin}"; export PATH="$ENVBIN:$PATH"
REF="$ROOT/data/rnaseq/ref"; IDX="$ROOT/data/rnaseq/index"; mkdir -p "$REF" "$IDX" "$REF/host"
THREADS="${THREADS:-20}"; UA="generic-client/1.0"
WB=https://ftp.ebi.ac.uk/pub/databases/wormbase/parasite/releases/WBPS19/species/taenia_solium/PRJNA170813
PFX=taenia_solium.PRJNA170813.WBPS19
ENS=https://ftp.ensembl.org/pub/release-116/fasta
EU=https://eutils.ncbi.nlm.nih.gov/entrez/eutils

fetch() { # url dest ; retries, then gzip -t for .gz
  local url="$1" dest="$2"; [[ -s "$dest" ]] && return 0
  for i in $(seq 1 8); do
    if curl -sS -A "$UA" -fL --retry 3 -o "$dest.part" "$url"; then
      if [[ "$dest" != *.gz ]] || gzip -t "$dest.part" 2>/dev/null; then mv "$dest.part" "$dest"; return 0; fi
    fi; sleep $((i*15))
  done; echo "FAILED $url" >&2; return 1; }

for f in mRNA_transcripts.fa.gz genomic.fa.gz annotations.gff3.gz; do fetch "$WB/$PFX.$f" "$REF/$PFX.$f"; done
( cd "$REF" && md5sum $PFX.*.gz > WBPS19_md5sums.txt )

# tx2gene ------------------------------------------------------------------
if [[ ! -s "$REF/tx2gene.tsv" ]]; then
python3 -I - "$REF/$PFX.annotations.gff3.gz" "$REF/$PFX.mRNA_transcripts.fa.gz" "$REF/tx2gene.tsv" <<'PY'
import gzip,sys,re
gff,fa,out=sys.argv[1:4]
t2g={}
for l in gzip.open(gff,'rt'):
    if l.startswith('#'): continue
    p=l.rstrip('\n').split('\t')
    if len(p)<9: continue
    a=dict(kv.split('=',1) for kv in p[8].split(';') if '=' in kv)
    if a.get('ID','').startswith('transcript:') and a.get('Parent','').startswith('gene:'):
        t2g[a['ID'][11:]]=a['Parent'][5:]
fa_ids={}
for l in gzip.open(fa,'rt'):
    if l.startswith('>'):
        tid=l[1:].split()[0]; m=re.search(r'gene=(\S+)',l); fa_ids[tid]=m.group(1) if m else tid
n_fb=0
with open(out,'w') as o:
    o.write('transcript_id\tgene_id\n')
    for tid,g in fa_ids.items():
        if tid not in t2g: n_fb+=1
        o.write(f'{tid}\t{t2g.get(tid,g)}\n')
dis=sum(1 for t in fa_ids if t in t2g and t2g[t]!=fa_ids[t])
print(f'tx2gene: {len(fa_ids)} transcripts, {len(set(t2g.get(t,g) for t,g in fa_ids.items()))} genes; '
      f'{n_fb} from FASTA header only; {dis} GFF/FASTA disagreements', file=sys.stderr)
PY
fi

# salmon decoy-aware index ------------------------------------------------
if [[ ! -f "$IDX/salmon_wbps19_decoy/versionInfo.json" ]]; then
  zcat "$REF/$PFX.genomic.fa.gz" | grep '^>' | cut -d' ' -f1 | sed 's/^>//' > "$REF/decoys.txt"
  cat "$REF/$PFX.mRNA_transcripts.fa.gz" "$REF/$PFX.genomic.fa.gz" > "$REF/gentrome_wbps19.fa.gz"
  salmon index -t "$REF/gentrome_wbps19.fa.gz" -d "$REF/decoys.txt" -i "$IDX/salmon_wbps19_decoy.tmp" \
     -k 31 -p "$THREADS" > "$IDX/salmon_wbps19_decoy.log" 2>&1
  rm -rf "$IDX/salmon_wbps19_decoy"; mv "$IDX/salmon_wbps19_decoy.tmp" "$IDX/salmon_wbps19_decoy"
  rm -f "$REF/gentrome_wbps19.fa.gz"
fi

# contamination-screen references ------------------------------------------
H="$REF/host"
fetch "$ENS/sus_scrofa/cdna/Sus_scrofa.Sscrofa11.1.cdna.all.fa.gz" "$H/Sus_scrofa.Sscrofa11.1.cdna.all.fa.gz"
fetch "$ENS/sus_scrofa/ncrna/Sus_scrofa.Sscrofa11.1.ncrna.fa.gz"   "$H/Sus_scrofa.Sscrofa11.1.ncrna.fa.gz"
fetch "$ENS/homo_sapiens/cdna/Homo_sapiens.GRCh38.cdna.all.fa.gz"  "$H/Homo_sapiens.GRCh38.cdna.all.fa.gz"
fetch "$ENS/homo_sapiens/ncrna/Homo_sapiens.GRCh38.ncrna.fa.gz"    "$H/Homo_sapiens.GRCh38.ncrna.fa.gz"
# T. solium mitochondrial genome (AB086256.1; MW718881.1 = Zambian isolate) and human 45S rDNA (U13369.1)
fetch "$EU/efetch.fcgi?db=nuccore&id=AB086256.1,MW718881.1&rettype=fasta&retmode=text" "$H/Tsolium_mtDNA.fa"
fetch "$EU/efetch.fcgi?db=nuccore&id=U13369.1&rettype=fasta&retmode=text" "$H/Hsapiens_45S_rDNA_U13369.fa"
# Taenia rRNA (18S/28S/ITS) from INSDC, >=1,000 bp
if [[ ! -s "$H/Taenia_rRNA.fa" ]]; then
  curl -sS -A "$UA" -G "$EU/esearch.fcgi" --data-urlencode db=nuccore --data-urlencode retmax=50 \
    --data-urlencode 'term=Taenia[Organism] AND (18S OR 28S OR "large subunit ribosomal" OR "small subunit ribosomal") AND rRNA AND 1000:10000[SLEN]' -o "$H/taenia_rrna_esearch.xml"
  ids=$(grep -o '<Id>[0-9]*' "$H/taenia_rrna_esearch.xml" | sed 's/<Id>//' | paste -sd,)
  fetch "$EU/efetch.fcgi?db=nuccore&id=$ids&rettype=fasta&retmode=text" "$H/Taenia_rRNA.fa"
fi
if [[ ! -f "$IDX/salmon_screen/versionInfo.json" ]]; then
  S="$REF/screen_targets.fa"
  { zcat "$REF/$PFX.mRNA_transcripts.fa.gz" | sed 's/^>/>TSOLTX|/' 
    zcat "$REF/$PFX.genomic.fa.gz"          | sed 's/^>/>TSOLGENOME|/'
    sed 's/^>/>TSOLMT|/' "$H/Tsolium_mtDNA.fa"
    sed 's/^>/>TAENIArRNA|/' "$H/Taenia_rRNA.fa"
    zcat "$H"/Sus_scrofa.*.fa.gz | sed 's/^>/>PIG|/'
    zcat "$H"/Homo_sapiens.*.fa.gz | sed 's/^>/>HUMAN|/'
    sed 's/^>/>HUMANrDNA|/' "$H/Hsapiens_45S_rDNA_U13369.fa"; } | cut -d' ' -f1 > "$S"
  salmon index -t "$S" -i "$IDX/salmon_screen.tmp" -k 31 -p "$THREADS" > "$IDX/salmon_screen.log" 2>&1
  rm -rf "$IDX/salmon_screen"; mv "$IDX/salmon_screen.tmp" "$IDX/salmon_screen"; rm -f "$S"
fi
echo "references ready"
