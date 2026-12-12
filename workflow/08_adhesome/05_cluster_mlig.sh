#!/usr/bin/env bash
# Species policy (R1-24): collapse the Macrostomum lignano gene set to ONE representative per 95 % identity
# cluster. MMseqs2 easy-cluster (env adhesome; version recorded in mlig_clusters.params.tsv), parameters fixed:
#   --min-seq-id 0.95 -c 0.8 --cov-mode 0 --threads 1   (all other options MMseqs2 defaults)
# Private tmp dir inside data/orthology/mlig_clusters/ (removed afterwards). Independent of the genome-wide
# search in data/search/ (different database, different process).
# Output: data/orthology/mlig_clusters/mlig_cluster_map.tsv  (gene_id, representative_gene_id, cluster_size)
#         + raw mmseqs cluster tsv and params. Then 06_mlig_policy_summary.py summarises it.
set -euo pipefail
R=$(cd "$(dirname "$0")/../.." && pwd)
O=$R/data/orthology/mlig_clusters; mkdir -p "$O"
source "${ADHESOME_CONDA_BASE:-$(conda info --base)}"/etc/profile.d/conda.sh
conda activate adhesome
IN=$R/data/proteomes/mlig.longest_isoform.faa
if [[ ! -s $O/mlig95_cluster.tsv ]]; then
  rm -rf "$O/tmp"
  nice -n 10 mmseqs easy-cluster "$IN" "$O/mlig95" "$O/tmp" --min-seq-id 0.95 -c 0.8 --cov-mode 0 --threads 1 \
      > "$O/mmseqs.log" 2>&1
  rm -rf "$O/tmp" "$O/mlig95_all_seqs.fasta" "$O/mlig95_rep_seq.fasta"
fi
printf "tool\tversion\tparams\tinput\tinput_md5\n" > "$O/mlig_clusters.params.tsv"
printf "mmseqs easy-cluster\t%s\t--min-seq-id 0.95 -c 0.8 --cov-mode 0 --threads 1\t%s\t%s\n" \
  "$(mmseqs version)" "data/proteomes/mlig.longest_isoform.faa" "$(md5sum "$IN" | cut -d' ' -f1)" >> "$O/mlig_clusters.params.tsv"
# gene map: headers are tag|gene|protein
awk -F'\t' 'BEGIN{OFS="\t"} {split($1,a,"|"); split($2,b,"|"); rep[NR]=a[2]; mem[NR]=b[2]; n[a[2]]++}
  END{print "gene_id","representative_gene_id","cluster_size"; for(i=1;i<=NR;i++) print mem[i],rep[i],n[rep[i]]}' \
  "$O/mlig95_cluster.tsv" | (read h; echo "$h"; sort -k1,1) > "$O/mlig_cluster_map.tsv"
echo "clusters: $(cut -f2 "$O/mlig_cluster_map.tsv" | tail -n +2 | sort -u | wc -l)  genes: $(tail -n +2 "$O/mlig_cluster_map.tsv" | wc -l)"
