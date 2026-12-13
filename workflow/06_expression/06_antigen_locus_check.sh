#!/usr/bin/env bash
# Investigation for the oncosphere-antigen sanity check: count raw read pairs that hit
# (a) the annotated WBPS19 mRNA of each antigen gene vs (b) its genomic locus
# (gene span +-1 kb; the three genes on contig_00794 share one window). Reads that fit
# the locus but not the mRNA model indicate UTR/intron/mis-modelled exon coverage
# (or genomic DNA). Run on both egg libraries and three cyst libraries.
# Output: results/expression/antigen_locus_vs_mRNA_rpm.tsv  (reads per million read pairs)
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
ENVBIN="${ENVBIN:-${ADHESOME_CONDA_BASE:-$(conda info --base)}/envs/${ADHESOME_ENV_ADHESOME_QUANT:-adhesome-quant}/bin}"; export PATH="$ENVBIN:$PATH"
D="$ROOT/data/rnaseq"; W="$D/antigen_locus_check"; mkdir -p "$W"
cat > "$W/loci.bed" <<'BED'
pathogen_TSM_contig_01408	843	4132	TSOL18_TsM_000390400_locus
pathogen_TSM_contig_02541	2245	6749	TSOL16_TsM_000130200_locus
pathogen_TSM_contig_00794	0	37640	TSO45_Tso31_TsM_000794200_001089500_000203200_window
pathogen_TSM_contig_01377	2283	6224	TSO45_TsM_001089600_locus
pathogen_TSM_contig_00761	0	1951	TaeniidaeAg_TsM_000847900_locus
BED
if [[ ! -f "$W/mini_idx/versionInfo.json" ]]; then
  seqkit subseq --bed "$W/loci.bed" "$D/ref/taenia_solium.PRJNA170813.WBPS19.genomic.fa.gz" 2>/dev/null | sed -E 's/^>([^ ]+).*/>locus_\1/' > "$W/loci.fa"
  seqkit grep -p TsM_000390400 -p TsM_000130200 -p TsM_000794200 -p TsM_001089600 -p TsM_001089500 -p TsM_000203200 -p TsM_000847900 \
    "$D/ref/taenia_solium.PRJNA170813.WBPS19.mRNA_transcripts.fa.gz" | sed -E 's/^>([^ ]+).*/>mRNA_\1/' > "$W/tx.fa"
  cat "$W/tx.fa" "$W/loci.fa" > "$W/mini.fa"; salmon index -t "$W/mini.fa" -i "$W/mini_idx" -k 25 -p 4 > "$W/index.log" 2>&1
fi
RUNS=(SRR14668032 SRR14668033 SRR32203151 SRR28956998 SRR28957002)
for r in "${RUNS[@]}"; do
  [[ -f "$W/q_$r/quant.sf" ]] || salmon quant -i "$W/mini_idx" -l A -1 "$D/fastq/$r/${r}_1.fastq.gz" -2 "$D/fastq/$r/${r}_2.fastq.gz" \
     --validateMappings -p "${THREADS:-8}" -o "$W/q_$r" > "$W/q_$r.log" 2>&1
done
python3 -I - "$W" "$ROOT/results/expression/antigen_locus_vs_mRNA_rpm.tsv" "${RUNS[@]}" <<'PY'
import sys, json, pandas as pd
w, out, runs = sys.argv[1], sys.argv[2], sys.argv[3:]
lab = {"SRR14668032": "egg_rep1", "SRR14668033": "egg_rep2", "SRR32203151": "cyst_noncultured_rep1",
       "SRR28956998": "scolex_rep3", "SRR28957002": "vesicular_bladderwall_rep1"}
d = {}
for r in runs:
    q = pd.read_csv(f"{w}/q_{r}/quant.sf", sep="\t", index_col=0)
    n = json.load(open(f"{w}/q_{r}/aux_info/meta_info.json"))["num_processed"]
    d[f"{lab.get(r, r)}_{r}"] = (q.NumReads / n * 1e6).round(3)
d = pd.DataFrame(d); d.index = [i.replace(":.", "") for i in d.index]; d.index.name = "target_reads_per_million_pairs"
d.to_csv(out, sep="\t"); print(d.to_string())
PY
