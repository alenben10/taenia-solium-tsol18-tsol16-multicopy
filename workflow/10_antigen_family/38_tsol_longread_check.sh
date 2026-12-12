#!/usr/bin/env bash
# R1-12: search NCBI Assembly, NCBI SRA and ENA for long-read (PacBio / ONT) or newer Taenia solium
# (taxid 6204) genome assemblies or genomic read sets. Writes results/antigen_family/tsol_longread_check.tsv
# (query, source, date, n_results, result). Generic client string; no contact details are sent.
# Raw responses: data/antigen_family/genomes_r1/tsol_longread_check/ (untrusted data, parsed with python3 -I).
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
source "${ADHESOME_CONDA_BASE:-$(conda info --base)}"/etc/profile.d/conda.sh; conda activate adhesome
D="$ROOT/data/antigen_family/genomes_r1/tsol_longread_check"; mkdir -p "$D"
OUT="$ROOT/results/antigen_family/tsol_longread_check.tsv"
UA="generic-bioinformatics-client"; NOW="$(date -u +%FT%TZ)"
EU="https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
ENA="https://www.ebi.ac.uk/ena/portal/api/search"
get() { curl -s -S -L --retry 5 --retry-delay 5 -A "$UA" "$@"; }

# 1 NCBI Assembly (all assemblies of the taxon, incl. suppressed/replaced)
datasets summary genome taxon 6204 --assembly-version all --as-json-lines > "$D/ncbi_assembly.jsonl" || true
# 2 NCBI SRA: long-read platforms; all genomic (WGS/WGA/other DNA) runs for comparison
get "$EU/esearch.fcgi?db=sra&retmax=500&tool=generic_client&term=txid6204%5BOrganism%3Aexp%5D+AND+(%22pacbio+smrt%22%5BPlatform%5D+OR+%22oxford+nanopore%22%5BPlatform%5D)" > "$D/sra_longread_esearch.xml"
get "$EU/esearch.fcgi?db=sra&retmax=500&tool=generic_client&term=txid6204%5BOrganism%3Aexp%5D+AND+%22genomic%22%5BSource%5D" > "$D/sra_genomic_esearch.xml"
ids=$(python3 -I -c "import re,sys; print(','.join(re.findall(r'<Id>(\d+)</Id>', open(sys.argv[1]).read())))" "$D/sra_genomic_esearch.xml")
if [[ -n "$ids" ]]; then get "$EU/efetch.fcgi?db=sra&rettype=runinfo&retmode=text&tool=generic_client&id=$ids" > "$D/sra_genomic_runinfo.csv"; else : > "$D/sra_genomic_runinfo.csv"; fi
# 3 ENA: read runs on long-read platforms; all genomic runs; assemblies
get -G --data-urlencode 'result=read_run' --data-urlencode 'query=tax_tree(6204) AND (instrument_platform="PACBIO_SMRT" OR instrument_platform="OXFORD_NANOPORE")' \
  --data-urlencode 'fields=run_accession,study_accession,instrument_platform,instrument_model,library_strategy,library_source,first_public' --data-urlencode 'format=tsv' "$ENA" > "$D/ena_longread_runs.tsv"
get -G --data-urlencode 'result=read_run' --data-urlencode 'query=tax_tree(6204) AND library_source="GENOMIC"' \
  --data-urlencode 'fields=run_accession,study_accession,instrument_platform,instrument_model,library_strategy,first_public,base_count' --data-urlencode 'format=tsv' "$ENA" > "$D/ena_genomic_runs.tsv"
get -G --data-urlencode 'result=assembly' --data-urlencode 'query=tax_tree(6204)' \
  --data-urlencode 'format=tsv' "$ENA" > "$D/ena_assemblies.tsv"

python3 -I - "$D" "$OUT" "$NOW" <<'EOF'
import csv, json, re, sys
from pathlib import Path
D, OUT, NOW = Path(sys.argv[1]), sys.argv[2], sys.argv[3]
rows = []
a = [json.loads(l) for l in open(D / "ncbi_assembly.jsonl") if l.strip()]
desc = "; ".join(f"{x['accession']} {x['assembly_info'].get('assembly_level')} {x['assembly_info'].get('release_date')} "
                 f"[{x['assembly_info'].get('sequencing_tech', 'NA')}] {x['assembly_info'].get('assembly_status')}" for x in a)
lr = [x['accession'] for x in a if re.search(r"pacbio|nanopore|ont|minion|promethion|sequel|hifi", str(x['assembly_info'].get('sequencing_tech', '')), re.I)]
rows.append(("datasets summary genome taxon 6204 --assembly-version all", "NCBI Assembly (Datasets)", NOW, len(a),
             f"{len(a)} assemblies: {desc}. Long-read technology in metadata: {', '.join(lr) if lr else 'none'}"))
def n_ids(f):
    t = open(f).read(); m = re.search(r"<Count>(\d+)</Count>", t); return int(m.group(1)) if m else -1
rows.append(('txid6204[Organism:exp] AND ("pacbio smrt"[Platform] OR "oxford nanopore"[Platform])', "NCBI SRA (E-utilities esearch)", NOW,
             n_ids(D / "sra_longread_esearch.xml"), "long-read SRA experiments"))
ri = list(csv.DictReader(open(D / "sra_genomic_runinfo.csv"))) if (D / "sra_genomic_runinfo.csv").stat().st_size else []
ri = [r for r in ri if r.get("Run") and r.get("Run") != "Run"]
plat = sorted({(r.get("Platform"), r.get("Model")) for r in ri})
rows.append(('txid6204[Organism:exp] AND "genomic"[Source]', "NCBI SRA (esearch + efetch runinfo)", NOW, len(ri),
             f"{len(ri)} genomic runs; platforms/models: {', '.join(f'{p}/{m}' for p, m in plat) or 'none'}; runs: "
             + ", ".join(f"{r['Run']}({r.get('Platform')},{r.get('LibraryStrategy')},{r.get('ReleaseDate', '')[:10]})" for r in ri)))
def tsv(f):
    L = [l.rstrip("\n").split("\t") for l in open(f) if l.strip()]
    return (L[0], L[1:]) if L else ([], [])
h, r = tsv(D / "ena_longread_runs.tsv")
rows.append(('read_run: tax_tree(6204) AND instrument_platform in (PACBIO_SMRT, OXFORD_NANOPORE)', "ENA portal API", NOW, len(r),
             "; ".join("/".join(x) for x in r) or "none"))
h, r = tsv(D / "ena_genomic_runs.tsv")
plat = sorted({x[2] + "/" + x[3] for x in r}) if r else []
rows.append(('read_run: tax_tree(6204) AND library_source="GENOMIC"', "ENA portal API", NOW, len(r),
             f"platforms: {', '.join(plat) or 'none'}; runs: " + ", ".join(f"{x[0]}({x[2]},{x[5]})" for x in r)))
h, r = tsv(D / "ena_assemblies.tsv")
rows.append(('assembly: tax_tree(6204)', "ENA portal API", NOW, len(r), "; ".join("/".join(x) for x in r) or "none"))
with open(OUT, "w") as f:
    f.write("query\tsource\tdate_checked_utc\tn_results\tresult\n")
    for x in rows:
        f.write("\t".join(str(v).replace("\t", " ").replace("\n", " ") for v in x) + "\n")
print(open(OUT).read())
EOF
