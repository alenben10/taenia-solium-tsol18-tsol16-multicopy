#!/usr/bin/env bash
# Published family sequences: (1) UniProtKB entries from Cestoda (taxon 6199) whose protein
# names match oncosphere-antigen terms (broad on purpose; non-family proteins such as
# Sin3-associated, Ca-binding, Tso22 troponin, 8-kDa/TS18 are removed later by sequence),
# (2) GenBank nucleotide records for T. solium antigens (isolate variation) and
# taeniid 18-kDa/HP6 homologues. Snapshot date recorded; queries are public terms only.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
O="$ROOT/data/antigen_family/refseqs"; mkdir -p "$O"
UA="generic-bioinformatics-client"
Q='(taxonomy_id:6199) AND ((protein_name:oncosphere) OR (protein_name:tsol18) OR (protein_name:tsol45) OR (protein_name:tso45) OR (protein_name:tsol16) OR (protein_name:eg95) OR (protein_name:em95) OR (protein_name:"host-protective") OR (protein_name:"45W") OR (protein_name:"45 kDa antigen") OR (protein_name:tso31) OR (protein_name:"Tsa-9") OR (protein_name:"Tsa-18") OR (protein_name:"18 kDa") OR (protein_name:"16 kDa") OR (protein_name:"vaccine antigen"))'
echo "$Q" > "$O/uniprot_query.txt"
curl -sS -G -A "$UA" https://rest.uniprot.org/uniprotkb/stream --data-urlencode "query=$Q" --data-urlencode format=fasta > "$O/uniprot_candidates.fasta"
curl -sS -G -A "$UA" https://rest.uniprot.org/uniprotkb/stream --data-urlencode "query=$Q" --data-urlencode format=tsv \
  --data-urlencode "fields=accession,id,reviewed,protein_name,gene_names,organism_name,organism_id,length,ft_signal,ft_carbohyd,xref_embl,xref_proteomes,xref_interpro,fragment,lit_pubmed_id,date_created" > "$O/uniprot_candidates.tsv"
curl -sS -I -A "$UA" "https://rest.uniprot.org/uniprotkb/O96346" | grep -i -E "x-uniprot-release:|x-uniprot-release-date" > "$O/uniprot_release.txt" || true
E=https://eutils.ncbi.nlm.nih.gov/entrez/eutils
TERMS=('Taenia solium[Organism] AND (TSOL18 OR TSOL45 OR TSO45 OR TSOL16 OR Tso31 OR oncosphere OR "18 kDa" OR "45W") NOT WGS[Filter] NOT mitochondrion[filter]'
       'TSOL18' 'HP6 AND Taenia' '"18 kDa oncosphere antigen"' 'Taenia[Organism] AND (TSA18 OR TSA9 OR To18 OR To16 OR 45W OR "oncosphere protein")')
: > "$O/nuccore_ids.txt"
for t in "${TERMS[@]}"; do
  curl -sS -A "$UA" -G "$E/esearch.fcgi" --data-urlencode db=nuccore --data-urlencode "term=$t" --data-urlencode retmax=500 --data-urlencode tool=generic_client \
   | grep -o "<Id>[0-9]*" | sed 's/<Id>//' >> "$O/nuccore_ids.txt"; sleep 0.5
done
sort -u "$O/nuccore_ids.txt" -o "$O/nuccore_ids.txt"
# drop WGS contigs (huge) by fetching docsums first
curl -sS -A "$UA" -G "$E/esummary.fcgi" --data-urlencode db=nuccore --data-urlencode "id=$(paste -sd, "$O/nuccore_ids.txt")" --data-urlencode tool=generic_client \
 | python3 -I -c "
import sys,re
x=sys.stdin.read()
for d in re.findall(r'<DocSum>(.*?)</DocSum>',x,re.S):
    i=re.search(r'<Id>(\d+)</Id>',d).group(1); L=int(re.search(r'\"Length\" Type=\"Integer\">(\d+)<',d).group(1))
    if L<20000: print(i)
" > "$O/nuccore_ids.small.txt"
curl -sS -A "$UA" -G "$E/efetch.fcgi" --data-urlencode db=nuccore --data-urlencode "id=$(paste -sd, "$O/nuccore_ids.small.txt")" \
  --data-urlencode rettype=gb --data-urlencode retmode=text --data-urlencode tool=generic_client > "$O/published_nuccore.gb"
date -u +%FT%TZ > "$O/retrieved_utc.txt"
grep -c "^LOCUS" "$O/published_nuccore.gb"; grep -c ">" "$O/uniprot_candidates.fasta"
