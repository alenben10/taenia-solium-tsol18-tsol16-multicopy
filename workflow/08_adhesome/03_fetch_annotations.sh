#!/usr/bin/env bash
# Public-annotation downloads (no sequence data is sent anywhere; generic user agent):
#  * UniProt REST (release recorded in the *.headers files): T. solium proteome UP001732900 (SignalP / Phobius
#    / subcellular-location / InterPro cross-references; used as an independent cross-check), human
#    UP000005640 and pig UP000008227 (TM / signal / lipidation features; TM fallback for hosts).
#  * InterPro API: member-database signatures of every InterPro entry in config/adhesion_families.tsv
#    (used to choose the SMART prefilter models) -> data/interpro/api/<IPR>.json
#  * PANTHER 19.0 family HMMs of the PANTHER-only config entries, extracted (hmmfetch) from the
#    InterProScan data directory -> data/interpro/prefilter/panther_adhesion.hmm
set -euo pipefail
R=$(cd "$(dirname "$0")/../.." && pwd)
UA="generic-client/1.0"
U=$R/data/topology/uniprot; mkdir -p "$U"
[[ -s $U/UP001732900.tsv ]] || curl -s -D "$U/UP001732900.headers" -A "$UA" -o "$U/UP001732900.tsv" \
  "https://rest.uniprot.org/uniprotkb/stream?query=proteome:UP001732900&fields=accession,protein_name,gene_oln,gene_orf,gene_names,length,ft_signal,ft_transmem,ft_lipid,ft_propep,cc_subcellular_location,xref_interpro,xref_pfam,xref_smart,xref_prosite,xref_gene3d,xref_supfam,sequence&format=tsv"
for p in UP000005640:hsap UP000008227:sscr; do up=${p%%:*}; tag=${p##*:}
  [[ -s $U/$tag.$up.tsv ]] || curl -s -D "$U/$tag.$up.headers" -A "$UA" -o "$U/$tag.$up.tsv" \
    "https://rest.uniprot.org/uniprotkb/stream?query=proteome:$up&fields=accession,reviewed,protein_name,gene_primary,length,ft_signal,ft_transmem,ft_lipid,cc_subcellular_location,xref_interpro&format=tsv"
done
A=$R/data/interpro/api; mkdir -p "$A"
for i in $(awk -F'\t' 'NR>1 && $4!="legacy_not_adhesion"{print $7}' "$R/config/adhesion_families.tsv" | tr ';' '\n' | grep IPR | sort -u) IPR036116 IPR013783; do
  [[ -s $A/$i.json ]] || { curl -s -A "$UA" -o "$A/$i.json" "https://www.ebi.ac.uk/interpro/api/entry/interpro/$i"; sleep 0.3; }
done
source "${ADHESOME_CONDA_BASE:-$(conda info --base)}"/etc/profile.d/conda.sh; conda activate adhesome
P=$R/data/interpro/interproscan-5.78-109.0/data/panther/19.0/famhmm/binHmm
mkdir -p "$R/data/interpro/prefilter"
for f in 45976 10372 46342 12002 10082; do hmmfetch "$P" "$(grep -m1 "^NAME  PTHR$f.orig" "$P" | awk '{print $2}')"; done \
  > "$R/data/interpro/prefilter/panther_adhesion.hmm"
