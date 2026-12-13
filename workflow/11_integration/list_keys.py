#!/usr/bin/env python
"""Print key numbers of results/integrated/key_numbers.tsv by topic or name pattern (for the synthesis writer).

    python workflow/11_integration/list_keys.py --topics              # topics and how many keys each has
    python workflow/11_integration/list_keys.py --topic gene_models   # all keys of one topic
    python workflow/11_integration/list_keys.py --grep wpe_tsol18     # keys whose name matches a regex
    python workflow/11_integration/list_keys.py --grep '^wpe_15loci' --full   # untruncated definitions + source

Read-only; prints `name = value [status]` and the definition (truncated to one line unless --full). The topic of a key
is the first TOPICS pattern its name matches (order matters); everything else is 'other'.
"""
import argparse
import re
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import outroot  # noqa: E402

KEYS = outroot.path("results/integrated/key_numbers.tsv")     # follows ADHESOME_INTEGRATED_OUT
TOPICS = [  # (topic, regex on the key name, what it covers)
    # round 2: the module key tables imported by reference (column key_table) come first, by their own prefixes
    ("module_reads", r"^r2read_", "module 12 key table (results/read_based/r2_key_numbers.tsv; imported by reference)"),
    ("module_structure", r"^struct_", "module 15 key table (results/structure/r2_key_numbers.tsv; imported)"),
    ("module_conservation", r"^(dcan_|taenia_cons_|tmul_vs_tsag_)", "module 17 key table (results/conservation/r2_key_numbers.tsv; imported)"),
    ("module_loci_next", r"^(wbps_|mex_|crossasm_|saturation_)", "locus-team key table (results/loci_next/r2_key_numbers.tsv; imported)"),
    ("gene_models", r"^(wpe_|r2_units_|round1_units_|r2_fragment_flag|r2_protein_prediction|distinct_genes_range|n_OAF_annotated|n_records_|n_ESTs|n_tsol_genbank|n_family_relevant|junction_spanning|L060_hybrid|seven_contradicted|n_withdrawn_models|n_joined_or|n_gene_groups|n_membership_change|mixed_)",
     "gene models: member table, evidence classes, support strength / sources, 15-loci comparison, TSOL18, L060 hybrid / L084 fragment, integrity, nomenclature (+ the gene-model team's r2 key table)"),
    ("review", r"^(review_points|response_status)", "referee points (triage) and response status"),
    ("consistency", r"^consistency", "cross-module consistency audit"),
    ("loci", r"^(loci_|locval_|loci__)", "genome-wide locus search, join and validation"),
    ("read_depth", r"^(readcn_|read_)", "read-depth copy number and read-backed variation (module 12)"),
    ("expression", r"(egg|activation|taurocholate|_tpm|rnaseq_|^est_|^cyst_spliced)", "calibrated egg evidence and activation (module 06)"),
    ("xspecies_expression", r"^xspecies_", "cross-species stage expression (module 13)"),
    ("family", r"^(oaf_|oncA_like|family_|unit_rule|unit_discreteness|membership_minscore|phylogeny|synteny|tmul_to18|tsol_1[68]K|tsol18|tsol16|tso31|isolate_)",
     "oncosphere-antigen family membership, counting rule, loci, calibration, phylogeny"),
    ("adhesome", r"^(adhesome|strict_|permissive_|evidence__|integrins|lectins|agpcr|fn3_|ctype_|expanded_|depletion_|lineage_|surface_|curated_models|genes_expression)",
     "adhesome sizes, classes, topology predictions, cross-species rates"),
    ("orthology_host", r"^(orthofinder|genome_no_host|genome_lineage|parasite_specific|screen_|panel_|largefam_)", "orthology, host similarity, screens, host-interface panel"),
    ("data", r"^(genes_|n_|assembly_|proteome_|flatworm_core|species_policy|library_|draft2024|crosswalk|master_rows|membership_freeze)",
     "data sets, completeness, library, crosswalk, master-table size"),
]


def topic_of(name):
    for t, pat, _ in TOPICS:
        if re.search(pat, name):
            return t
    return "other"


def main(argv=None):
    a = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    a.add_argument("--grep", help="regex on the key name")
    a.add_argument("--topic", help="one topic (see --topics)")
    a.add_argument("--topics", action="store_true", help="list topics with key counts")
    a.add_argument("--status", help="only keys with this status (ok, pending, from_report_text, ...)")
    a.add_argument("--full", action="store_true", help="full definition, source file and definition_set")
    args = a.parse_args(argv)
    K = pd.read_csv(KEYS, sep="\t", dtype=str, keep_default_na=False)
    K["topic"] = K.name.map(topic_of)
    if args.topics:
        desc = {t: d for t, _, d in TOPICS}
        for t, n in K.topic.value_counts().items():
            print(f"{t:22s} {n:4d}  {desc.get(t, 'keys matching no topic pattern')}")
        return 0
    if args.topic:
        K = K[K.topic == args.topic]
    if args.grep:
        K = K[K.name.str.contains(args.grep, regex=True)]
    if args.status:
        K = K[K.status == args.status]
    for t, g in K.groupby("topic", sort=False):
        print(f"## {t} ({len(g)})")
        for r in g.itertuples():
            print(f"{r.name} = {r.value} [{r.status}]")
            d = r.definition if args.full else (r.definition[:150] + (" ..." if len(r.definition) > 150 else ""))
            print(f"    {d}")
            if args.full:
                print(f"    source: {r.source_file}; definition_set: {r.definition_set}")
    if not len(K):
        print("no key matches", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
