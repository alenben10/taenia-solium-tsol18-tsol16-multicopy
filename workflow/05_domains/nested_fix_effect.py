#!/usr/bin/env python3
"""Effect of the nested-family (#=GF NE) exemption fix of pfam_scan.load_clans() on the STORED Pfam tables.

    python -I workflow/05_domains/nested_fix_effect.py [--out results/domains/nested_exemption_fix_effect.tsv]

Every stored raw table (results/domains/<tag>.pfam.raw.tsv, <tag>.pfam.clansubset.raw.tsv and the three
calibration copies in results/adhesome/outgroups/clansubset_validation/) is re-resolved twice with
pfam_scan.resolve(): with the pre-fix nesting table (raw NE IDs, i.e. no exemption) and with the fixed one
(accessions). Rows of the fixed re-resolution that differ from the stored resolved table are written out.
The raw tables store E-values to 3 significant digits, so re-reading can swap two domains with equal rounded
i-Evalue: a difference that the pre-fix re-resolution shows as well is a `tie_order_artefact`; a difference
between the pre-fix and the fixed re-resolution is `real_nested_exemption` (asserted to involve one of the
10 same-clan nested Pfam pairs). Nothing is regenerated; the summary per table goes to stdout.
Flags: in_adhesion_family_config (config/adhesion_families.tsv + workflow/08_adhesome/family_definition_supplement.tsv),
in_host_interface_panel (config/host_interface_families.tsv), in_clansubset_seed_set (seed families of
results/adhesome/outgroups/clansubset_families.tsv).
"""
import argparse
import csv, gzip, importlib.util, re, sys
from collections import defaultdict
from pathlib import Path
R = Path(__file__).resolve().parents[2]
_ap = argparse.ArgumentParser(); _ap.add_argument("--out", default=str(R / "results/domains/nested_exemption_fix_effect.tsv"))
OUTF = Path(_ap.parse_args().out)
spec = importlib.util.spec_from_file_location("pfam_scan", R / "workflow/05_domains/pfam_scan.py")
ps = importlib.util.module_from_spec(spec); spec.loader.exec_module(ps)
fam2clan, nested_fix = ps.load_clans()
# pre-fix nested table (verbatim logic of the old load_clans)
nested_old = defaultdict(set)
with gzip.open(R / "data/pfam/Pfam-A.hmm.dat.gz", "rt", errors="replace") as fh:
    cur = None
    for line in fh:
        if line.startswith("#=GF AC"):
            cur = line.split()[2].split(".")[0]
        elif line.startswith("#=GF NE") and cur:
            other = line.split()[2].strip(";").split(".")[0]
            nested_old[cur].add(other); nested_old[other].add(cur)
same_clan_pairs = {frozenset((a, b)) for a, v in nested_fix.items() for b in v
                   if fam2clan.get(a, ("",))[0] and fam2clan.get(a)[0] == fam2clan.get(b, ("",))[0]}
assert len(same_clan_pairs) == 10, len(same_clan_pairs)
def accs(path, col):
    out = set()
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            out |= set(re.findall(r"PF\d{5}", r.get(col) or ""))
    return out
adh = accs(R / "config/adhesion_families.tsv", "pfam_accessions") | accs(R / "workflow/08_adhesome/family_definition_supplement.tsv", "add_pfam_accessions")
panel = accs(R / "config/host_interface_families.tsv", "pfam_accessions") | accs(R / "config/host_interface_families.tsv", "membership_expression")
seeds = set()
with open(R / "results/adhesome/outgroups/clansubset_families.tsv") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        if r["seed_reasons"]:
            seeds.add(r["pfam_acc"])
def read(path, typed):
    rows = []
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if typed:
                r["i_evalue"] = float(r["i_evalue"]); r["domain_score"] = float(r["domain_score"])
                r["env_from"] = int(r["env_from"]); r["env_to"] = int(r["env_to"])
            rows.append(r)
    return rows
key = lambda r: (r["seq_id"], r["pfam_acc"], int(r["env_from"]), int(r["env_to"]))
pairs = []
for raw in sorted((R / "results/domains").glob("*.pfam.raw.tsv")):
    pairs.append((raw.name.split(".")[0], "results/domains/" + raw.name.replace(".raw", ""), raw))
for raw in sorted((R / "results/domains").glob("*.pfam.clansubset.raw.tsv")):
    pairs.append((raw.name.split(".")[0], "results/domains/" + raw.name.replace(".raw", ""), raw))
for raw in sorted((R / "results/adhesome/outgroups/clansubset_validation").glob("*.raw.tsv")):
    pairs.append((raw.name.split(".")[0], "results/adhesome/outgroups/clansubset_validation/" + raw.name.replace(".raw", ""), raw))
cols = ["gene_set", "stored_table", "change", "classification", "gene_id", "seq_id", "pfam_acc", "pfam_name", "clan_acc",
        "env_from", "env_to", "i_evalue", "domain_score", "nested_partner_overlapping", "in_adhesion_family_config",
        "in_host_interface_panel", "in_clansubset_seed_set"]
out, summ = [], []
for tag, stored_rel, raw in pairs:
    rows = read(raw, True)
    stored = {key(r): r for r in read(R / stored_rel, False)}
    old = {key(r): r for r in ps.resolve(rows, nested_old)}
    fix = {key(r): r for r in ps.resolve(rows, nested_fix)}
    added = set(fix) - set(stored); removed = set(stored) - set(fix)
    tie_add = set(old) - set(stored); tie_rem = set(stored) - set(old)       # artefacts of re-reading rounded E-values
    real_add = set(fix) - set(old); real_rem = set(old) - set(fix)
    byprot = defaultdict(list)
    for k in fix: byprot[k[0]].append(k)
    n = defaultdict(int)
    for change, ks, real, tie in (("added", added, real_add, tie_add), ("removed", removed, real_rem, tie_rem)):
        for k in sorted(ks):
            r = fix.get(k) or stored.get(k)
            if k in real and k not in tie:
                cls = "real_nested_exemption"
            elif k in tie and k not in real:
                cls = "tie_order_artefact"
            else:
                cls = "ambiguous"
            partners = [o for o in byprot[k[0]] + [x for x in stored if x[0] == k[0]] if o != k and o[2] <= k[3] and o[3] >= k[2]
                        and frozenset((o[1], k[1])) in same_clan_pairs]
            if cls == "real_nested_exemption" and change == "added":
                assert partners, (tag, k)
            n[(change, cls)] += 1
            out.append(dict(gene_set=tag, stored_table=stored_rel, change=change, classification=cls, gene_id=r["gene_id"],
                            seq_id=k[0], pfam_acc=k[1], pfam_name=r["pfam_name"], clan_acc=r["clan_acc"], env_from=k[2], env_to=k[3],
                            i_evalue=r["i_evalue"], domain_score=r["domain_score"],
                            nested_partner_overlapping=";".join(sorted({p[1] for p in partners})),
                            in_adhesion_family_config="yes" if k[1] in adh else "no",
                            in_host_interface_panel="yes" if k[1] in panel else "no",
                            in_clansubset_seed_set="yes" if k[1] in seeds else "no"))
    summ.append((tag, stored_rel, len(stored), len(fix), n[("added", "real_nested_exemption")], n[("removed", "real_nested_exemption")],
                 n[("added", "tie_order_artefact")] + n[("removed", "tie_order_artefact")], n[("added", "ambiguous")] + n[("removed", "ambiguous")],
                 len(set(old) ^ set(stored))))
with open(OUTF, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n"); w.writeheader()
    for r in out:
        w.writerow({**r, "i_evalue": r["i_evalue"] if isinstance(r["i_evalue"], str) else f"{r['i_evalue']:.3g}",
                    "domain_score": r["domain_score"] if isinstance(r["domain_score"], str) else f"{r['domain_score']:.1f}"})
print("gene_set\ttable\tn_stored\tn_fixed\treal_added\treal_removed\ttie_artefacts\tambiguous\told_rule_vs_stored_diffs")
for s in summ: print("\t".join(map(str, s)))
real = [r for r in out if r["classification"] == "real_nested_exemption"]
print("TOTAL real", len(real), "added", sum(r["change"] == "added" for r in real), "removed", sum(r["change"] == "removed" for r in real))
print("real in adhesion config", sum(r["in_adhesion_family_config"] == "yes" for r in real), "panel", sum(r["in_host_interface_panel"] == "yes" for r in real),
      "seed", sum(r["in_clansubset_seed_set"] == "yes" for r in real))
print("any changed row (incl artefacts) in adhesion/panel/seed:", sum((r["in_adhesion_family_config"] == "yes") or (r["in_host_interface_panel"] == "yes") or (r["in_clansubset_seed_set"] == "yes") for r in out))
from collections import Counter
print(Counter((r["pfam_name"], r["change"], r["classification"]) for r in out).most_common(40))
