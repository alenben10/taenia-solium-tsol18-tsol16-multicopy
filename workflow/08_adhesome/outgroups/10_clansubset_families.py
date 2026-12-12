#!/usr/bin/env python3
"""Define the clan-complete Pfam-A subset T used to annotate the outgroup proteomes.

    python -I workflow/08_adhesome/outgroups/10_clansubset_families.py

Seeds (every Pfam accession that any count in this layer or in the host-interface panel uses):
  * config/adhesion_families.tsv              pfam_accessions (all rows, legacy rows included)
  * workflow/08_adhesome/family_definition_supplement.tsv   add_pfam_accessions
  * config/host_interface_families.tsv        pfam_accessions (+ PF08246 Inhibitor_I29, annotation column)
  * architecture rows of the depletion claims and module-08 class 'adhesion_gpcr' (40_topology_classify.py:
    family adhesion_gpcr = GPS PF01825 / GAIN PF16489 AND 7tm_2 PF00002 or >= 5 TM): PF00002 + GAIN-domain
    families GAIN_SET below
  * lectin-type domains of results/adhesome/lectin_domains_by_species.tsv (pfam_acc column)
Closure (iterated to a fixed point):
  * clan: every Pfam-A family that shares a clan (Pfam-A.clans.tsv.gz) with a member of T;
  * nesting: every family declared nested (#=GF NE, Pfam-A.hmm.dat.gz) with a member of T.
Why this is exact: GA inclusion of a domain depends only on its own HMM's bit scores (per-HMM search,
fixed Z/domZ), and pfam_scan.py's clan resolution drops a domain only when it overlaps a better domain
OF THE SAME CLAN (NE pairs exempt). With every family of each touched clan in T, the resolved domains of
the families in T cannot differ from a full Pfam-A scan. (Proven empirically by 12_clansubset_check.py.)

Output: results/adhesome/outgroups/clansubset_families.tsv (pfam_acc, pfam_name, clan_acc, clan_name, seed_reasons,
closure_reason), one row per family in T, sorted by accession.
"""
from __future__ import annotations

import csv
import gzip
import sys
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
PFAM = REPO / "data" / "pfam"
OUT = REPO / "results" / "adhesome" / "outgroups" / "clansubset_families.tsv"
GAIN_SET = ["PF01825", "PF16489", "PF18619", "PF22259", "PF22261", "PF26574", "PF26588", "PF42329"]
ARCH_SEEDS = ["PF00002"] + GAIN_SET
EXTRA_PANEL = ["PF08246"]  # cathepsin propeptide (annotation of papain_c1 rows)


def split_acc(s: str) -> list[str]:
    return [a.strip() for a in (s or "").split(";") if a.strip().startswith("PF")]


def read_tsv(p: Path) -> list[dict]:
    with open(p) as fh:
        return list(csv.DictReader((l for l in fh if not l.startswith("#")), delimiter="\t"))


def seeds() -> dict[str, set]:
    s = defaultdict(set)
    for r in read_tsv(REPO / "config" / "adhesion_families.tsv"):
        for a in split_acc(r["pfam_accessions"]):
            s[a].add(f"adhesion_config:{r['family_id']}")
    for r in read_tsv(REPO / "workflow" / "08_adhesome" / "family_definition_supplement.tsv"):
        for a in split_acc(r["add_pfam_accessions"]):
            s[a].add(f"adhesion_supplement:{r['family_id']}")
    for r in read_tsv(REPO / "config" / "host_interface_families.tsv"):
        for a in split_acc(r["pfam_accessions"]):
            s[a].add(f"host_interface_panel:{r['family_id']}")
    for a in EXTRA_PANEL:
        s[a].add("host_interface_panel:papain_c1_annotation")
    for a in ARCH_SEEDS:
        s[a].add("architecture:adhesion_gpcr_7tm2_gps")
    for r in read_tsv(REPO / "results" / "adhesome" / "lectin_domains_by_species.tsv"):
        if r["pfam_acc"].startswith("PF"):
            s[r["pfam_acc"]].add("lectin_domain")
    return s


def load_pfam_meta():
    fam2clan, names, clan_members = {}, {}, defaultdict(set)
    with gzip.open(PFAM / "Pfam-A.clans.tsv.gz", "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 4:
                names[f[0]] = f[3]
                if f[1]:
                    fam2clan[f[0]] = (f[1], f[2])
                    clan_members[f[1]].add(f[0])
    # '#=GF NE' lines give the nested family's NAME (Pfam ID), not its accession: translate via Pfam-A.clans.tsv.
    # (Until round 1, workflow/05_domains/pfam_scan.py load_clans() stored the raw names, so its NE exemption never
    # matched an accession. FIXED on 2026-12-12 in pfam_scan.py (NE IDs translated to accessions); the stored Pfam
    # tables were NOT regenerated (effect: results/domains/nested_exemption_fix_effect.tsv, none in the adhesion or
    # panel families). The subset scan imports load_clans()/resolve() at run time, so it reproduces the full scan
    # exactly when both run with the same pfam_scan.py version; a re-run now applies the exemption.)
    name2acc = {v: k for k, v in names.items()}
    nested = defaultdict(set)
    with gzip.open(PFAM / "Pfam-A.hmm.dat.gz", "rt", errors="replace") as fh:
        cur = None
        for line in fh:
            if line.startswith("#=GF AC"):
                cur = line.split()[2].split(".")[0]
            elif line.startswith("#=GF NE") and cur:
                raw = line.split()[2].strip(";").split(".")[0]
                other = raw if raw.startswith("PF") else name2acc.get(raw)
                if other is None:
                    raise ValueError(f"nested family {raw!r} of {cur} not found in Pfam-A.clans.tsv")
                nested[cur].add(other)
                nested[other].add(cur)
    return fam2clan, names, clan_members, nested


def closure(seed_accs, fam2clan, clan_members, nested):
    """Return {acc: closure_reason} for the clan- and nesting-closed set."""
    reason = {a: "seed" for a in seed_accs}
    changed = True
    while changed:
        changed = False
        for a in list(reason):
            c = fam2clan.get(a, ("", ""))[0]
            for b in sorted(clan_members.get(c, ())):
                if b not in reason:
                    reason[b] = f"clan:{c}(via {a})"
                    changed = True
            for b in sorted(nested.get(a, ())):
                if b not in reason:
                    reason[b] = f"nesting(NE with {a})"
                    changed = True
    return reason


def main() -> int:
    s = seeds()
    fam2clan, names, clan_members, nested = load_pfam_meta()
    unknown = sorted(a for a in s if a not in names)
    if unknown:
        print(f"WARNING: seed accessions not in Pfam-A 39.0 (dropped): {unknown}", file=sys.stderr)
    reason = closure([a for a in s if a in names], fam2clan, clan_members, nested)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    tmp = OUT.with_name(OUT.name + ".tmp")
    with open(tmp, "w") as fh:
        fh.write("pfam_acc\tpfam_name\tclan_acc\tclan_name\tseed_reasons\tclosure_reason\n")
        for a in sorted(reason):
            c = fam2clan.get(a, ("", ""))
            fh.write(f"{a}\t{names.get(a, '')}\t{c[0]}\t{c[1]}\t{';'.join(sorted(s.get(a, ())))}\t{reason[a]}\n")
    tmp.replace(OUT)
    clans = sorted({fam2clan[a][0] for a in reason if a in fam2clan})
    print(f"seeds: {len(s)} accessions ({len(unknown)} unknown); T: {len(reason)} families in {len(clans)} clans "
          f"+ {sum(1 for a in reason if a not in fam2clan)} clan-less; written {OUT.relative_to(REPO)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
