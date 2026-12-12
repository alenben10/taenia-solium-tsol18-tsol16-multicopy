#!/usr/bin/env python3
"""Step 6: composition tables and manifests/library_summary.md.

Outputs
  manifests/library_composition.tsv    long table: level x dimension x category
  manifests/library_family_table.tsv   per family: Pfams, UniProtKB counts, in-library counts
  manifests/library_legacy_comparison.tsv
  manifests/library_summary.md
"""
import gzip
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import libcommon as lc  # noqa: E402

LEVELS = ["accessions", "nr100", "c90", "c70", "c50"]


def load_counts():
    out = {}
    with open(lc.MANIFESTS / "library_counts.tsv") as fh:
        next(fh)
        for line in fh:
            qid, n, _note, _q = line.rstrip("\n").split("\t", 3)
            out[qid] = int(n)
    return out


def pct(a, b):
    return f"{100 * a / b:.1f}" if b else "0.0"


def md_table(header, rows):
    s = "| " + " | ".join(header) + " |\n|" + "|".join("---" for _ in header) + "|\n"
    for r in rows:
        s += "| " + " | ".join(str(x) for x in r) + " |\n"
    return s


def main():
    fams = lc.load_families()
    fam_by_id = {f["family_id"]: f for f in fams}
    counts = load_counts()
    plan = lc.load_plan()
    release = json.loads(lc.RELEASE_PIN.read_text())
    versions = json.loads((lc.MANIFESTS / "library_signature_versions.json").read_text())
    cstats = json.loads((lc.MANIFESTS / "library_cluster_stats.json").read_text())
    astats = json.loads((lc.MANIFESTS / "library_assemble_stats.json").read_text())
    dcheck = json.loads((lc.MANIFESTS / "library_download_check.json").read_text())

    meta = {}
    fd_n, fn_n, prim_n = Counter(), Counter(), Counter()
    leg_n = Counter()
    routes_n = Counter()
    route_sets = Counter()
    n_ctrl = 0
    with gzip.open(lc.DATA / "library_metadata.tsv.gz", "rt") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        ix = {c: i for i, c in enumerate(hdr)}
        for line in fh:
            v = line.rstrip("\n").split("\t")
            acc = v[ix["accession"]]
            meta[acc] = (v[ix["taxon_group"]], v[ix["primary_family"]], v[ix["primary_tier"]], int(v[ix["length"]]))
            for x in lc.split_multi(v[ix["families_domain"]]):
                fd_n[x] += 1
            for x in lc.split_multi(v[ix["families_name"]]):
                fn_n[x] += 1
            for x in lc.split_multi(v[ix["families_legacy2024"]]):
                leg_n[x] += 1
            prim_n[v[ix["primary_family"]]] += 1
            r = v[ix["routes"]]
            route_sets[r] += 1
            for c in r:
                routes_n[c] += 1
            n_ctrl += v[ix["is_control"]] == "true"
    self_rows = lc.read_tsv(lc.DATA / "self_set_metadata.tsv")
    self_routes = Counter(r["routes"] for r in self_rows)

    # representative sets per level
    rep_sets = {"accessions": list(meta)}
    with gzip.open(lc.DATA / "library_nr100_groups.tsv.gz", "rt") as fh:
        next(fh)
        rep_sets["nr100"] = [l.split("\t", 1)[0] for l in fh]
    for L in (90, 70, 50):
        reps = set()
        with gzip.open(lc.DATA / "clusters" / f"library_c{L}_members.tsv.gz", "rt") as fh:
            next(fh)
            for l in fh:
                reps.add(l.split("\t", 1)[0])
        rep_sets[f"c{L}"] = sorted(reps)

    comp = []  # level, dimension, category, n, residues
    by_level = {}
    for lev in LEVELS:
        accs = rep_sets[lev]
        d = {"taxon_group": Counter(), "primary_tier": Counter(), "primary_family": Counter()}
        r = {"taxon_group": Counter(), "primary_tier": Counter(), "primary_family": Counter()}
        tot_res = 0
        for a in accs:
            g, pf, pt, ln = meta[a]
            tot_res += ln
            for dim, cat in (("taxon_group", g), ("primary_tier", pt or "none"), ("primary_family", pf)):
                d[dim][cat] += 1
                r[dim][cat] += ln
        by_level[lev] = (len(accs), tot_res, d)
        comp.append((lev, "total", "all", len(accs), tot_res))
        for dim in d:
            for cat, n in d[dim].most_common():
                comp.append((lev, dim, cat, n, r[dim][cat]))
    with open(lc.MANIFESTS / "library_composition.tsv", "w") as fh:
        fh.write("level\tdimension\tcategory\tn_sequences\tn_residues\n")
        for row in comp:
            fh.write("\t".join(map(str, row)) + "\n")

    # family table
    ftab = []
    for f in fams:
        fid = f["family_id"]
        ftab.append({
            "family_id": fid, "tier": f["tier"], "b_route": f["b_route"], "pfam": ";".join(f["pfam"]),
            "uniprotkb_by_pfam": counts.get(f"F_{fid}_pfam", ""),
            "uniprotkb_by_name": counts.get(f"A_{fid}", ""),
            "library_by_domain": fd_n.get(fid, 0), "library_by_name": fn_n.get(fid, 0),
            "library_primary": prim_n.get(fid, 0),
            "c70_primary": by_level["c70"][2]["primary_family"].get(fid, 0),
        })
    cols = list(ftab[0].keys())
    with open(lc.MANIFESTS / "library_family_table.tsv", "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in ftab:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")

    # legacy comparison
    legacy = lc.read_tsv(lc.LEGACY_TSV)
    ltab = []
    for r in legacy:
        kw = r["legacy_keyword"].replace(" ", "_")
        ltab.append({
            "legacy_keyword": r["legacy_keyword"], "table2_2024": int(r["table2_count_2024"]),
            "uniprotkb_verbatim_today": counts[f"L_verbatim_{kw}"],
            "uniprotkb_corrected_today": counts[f"L_corrected_{kw}"],
            "library_2024regex_today": leg_n.get(r["legacy_keyword"], 0),
            "family_id": r["family_id"], "status": r["status"],
        })
    cols = list(ltab[0].keys())
    with open(lc.MANIFESTS / "library_legacy_comparison.tsv", "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in ltab:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")

    # ---------------- markdown ----------------
    n_acc, res_acc, d_acc = by_level["accessions"]
    s = []
    s.append("# Protein reference library (02_library) - build summary\n\n")
    s.append(f"Generated {lc.utcnow()} by `workflow/02_library/06_summary.py`. All numbers below are produced by the workflow; "
             "see `manifests/library_queries.tsv` for every REST query.\n\n")
    s.append("## Release\n\n")
    s.append(f"* UniProtKB release **{release['release']}** (release date {release['release_date']}; pinned {release['pinned_at_utc']}; "
             f"every response's `X-UniProt-Release` header checked against the pin).\n"
             f"* InterPro {versions['interpro']['version']}, Pfam {versions['pfam']['version']} (signature checks: `manifests/library_signature_check.tsv`).\n"
             f"* UniProtKB size at this release: {counts['uniprotkb_total']:,} entries ({counts['swissprot_total']:,} Swiss-Prot).\n")
    s.append("\n## Numbers at each step\n\n")
    rows = [
        ("A: corrected name queries (all UniProtKB)", f"{plan['counts']['A']:,}"),
        ("B: family Pfam signatures (route-B families only)", f"{plan['counts']['B']:,}"),
        ("A u B", f"{plan['counts']['AB']:,}"),
        ("B restricted to Swiss-Prot u reference proteomes?", "yes" if plan["b_restricted"] else
         f"no (A u B <= {plan['max_union']:,}; restriction would have kept {counts.get('B_union_restricted_info', 0):,} of B)"),
        ("C: positive controls", f"{dcheck['controls']:,} ({dcheck['controls_already_in_AB']} already in A u B)"),
        ("A u B u C", f"{astats['accessions_total_incl_self']:,}"),
        ("self set (taxid 6204; searched separately)", f"{astats['self']:,}"),
        ("main library accessions (A u B u C minus taxid 6204)", f"{astats['main']:,} ({res_acc:,} residues)"),
        ("unique sequences (nr100)", f"{cstats['nr100']['unique_sequences']:,} ({cstats['nr100']['residues']:,} residues; {cstats['nr100']['protected']:,} protected)"),
    ]
    for L in (90, 70, 50):
        rows.append((f"{L}% identity representatives", f"{cstats[str(L)]['representatives']:,} ({cstats[str(L)]['residues']:,} residues)"))
    s.append(md_table(["step", "n"], rows))
    s.append(f"\nRoute membership of main-library accessions: A {routes_n['A']:,}; B {routes_n['B']:,}; C {routes_n['C']:,}. "
             f"Exclusive combinations: " + ", ".join(f"{k}: {v:,}" for k, v in sorted(route_sets.items())) + ".\n")
    s.append(f"Self set routes: " + ", ".join(f"{k}: {v}" for k, v in sorted(self_routes.items())) + ".\n")
    s.append(f"\nClustering: `mmseqs cluster` (MMseqs2 {cstats['params']['mmseqs_version']}), hierarchical nr100 -> 90 -> 70 -> 50 % identity, "
             f"coverage >= {cstats['params']['coverage']} of both sequences (`--cov-mode 0`), `--cluster-reassign 1`. "
             f"Platyhelminthes sequences and route-C controls ({cstats['nr100']['protected']:,} unique sequences) are kept as singleton representatives at every level.\n")

    s.append("\n## Families\n\n")
    s.append(md_table(["family", "tier", "Pfam (route B if b_route=yes)", "UniProtKB by Pfam", "UniProtKB by name",
                       "library: domain", "library: name", "library: primary", "c70: primary"],
                      [(r["family_id"], r["tier"], (r["pfam"] or "-") + ("" if r["b_route"] == "yes" else " (not used for selection)" if r["pfam"] else ""),
                        f"{r['uniprotkb_by_pfam']:,}" if r["uniprotkb_by_pfam"] != "" else "-",
                        f"{r['uniprotkb_by_name']:,}" if r["uniprotkb_by_name"] != "" else "-",
                        f"{r['library_by_domain']:,}", f"{r['library_by_name']:,}", f"{r['library_primary']:,}",
                        f"{r['c70_primary']:,}") for r in ftab]
                      + [("unassigned", "", "", "", "", "", "", f"{prim_n.get('unassigned', 0):,}",
                          f"{by_level['c70'][2]['primary_family'].get('unassigned', 0):,}")]))
    s.append("\n'library: domain' counts InterPro as well as Pfam signatures listed for the family; "
             "'primary' is the single additive label (see workflow/02_library/README.md for the precedence rule).\n")

    s.append("\n## Taxon composition\n\n")
    hdr = ["taxon group"] + [f"{lev} n (%)" for lev in LEVELS]
    rows = []
    for g in lc.TAXON_GROUP_ORDER:
        row = [g]
        for lev in LEVELS:
            n, _r, d = by_level[lev]
            row.append(f"{d['taxon_group'].get(g, 0):,} ({pct(d['taxon_group'].get(g, 0), n)})")
        rows.append(row)
    rows.append(["total"] + [f"{by_level[lev][0]:,}" for lev in LEVELS])
    s.append(md_table(hdr, rows))
    s.append("\n## Tier composition (primary tier)\n\n")
    tiers = ["core_adhesion", "ecm", "junction_cytoplasmic", "legacy_not_adhesion", "none"]
    rows = []
    for t in tiers:
        row = [t]
        for lev in LEVELS:
            n, _r, d = by_level[lev]
            row.append(f"{d['primary_tier'].get(t, 0):,} ({pct(d['primary_tier'].get(t, 0), n)})")
        rows.append(row)
    s.append(md_table(["tier"] + [f"{lev} n (%)" for lev in LEVELS], rows))

    s.append("\n## 2024 keywords vs today\n\n")
    s.append("2024 = Table 2 family sizes of the 2024 library (exact queries/release unknown). 'verbatim' = the 2024 keyword "
             "as a UniProt protein_name phrase query today; 'corrected' = corrected query; 'library, 2024 regex' = entries of the "
             "new main library that the ORIGINAL 2024 header regexes would label with that keyword.\n\n")
    s.append(md_table(["2024 keyword", "2024 Table 2", "UniProtKB verbatim today", "UniProtKB corrected today",
                       "library, 2024 regex", "new family", "status"],
                      [(r["legacy_keyword"], f"{r['table2_2024']:,}", f"{r['uniprotkb_verbatim_today']:,}",
                        f"{r['uniprotkb_corrected_today']:,}", f"{r['library_2024regex_today']:,}", r["family_id"], r["status"])
                       for r in ltab]))
    s.append(DIFF_TEXT.format(
        n_main=f"{astats['main']:,}", n70=f"{cstats['70']['representatives']:,}",
        chord_acc=pct(d_acc["taxon_group"].get("Chordata-Mammalia", 0) + d_acc["taxon_group"].get("Chordata-other", 0), n_acc),
        bact_acc=pct(d_acc["taxon_group"].get("Bacteria", 0), n_acc),
        cest_acc=pct(d_acc["taxon_group"].get("Platyhelminthes-Cestoda", 0), n_acc),
        chord_70=pct(by_level["c70"][2]["taxon_group"].get("Chordata-Mammalia", 0) + by_level["c70"][2]["taxon_group"].get("Chordata-other", 0), by_level["c70"][0]),
        cest_70=pct(by_level["c70"][2]["taxon_group"].get("Platyhelminthes-Cestoda", 0), by_level["c70"][0]),
        flat_70=pct(by_level["c70"][2]["taxon_group"].get("Platyhelminthes-Cestoda", 0) + by_level["c70"][2]["taxon_group"].get("Platyhelminthes-other", 0), by_level["c70"][0]),
        n_self=astats["self"], release=release["release"], interpro=versions["interpro"]["version"], pfam=versions["pfam"]["version"],
        A=f"{plan['counts']['A']:,}", B=f"{plan['counts']['B']:,}", AB=f"{plan['counts']['AB']:,}",
        nctrl=dcheck["controls"], nbfam=sum(1 for f in fams if f["b_route"] == "yes"), nr100=f"{cstats['nr100']['unique_sequences']:,}",
        n90=f"{cstats['90']['representatives']:,}", n50=f"{cstats['50']['representatives']:,}",
    ))
    (lc.MANIFESTS / "library_summary.md").write_text("".join(s))
    lc.log("wrote manifests/library_summary.md")


DIFF_TEXT = """
## How this library differs from the 2024 library (draft text for Methods)

The 2024 library (~1.07 million UniProtKB sequences) was assembled from 25 protein-name keywords whose exact
queries and UniProt release were not recorded, and family labels were assigned afterwards by regular expressions on
FASTA headers. Several keywords never matched UniProt nomenclature ('Adhesion GPCr', 'Plekstrin Homology Domain',
'Bacteria adhesin', 'Cell-cell adhesion' as a phrase; 'Alpha catulin' failed at the header-regex step because UniProt
writes 'Alpha-catulin'), 'Adhesion' acted as a catch-all, four keywords (pleckstrin homology, vimentin, dystrophin,
catenin) denote intracellular proteins, proteins were counted under several families, and the validated taeniid
oncosphere vaccine antigens were absent. The new library was rebuilt reproducibly from UniProtKB release {release}
(InterPro {interpro}, Pfam {pfam}) by scripted REST queries whose URLs, counts and checksums are logged. Membership is the union of
(A) corrected name queries continuous with the 2024 keywords ({A} entries), (B) entries carrying curated Pfam
signatures of {nbfam} adhesion-related families ({B} entries; non-adhesion legacy families are labelled but never used for
selection), giving {AB} entries in A u B, and (C) {nctrl} curated positive controls (T. solium oncosphere antigens and their
taeniid orthologues). Taenia solium entries (taxid 6204; {n_self} entries) were removed from the search library and placed
in a separate self set, to be searched only as a positive control. The main library contains {n_main} accessions
({nr100} unique sequences), reduced with MMseqs2 to {n90}, {n70} and {n50} representatives at 90, 70 and 50 % identity
(>= 80 % coverage of both sequences), while every flatworm sequence and every control was kept as its own representative.
Every entry carries domain-based family labels (Pfam/InterPro), name-based labels, the labels the 2024 regexes would have
given, and one primary family assigned by an explicit precedence rule, so that family counts are additive. The library
remains dominated by vertebrate sequences at the accession level ({chord_acc} % Chordata; {bact_acc} % Bacteria; {cest_acc} % Cestoda),
which reflects database composition; at 70 % identity Chordata fall to {chord_70} % and Cestoda make up {cest_70} %
(all Platyhelminthes {flat_70} %). Because domain families such as Ig, FnIII, EGF, vWA and C-type lectin are promiscuous, membership
of the library indicates the presence of an adhesion-associated module, not adhesion function.
"""


if __name__ == "__main__":
    main()
