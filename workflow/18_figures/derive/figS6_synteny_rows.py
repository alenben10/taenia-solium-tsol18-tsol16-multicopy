#!/usr/bin/env python3
"""Derived table of Fig S6: gene order around the named arrays of module 10's figure G, one row per assembly, at most
six rows per panel. Panels A-C: the three synteny groups with positional evidence (SG001, SG023, SG129; the groups
of Fig 2D), rows as below. Panels D-G (lead's ruling: no group of figure G is left out): the To18 array (SG133), the
16K arrays (SG138-SG140), the EG95 genes (SG014, SG015) and SG078, with ARRAY rows only for the assemblies that carry
an array of the group (any evidence class); module 10's interval rows of these groups are named, not drawn.

Rows (canonical species order; consistency_rules section 1):
- an ARRAY row for every assembly whose row of the group has positional evidence (evidence class reference, strong
  or moderate in `synteny_groups`; 'inherited', 'projection_only' and 'block_edge_only' rows have none and are not
  drawn); T. solium is drawn once, by its assembly with the strongest evidence (then most shared anchors);
  one contig per row: the contig of the group's array with most loci, with the group's other arrays on that contig
  within 500 kb; window = arrays + their six nearest anchor genes per side, at least 120 kb and at most 400 kb
  beyond the arrays (the window rule of module 10, fig_synteny.py win()); anchors = the anchor genes of
  `synteny_anchors` of the drawn arrays inside the window; family loci = the FROZEN locus table
  (`family_loci_membership`, members of the OAF or the oncA-like group) inside the window;
- an INTERVAL row for an Echinococcus species without an array row: the anchor-defined interval of module 10's
  figure G (`array_synteny`, rows 'interval (bracketed, n anchors)'), its anchors and any frozen family locus;
- the H. microstoma row: the bracketed interval of Fig 2D (`positional_absence_tracks`, `positional_absence_summary`).
If more than six rows qualify, T. asiatica (sister species of T. saginata, which is drawn) is left out; every row
not drawn is written with feature 'row not drawn' and the reason.
Orientation: a row is reversed when its anchors shared with the T. multiceps reference row (or, failing two shared
anchors, with the row above) run in the opposite order.

Output: figures/derived/figS6_synteny_rows.tsv (registered as fig_s6_synteny_rows)
Run: cd workflow/18_figures && nice -n 10 python -B derive/figS6_synteny_rows.py
"""
import itertools
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE))

import pandas as pd  # noqa: E402

import figio          # noqa: E402
import figstyle as fs  # noqa: E402

OUT = figio.REPO / "figures/derived/figS6_synteny_rows.tsv"
# (groups of one panel, row rule): 'positional' = rows with positional evidence plus the Echinococcus and
# H. microstoma intervals (the three groups of Fig 2D); 'carrying' = only the assemblies that carry an array of the
# group (the other named arrays of module 10's figure G; lead's ruling 2026-12-12: no group is left out)
PANELS = ((("SG001",), "positional"), (("SG023",), "positional"), (("SG129",), "positional"),
          (("SG133",), "carrying"), (("SG138", "SG139", "SG140"), "carrying"), (("SG014", "SG015"), "carrying"),
          (("SG078",), "carrying"))
# assemblies in canonical order (consistency_rules section 1; T. solium assemblies in registry order)
ORDER = ("tsol_wbps", "tsol_mex", "tsol_hua", "tsol_pun", "tsag", "tasi", "tmul", "htae", "emul", "egra", "hmic")
POSITIONAL = ("reference", "strong", "moderate")
EVIDENCE_RANK = {"reference": 0, "strong": 1, "moderate": 2, "projection_only": 3, "block_edge_only": 4,
                 "inherited": 5}
MAX_ROWS = 6
DROP_FIRST = ("tasi",)
PAD, MAX_PAD, NEAR, RANK = 120_000, 400_000, 500_000, 6          # module-10 window rule (fig_synteny.py win())
ECHINO = ("emul", "egra")


def display_sequence(contig: str, tag: str) -> str:
    """contig / scaffold name as printed (prefix 'pathogen_TSM_' / 'pathogen_EmW_' removed; E. granulosus
    chromosomes as 'chromosome n')"""
    s = re.sub(r"^pathogen_(?:TSM|EmW)_", "", str(contig))
    s = re.sub(r"^scaffold_(\d+)$", r"scaffold \1", s)          # no snake_case in figure text
    if tag == "egra" and s.isdigit():
        s = f"chromosome {s}"
    return s


def orient(rows: list[dict]) -> None:
    """reverse a row when its shared anchors run against the reference row (else against the row above)"""
    ref = next((r for r in rows if r["evidence"] == "reference"), rows[0])
    ref["reversed"] = False

    def concord(a, b):
        pa = dict(zip(a["anchors"].orthogroup, (a["anchors"].start + a["anchors"].end) / 2))
        pb = dict(zip(b["anchors"].orthogroup, (b["anchors"].start + b["anchors"].end) / 2))
        sh = [o for o in pa if o in pb]
        if len(sh) < 2:
            return None
        c = sum(1 if (pa[x] - pa[y]) * (pb[x] - pb[y]) > 0 else -1 for x, y in itertools.combinations(sh, 2))
        return c
    done = [ref]
    for r in rows:
        if r is ref:
            continue
        c = concord(r, ref)
        base = ref
        if c is None:
            prev = [d for d in done if d is not r]
            for d in reversed(prev):
                c = concord(r, d)
                if c is not None:
                    base = d
                    break
        r["reversed"] = bool(c is not None and ((c < 0) != base["reversed"]))
        r["oriented_by"] = base["tag"] if c is not None else "none (fewer than two shared anchors)"
        done.append(r)


def main():
    fs.use()
    groups = figio.load("synteny_groups")
    arrays = figio.load("synteny_arrays")
    anchors = figio.load("synteny_anchors")
    figg = figio.load("array_synteny")
    figh = figio.load("positional_absence_tracks")
    summ = figio.load("positional_absence_summary")
    loci = figio.load("family_loci_membership")
    loci = loci[loci.in_union.astype(bool)]
    figg_rows = figg.drop_duplicates(["panel", "row"])

    out = []
    for panel_groups, mode in PANELS:
        sg = panel_groups[0] if len(panel_groups) == 1 else f"{panel_groups[0]}–{panel_groups[-1]}"
        gg = groups[groups.synteny_group.isin(panel_groups)].copy()
        gg["_r"] = gg.evidence_strength.map(EVIDENCE_RANK)
        g = gg.sort_values("_r").groupby("tag").agg(
            evidence_strength=("evidence_strength", "first"),
            array_ids=("array_ids", lambda v: ";".join(v.astype(str))),
            max_shared_anchors_with_ref_array=("max_shared_anchors_with_ref_array", "max"))
        cand, left_out = [], []
        if mode == "positional":
            tsol = [t for t in ORDER if t.startswith("tsol") and t in g.index
                    and g.loc[t, "evidence_strength"] in POSITIONAL]
        else:
            tsol = [t for t in ORDER if t.startswith("tsol") and t in g.index]
        tsol_best = min(tsol, key=lambda t: (EVIDENCE_RANK[g.loc[t, "evidence_strength"]],
                                              -g.loc[t, "max_shared_anchors_with_ref_array"])) if tsol else None
        for tag in ORDER:
            if tag == "hmic" and mode == "positional":
                cand.append(dict(tag=tag, kind="outgroup interval"))
                continue
            if tag in g.index:
                ev = g.loc[tag, "evidence_strength"]
                if mode == "positional" and ev not in POSITIONAL:
                    left_out.append((tag, f"evidence class '{ev}': no positional evidence"))
                    continue
                if tag.startswith("tsol") and tag != tsol_best:
                    left_out.append((tag, f"T. solium drawn by {fs.ASSEMBLY[tsol_best].label}"))
                    continue
                cand.append(dict(tag=tag, kind="array", evidence=ev))
            elif tag in ECHINO and mode == "positional":
                cand.append(dict(tag=tag, kind="interval"))
        # module 10's figure G panel of this group (interval rows; in 'carrying' panels they are named, not drawn)
        all_arrays = set(a for v in g.array_ids for a in str(v).split(";") if a)
        panel = None
        for p, d in figg_rows.groupby("panel"):
            ks = d[d.row_kind.astype(str).str.startswith("array")].row_kind.astype(str)
            if any(a in k for k in ks for a in all_arrays):
                panel = p
        if mode == "carrying" and panel is not None:
            for r in figg_rows[(figg_rows.panel == panel)
                               & figg_rows.row_kind.astype(str).str.startswith("interval")].itertuples():
                left_out.append((r.tag, f"no array of the group: module 10 placed an anchor interval "
                                        f"({str(r.row_kind).replace('interval (', '').rstrip(')')})"))
        keep = []
        for c in cand:
            if c["kind"] == "interval":
                if panel is None:
                    continue
                d = figg_rows[(figg_rows.panel == panel) & (figg_rows.tag == c["tag"])
                              & figg_rows.row_kind.astype(str).str.startswith("interval (bracketed")]
                if not len(d):
                    left_out.append((c["tag"], "no array row and no bracketed interval"))
                    continue
                c["figg"] = d.iloc[0]
            keep.append(c)
        for t in DROP_FIRST:
            if len(keep) > MAX_ROWS and any(c["tag"] == t for c in keep):
                keep = [c for c in keep if c["tag"] != t]
                left_out.append((t, "more than six rows qualify; sister species T. saginata is drawn"))
        if len(keep) > MAX_ROWS:
            raise SystemExit(f"{sg}: {len(keep)} rows qualify; the rule leaves at most {MAX_ROWS}")

        rows = []
        for c in keep:
            tag = c["tag"]
            if c["kind"] == "array":
                ids = [a for a in str(g.loc[tag, "array_ids"]).split(";") if a]
                arr = arrays[arrays.array_id.isin(ids)]
                proj = arr[~arr.placement.astype(str).str.contains("via_tsol_isolate_orthogroup")]
                arr = proj if len(proj) else arr
                main_a = arr.sort_values(["n_loci", "n_anchors"], ascending=False).iloc[0]
                near = arr[(arr.contig == main_a.contig) & (arr.start <= main_a.end + NEAR)
                           & (arr.end >= main_a.start - NEAR)]
                s0, e0 = int(near.start.min()), int(near.end.max())
                an = anchors[anchors.array_id.isin(near.array_id) & (anchors.contig == main_a.contig)]
                a6 = an[an["rank"] <= RANK]
                lo = min([s0 - PAD] + list(a6.start))
                hi = max([e0 + PAD] + list(a6.end))
                w0, w1 = max(1, max(lo, s0 - MAX_PAD)), min(hi, e0 + MAX_PAD, int(main_a.contig_len))
                an = an[(an.start >= w0) & (an.end <= w1)].drop_duplicates("gene")
                rows.append(dict(tag=tag, kind="array", contig=main_a.contig, w0=w0, w1=w1, evidence=c["evidence"],
                                 shared=int(g.loc[tag, "max_shared_anchors_with_ref_array"]),
                                 arrays=";".join(near.array_id),
                                 anchors=pd.DataFrame(dict(id=an.gene, orthogroup=an.orthogroup, start=an.start,
                                                           end=an.end))))
            elif c["kind"] == "interval":
                r = c["figg"]
                d = figg[(figg.panel == r.panel) & (figg.row == r.row) & (figg.feature == "anchor_gene")]
                n = re.search(r"(\d+) anchors", str(r.row_kind))
                rows.append(dict(tag=tag, kind="interval", contig=str(r.contig), w0=int(r.win_start),
                                 w1=int(r.win_end), evidence="bracketed interval",
                                 shared=int(n.group(1)) if n else 0, arrays="",
                                 anchors=pd.DataFrame(dict(id=d.id, orthogroup=d.id, start=d.start, end=d.end))))
            else:
                h = figh[(figh.panel == sg) & (figh.track == "hmic")]
                sm = summ[(summ.group == sg) & (summ.target == "hmic") & (summ.row_kind == "requested")].iloc[0]
                a = h[h.feature == "anchor"].drop_duplicates("id")
                iv = h[h.feature == "interval"].iloc[0]
                # the same window rule around the interval (Fig 2D's window reaches further)
                a6 = a[a["rank"] <= RANK]
                s0, e0 = int(iv.start), int(iv.end)
                w0 = max(1, max(min([s0 - PAD] + list(a6.start)), s0 - MAX_PAD))
                w1 = min(max([e0 + PAD] + list(a6.end)), e0 + MAX_PAD)
                a = a[(a.start >= w0) & (a.end <= w1)]
                rows.append(dict(tag=tag, kind="outgroup interval", contig=str(iv.contig), w0=w0,
                                 w1=w1, evidence="bracketed interval",
                                 shared=int(sm.n_anchors_left) + int(sm.n_anchors_right), arrays="",
                                 anchors=pd.DataFrame(dict(id=a.id, orthogroup=a.orthogroup, start=a.start, end=a.end)),
                                 interval=(int(iv.start), int(iv.end), float(sm.interval_len)),
                                 genes=h[h.feature == "interval_gene"], n_candidates=int(sm.n_candidates),
                                 n_genes=int(sm.n_genes_overlapping)))
        orient(rows)
        for k, r in enumerate(rows):
            base = dict(panel=sg, groups=";".join(panel_groups), row_rule=mode, row=k, tag=r["tag"], species=fs.species_entry(r["tag"]).full,
                        assembly=fs.ASSEMBLY[r["tag"]].label if r["tag"] in fs.ASSEMBLY else "",
                        row_kind=r["kind"], contig=r["contig"], sequence=display_sequence(r["contig"], r["tag"]),
                        win_start=r["w0"], win_end=r["w1"], window_kb=round((r["w1"] - r["w0"] + 1) / 1e3, 1),
                        reversed=r["reversed"], oriented_by=r.get("oriented_by", "reference row"),
                        evidence=r["evidence"], shared_anchors=r["shared"], arrays=r["arrays"])
            out.append(dict(base, feature="row"))
            for a in r["anchors"].itertuples():
                out.append(dict(base, feature="anchor gene", id=a.id, orthogroup=a.orthogroup, start=int(a.start),
                                end=int(a.end)))
            lc = loci[(loci.tag == r["tag"]) & (loci.contig == r["contig"]) & (loci.end >= r["w0"])
                      & (loci.start <= r["w1"])]
            for lr in lc.itertuples():
                if bool(lr.in_OAF):
                    call = lr.named_type_call if isinstance(lr.named_type_call, str) else "divergent_unnamed"
                    fam = fs.family_of(call)
                    gen = fs.species_entry(r["tag"]).full.split()[0]
                    if fam.key == "eg95" and gen != "Echinococcus" or fam.key == "oncb" and gen != "Hydatigera":
                        fam = fs.FAMILY["oaf"]                           # genus rule (CONTRIBUTING 6.5)
                    if bool(lr.in_oncA_like):
                        fam = fs.FAMILY["mixed"]
                else:
                    call, fam = "oncA-like", fs.FAMILY["onca"]
                out.append(dict(base, feature="family locus", id=lr.locus, start=int(lr.start), end=int(lr.end),
                                named_type_call=call, family=fam.key, family_label=fam.label,
                                freeze_id=lr.freeze_id))
            if r["kind"] == "outgroup interval":
                a, b, L = r["interval"]
                out.append(dict(base, feature="bracketed interval", start=a, end=b, interval_len_bp=L,
                                n_candidates=r["n_candidates"], n_genes=r["n_genes"]))
                for gr in r["genes"].itertuples():
                    out.append(dict(base, feature="gene in the interval", id=gr.id, start=int(gr.start),
                                    end=int(gr.end)))
        for tag, why in left_out:
            out.append(dict(panel=sg, groups=";".join(panel_groups), row_rule=mode, tag=tag,
                            species=fs.species_entry(tag).full,
                            assembly=fs.ASSEMBLY[tag].label if tag in fs.ASSEMBLY else "",
                            feature="row not drawn", reason=why,
                            evidence=g.loc[tag, "evidence_strength"] if tag in g.index else ""))
    df = pd.DataFrame(out)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT, sep="\t", index=False)
    print(df[df.feature == "row"][["panel", "row", "tag", "row_kind", "sequence", "window_kb", "reversed",
                                   "evidence", "shared_anchors"]].to_string())
    print(df[df.feature == "row not drawn"][["panel", "tag", "reason"]].to_string())


if __name__ == "__main__":
    try:
        main()
    except figio.PendingInput as e:
        print(f"PENDING figS6_synteny_rows: {e.name}: {e.reason}")
        sys.exit(3)
