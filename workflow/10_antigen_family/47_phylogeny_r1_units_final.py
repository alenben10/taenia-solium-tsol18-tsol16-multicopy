#!/usr/bin/env python3
"""Input of 40_phylogeny_r1.py for the FINAL (frozen, round-1) membership (A1: docs/r1_membership.md).

Ingroup = OAF units (unit_class OAF of 22_classify_units.py, data/antigen_family/r1/classify/):
  * proteomes tsag, tasi, tmul, htae, emul, egra (<tag>.units.tsv/.faa);
  * T. solium: genome loci of the WBPS assembly (loci_tsol_wbps.units.*); loci of tsol_mex / tsol_hua / tsol_pun
    are also given - 40_phylogeny_r1.py keeps them only if neither their isolate orthogroup
    (variation/orthogroups.tsv) nor a >= 98 % identical unit links them to a WBPS unit (flag tsol_non_primary_only);
  * published named sequences (reference units of r1/reference/reference_units.faa: To18, T. pisiformis 18 kDa,
    To16, To45W/45W-4/-6/-5/7 where present, EG95, EM95, TSA-18, TSA-9, oncB, TSOL18, TSOL16A, TSOL16B, TSO45-1A,
    TSO45-4B, Tso31a);
  * OAF units of multi-domain proteins (architecture OAF_plus_generic_FnIII / OAF_plus_oncA...) are INCLUDED and
    flagged (meta column architecture; tip flag via 40).
  Units with unit_coverage < --min-cov (0.7) are excluded and counted (excluded_units.tsv).
Context: oncA-like units (both subclasses, coverage >= 0.7) of the same proteomes + WBPS loci (thinned in 40 at
  --context-thin-id), and 19 generic FnIII units: the 12 human receptor-type units nearest to oncA
  (generic_subtype receptor_type_oncA_related: PTPRD, PTPRS, PTPRF, DCC, INSR, IGF1R, ...), the OAF bottleneck unit
  COL14A1 Q05707/536-621, the human unit with the highest OAF score (PTPRH-like HGNC:9672), FN1 (2 units), TNC (1),
  TTN (2).
Named type of every OAF unit = A1's named_type_call (results/antigen_family/oaf_unit_named_types.tsv: phmmer >= 82
  bits to a cDNA prototype unit, 10-bit margin; d1/d2 merged into 45W / Tso31; divergent_unnamed -> OAF_divergent);
  published sequences carry their own prototype type.
Outputs (data/antigen_family/phylogeny_r1/input_final/): units.faa, units_meta.tsv (schema of 40 + architecture,
  family_class, unit_coverage, unit_subclass, named_type_call, nearest_named_type_bits), reference_clades.tsv,
  excluded_units.tsv.
Run: nice -n 10 python3 -I workflow/10_antigen_family/47_phylogeny_r1_units_final.py
"""
import argparse, collections, importlib.util as _u, re
from pathlib import Path
import pandas as pd

_s = _u.spec_from_file_location("r1lib", Path(__file__).with_name("49_r1_lib.py"))
L = _u.module_from_spec(_s); _s.loader.exec_module(L)
_s2 = _u.spec_from_file_location("p40", Path(__file__).with_name("40_phylogeny_r1.py"))
P40 = _u.module_from_spec(_s2); _s2.loader.exec_module(P40)
C = L.AF / "r1/classify"
REF = L.AF / "r1/reference"
OUT = L.AF / "phylogeny_r1/input_final"
PROT = ["tsag", "tasi", "tmul", "htae", "emul", "egra"]
PUB = {"O01361": ("tovi", "To18"), "M4QSH9": ("tpis", "T. pisiformis 18 kDa"), "Q868Z5": ("tovi", "To16"),
       "P19617": ("tovi", "To45W"), "Q94808": ("tovi", "45W-6"), "Q94809": ("tovi", "45W-4"), "Q94810": ("tovi", "45W-5/7"),
       "Q24797": ("egra", "EG95"), "Q8MLX6": ("emul", "EM95"), "O76992": ("tsag", "TSA-18"), "O76993": ("tsag", "TSA-9"),
       "P22081": ("htae", "oncB"), "O96346": ("tsol", "TSOL18"), "Q867R3": ("tsol", "TSOL16A"),
       "AY147842.1_cds1": ("tsol", "TSOL16B"), "Q9BH49": ("tsol", "TSO45-1A"), "Q9BKD7": ("tsol", "TSO45-4B"),
       "AF267124.1_cds1": ("tsol", "TSO45-4 (AF267124 CDS)"), "Q08EV8": ("tsol", "Tso31a")}
GENERIC_EXTRA = ["hsap|HGNC:2191|Q05707/536-621", "hsap|HGNC:3778|P02751/1450-1534", "hsap|HGNC:3778|P02751/1995-2079",
                 "hsap|HGNC:12403|Q8WZ42/14018-14106", "hsap|HGNC:12403|Q8WZ42/20118-20211"]
PUBTYPE = {"To18": "18K", "T. pisiformis 18 kDa": "18K", "TSA-18": "18K", "TSOL18": "18K", "To16": "16K",
           "TSOL16A": "16K", "TSOL16B": "16K", "To45W": "45W/Tso31", "45W-6": "45W/Tso31", "45W-4": "45W/Tso31",
           "45W-5/7": "45W/Tso31", "TSA-9": "45W/Tso31", "TSO45-1A": "45W/Tso31", "TSO45-4B": "45W/Tso31", "TSO45-4 (AF267124 CDS)": "45W/Tso31",
           "Tso31a": "45W/Tso31", "EG95": "EG95", "EM95": "EG95", "oncB": "oncB"}
REF_CLADES = [
    ("18K", "18K;OAF_divergent", "units with named_type_call 18K", "NA"),
    ("16K", "16K;OAF_divergent", "units with named_type_call 16K", "NA"),
    ("45W_Tso31", "45W;Tso31;OAF_divergent", "units named 45W or Tso31 (two-domain type)", "NA"),
    ("45W_Tso31_d1", "45W;Tso31;OAF_divergent", "first OAF unit of two-OAF-unit proteins named 45W/Tso31", "45W_Tso31_d2"),
    ("45W_Tso31_d2", "45W;Tso31;OAF_divergent", "second OAF unit of two-OAF-unit proteins named 45W/Tso31", "45W_Tso31_d1"),
    ("Tso31", "Tso31;45W;OAF_divergent", "units with named_type_call Tso31_d1/d2", "NA"),
    ("EG95_type_r0", "EG95;OAF_divergent", "genes/loci of the round-0 26-unit 'EG95-type' clade", "NA"),
    ("EG95_vaccine_genes", "EG95;OAF_divergent", "EG95/EM95 vaccine genes: round-0 5-tip clade (EG95_1/4/5/6, EmuJ_000368610/620, EmuJ_000328500) + EG95/EM95 cDNA", "NA"),
    ("oncB", "oncB;OAF_divergent", "named oncB + genes of the round-0 oncB clade", "NA"),
    ("OAF_all", "18K;16K;45W;Tso31;EG95;oncB;OAF_divergent", "all OAF (ingroup) units vs oncA-like and generic context", "NA"),
    ("oncA_N+oncA_C", "oncA_N+oncA_C", "oncA-like context units, subclass N/C", "NA"),
    ("oncA_M", "oncA_M", "oncA-like context units, subclass M", "NA"),
    ("Tsol_only_partial_r0", "OAF_divergent", "round-0 T. solium-only clade of partial models", "NA"),
]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--min-cov", type=float, default=0.7)
    a = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    refu = pd.read_csv(REF / "reference_units.tsv", sep="\t", keep_default_na=False)
    refseq = L.fasta(REF / "reference_units.faa")
    named = refu[(refu.ref_class == "OAF") & (refu.named_type != "NA")]
    proto = {r.ref_unit: r.named_type for r in named.itertuples()}
    # round-0 clade memberships (gene / locus level)
    tl = pd.read_csv(L.RES / "phylogeny_tip_loci.tsv", sep="\t", keep_default_na=False)
    # unit level: round-0 unit "<Sp>|<gene>[_dN]" -> (gene id as used here, domain N or 0) -> clades
    SPX = {"Tsag": "tsag", "Tasi": "tasi", "Tmul": "tmul", "Htae": "htae", "Emul": "emul", "Egra": "egra"}
    r0 = collections.defaultdict(set); r0u = collections.defaultdict(list)
    for r in tl.itertuples():
        if r.r0_reference_clades == "NA":
            continue
        labs = {re.sub(r"\(.*", "", x) for x in r.r0_reference_clades.split(";")}
        for g in r.gene_or_locus_ids.split(";"):
            r0[g] |= labs
        for u in r.unit_ids.split(";"):
            m = re.match(r"(\w+)\|(.+?)(?:_d(\d+))?$", u)
            if not m:
                continue
            pre, rest, dn = m.group(1), m.group(2), int(m.group(3) or 0)
            if pre == "Tsol":
                mm = re.match(r"(wbps|mex|hua|pun)_(L\d+)", rest)
                g = f"tsol_{mm.group(1)}:{mm.group(2)}"
            elif pre in SPX:
                g = f"{SPX[pre]}|{rest}"
            else:
                continue
            r0u[g].append((labs, dn))
    og = pd.read_csv(L.AF / "variation/orthogroups.tsv", sep="\t"); og_of = dict(zip(og.locus, og.orthogroup))
    fam = pd.read_csv(L.RES / "family_union_genes.tsv", sep="\t", keep_default_na=False).set_index("protein")
    locm = pd.read_csv(L.RES / "locus_membership_r1.tsv", sep="\t", keep_default_na=False).set_index("locus")
    seqs, rows, excl = {}, [], []
    # T. solium loci: architecture of the overlapping annotated WBPS / GenBank gene (proteome classification), so that
    # OAF units of multi-domain T. solium proteins (e.g. TsM_000955400, TsM_001066600) are flagged even when the
    # genome locus covers only the OAF part
    garch = {}
    for t, gtag in [("tsol_wbps", "tsol_wbps")]:   # WBPS = the primary T. solium assembly
        gg = L.genes(t)
        ff = fam[fam.tag == gtag].reset_index()
        ga = dict(zip(ff.gene_id, ff.architecture))
        ll = L.loci_table(); ll = ll[ll.tag == t]
        for gid, los in L.overlap_map(gg, ll).items():
            if gid in ga:
                for lo in los:
                    garch[lo] = f"{ga[gid]}({gid})"

    def add(uid, seq, **m):
        seqs[uid] = seq.replace("*", "")
        rows.append(dict(unit_id=uid, **m))

    def units_of(prefix, kind):
        u = pd.read_csv(C / f"{prefix}.units.tsv", sep="\t", keep_default_na=False)
        fa = L.fasta(C / f"{prefix}.units.faa")
        return u, fa

    def unit_rows(u, fa, tag, species, assembly, kind):
        for prot, d in u.groupby("protein", sort=False):
            d = d.sort_values("unit_start")
            oaf = d[d.unit_class == "OAF"]
            for cls, role in [("OAF", "ingroup"), ("oncA_like", "context_oncA")]:
                dd = d[d.unit_class == cls]
                for k, r in enumerate(dd.itertuples(), 1):
                    cov = float(r.unit_coverage) if r.unit_coverage not in ("NA", "") else 0.0
                    if kind == "locus":
                        gene = prot; lm = locm.loc[prot] if prot in locm.index else None
                        arch = lm.architecture if lm is not None else "NA"; fcl = lm.family_class if lm is not None else "NA"
                        if prot in garch and not garch[prot].startswith(("OAF_only(", "oncA_only(")):
                            arch = f"{arch}|gene:{garch[prot]}"
                    else:
                        gene = "|".join(prot.split("|")[:2])
                        fr = fam.loc[prot] if prot in fam.index else None
                        arch = fr.architecture if fr is not None else "NA"; fcl = fr.family_class if fr is not None else "NA"
                    if cov < a.min_cov:
                        excl.append(dict(unit_id=r.unit_id, gene_id=gene, tag=tag, unit_class=cls, unit_coverage=cov, reason=f"coverage<{a.min_cov}"))
                        continue
                    name = P40.safe(f"{species.capitalize()}__{gene.split('|')[-1].replace(':', '_')}_{r.unit_start}-{r.unit_end}")
                    add(name, fa[r.unit_id], gene_id=gene, species=species, assembly=assembly,
                        **{"class": cls}, unit_subclass=r.unit_subclass, family_class=fcl, architecture=arch,
                        unit_coverage=cov, domain_index=k if len(dd) > 1 else 0, n_domains=len(dd), role=role,
                        same_locus_group=og_of.get(gene, "NA") if kind == "locus" else "NA", label="NA",
                        source_unit=r.unit_id)

    for t in PROT:
        u, fa = units_of(t, "prot"); unit_rows(u, fa, t, t, t, "prot")
    for t in L.TSOL:
        u, fa = units_of(f"loci_{t}", "locus"); unit_rows(u, fa, t, "tsol", t, "locus")
    # published
    for ru in refu[refu.tag.isin(["ref_uniprot", "ref_genbank"])].itertuples():
        acc = ru.ref_unit.split("|")[1]
        if acc not in PUB or ru.ref_class != "OAF":
            continue
        sp, lab = PUB[acc]
        n_in = (refu.ref_unit.str.split("|").str[1] == acc) & (refu.ref_class == "OAF")
        idx = sorted(refu[n_in].ref_unit, key=lambda x: int(x.split("/")[1].split("-")[0]))
        k = idx.index(ru.ref_unit) + 1
        name = P40.safe(f"PUB_{lab}_{acc}" + (f"_d{k}" if len(idx) > 1 else ""))
        add(name, refseq[ru.ref_unit], gene_id=f"published|{acc}", species=sp, assembly="published",
            **{"class": "OAF"}, unit_subclass="OAF", family_class="published", architecture="published",
            unit_coverage=1.0, domain_index=k if len(idx) > 1 else 0, n_domains=len(idx), role="ingroup",
            same_locus_group="NA", label=lab + (f" d{k}" if len(idx) > 1 else ""), source_unit=ru.ref_unit)
    # generic context
    hu = pd.read_csv(C / "hsap.units.tsv", sep="\t", keep_default_na=False); hfa = L.fasta(C / "hsap.units.faa")
    gsel = list(hu[hu.generic_subtype == "receptor_type_oncA_related"].unit_id)
    top_oaf = hu[hu.unit_class == "generic_FnIII"].sort_values("class_OAF_bits", ascending=False).unit_id
    gsel += [x for x in top_oaf if "HGNC:9672" in x][:1]
    tnc = [x for x in hu.unit_id if "HGNC:5318" in x][:1]
    gsel += tnc
    gm = pd.read_csv(L.ROOT / "data/proteomes/hsap.gene_map.tsv", sep="\t", keep_default_na=False)
    for uid in gsel + GENERIC_EXTRA:
        s = hfa.get(uid) or refseq.get(uid)
        if s is None:
            print("missing generic unit", uid); continue
        hg = uid.split("|")[1]
        add(P40.safe("GEN_hsap_" + hg.replace(":", "") + "_" + uid.split("/")[1]), s, gene_id=uid.split("/")[0],
            species="hsap", assembly="hsap", **{"class": "generic_FnIII"}, unit_subclass="generic", family_class="generic_FnIII",
            architecture="NA", unit_coverage=1.0, domain_index=0, n_domains=1, role="context_generic", same_locus_group="NA",
            label="generic " + hg + " " + uid.split("|")[2], source_unit=uid)
    meta = pd.DataFrame(rows)
    # named type = A1's named_type_call (results/antigen_family/oaf_unit_named_types.tsv; phmmer >= 82 bits to a
    # cDNA prototype unit with a 10-bit margin); published units carry their own prototype type (PUBTYPE)
    nt_tab = pd.read_csv(L.RES / "oaf_unit_named_types.tsv", sep="\t", keep_default_na=False).set_index("unit_id")
    def call(r):
        if r["class"] == "oncA_like":
            return "NA", "NA", "oncA_" + r["unit_subclass"].replace("oncA_", "")
        if r["class"] == "generic_FnIII":
            return "NA", "NA", "generic"
        if r["assembly"] == "published":
            t = PUBTYPE.get(r["label"].split(" d")[0], "OAF_divergent")
            if t == "45W/Tso31":
                t = "Tso31" if r["label"].startswith("Tso31") else "45W"
            return t, "prototype", t
        if r["source_unit"] in nt_tab.index:
            x = nt_tab.loc[r["source_unit"]]
            return x.named_type_call, x.nearest_named_type_bits, L.named_type_of_call(x.named_type_call)
        return "NA", "NA", "OAF_divergent"
    cc = meta.apply(call, axis=1, result_type="expand")
    meta["named_type_call"], meta["nearest_named_type_bits"], meta["named_type"] = cc[0], cc[1], cc[2]
    # reference tags
    tags = []
    for r in meta.itertuples():
        t = []
        g = r.gene_id
        cl = set().union(*[l for l, dn in r0u.get(g, []) if dn == 0 or dn == r.domain_index]) if r0u.get(g) else set()
        nt = r.named_type
        if r.role == "ingroup":
            t.append("OAF_all")
        if nt in ("18K", "16K"):
            t.append(nt)
        if nt in ("45W", "Tso31"):
            t.append("45W_Tso31")
            if r.n_domains == 2 and r.domain_index in (1, 2):
                t.append(f"45W_Tso31_d{r.domain_index}")
        if nt == "Tso31":
            t.append("Tso31")
        if "EG95_type_r0" in cl:
            t.append("EG95_type_r0")
        if "EG95_sensu_stricto" in cl or r.label in ("EG95", "EM95"):
            t.append("EG95_vaccine_genes")
        if nt == "oncB" or "oncB" in cl:
            t.append("oncB")
        if "Tsol_only_partial" in cl:
            t.append("Tsol_only_partial_r0")
        if r.role == "context_oncA":
            t.append(r.unit_subclass)
        tags.append(";".join(t) or "NA")
    meta["ref_tags"] = tags
    meta["r0_clades"] = meta.gene_id.map(lambda g: ";".join(sorted(r0.get(g, []))) or "NA")
    L.write_fasta({k: seqs[k] for k in meta.unit_id}, OUT / "units.faa")
    meta.to_csv(OUT / "units_meta.tsv", sep="\t", index=False, na_rep="NA")
    pd.DataFrame(excl).to_csv(OUT / "excluded_units.tsv", sep="\t", index=False)
    pd.DataFrame(REF_CLADES, columns=["clade", "allowed_types", "definition", "exclude_tags"]).to_csv(
        OUT / "reference_clades.tsv", sep="\t", index=False)
    print(meta.groupby(["role", "species"]).size().to_string())
    print("excluded (truncated):", pd.DataFrame(excl).groupby(["tag", "unit_class"]).size().to_dict() if excl else 0)
    print(meta[meta.role == "ingroup"].named_type.value_counts().to_dict())
    print({t: sum(t in x.split(";") for x in meta.ref_tags) for t, *_ in REF_CLADES})


if __name__ == "__main__":
    main()
