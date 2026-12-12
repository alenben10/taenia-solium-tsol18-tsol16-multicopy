#!/usr/bin/env python3
"""Compile the round-0 deliverable tables (genome loci, isolate variation, curated T. solium models).

Writes into --outdir (default results/antigen_family/):
  family_loci.tsv             every round-0 core / core_fragment locus of 06_call_loci.py in every genome (+ ORF-only
                              fragments): the 954 rows and 55 ROUND-0 COLUMNS only.  Shared file: 28_locus_tables_r1.py
                              adds the 9 *_r1 / in_final_* columns of the final rule in place, so 28 MUST be re-run
                              after every run of this script (a re-run here drops the r1 columns until 28 has run).
  isolate_variation.tsv       per orthogroup x comparison (assemblies; published GenBank sequences)
  isolate_variants_detail.tsv every nucleotide difference inside reference CDS
  tsol_curated.gff3 / .cds.fna / .faa  (copied from data/antigen_family/curation)
Intermediate FASTA for the published-CDS blastn go to --workdir (default data/antigen_family/variation/).

NOT written any more (round 1): family_copy_number.tsv -- produced by 28_locus_tables_r1.py from the final rule
(the round-0 version is in data/antigen_family/round0_snapshot/results_antigen_family/).

Membership: this script does NOT use the round-1 member tables.  The column existing_model_in_proteome_family
(non-T. solium miniprot loci) refers to the ROUND-0 candidate list of 04b_family_members.py
(data/antigen_family/search/round0_rule/proteome_candidates_round0.tsv), as in round 0; the final class of every
locus is in the *_r1 columns added by 28 and in locus_membership_r1.tsv.

Run: nice -n 10 python3 -I workflow/10_antigen_family/15_compile_tables.py [--outdir DIR] [--workdir DIR]
     (1 thread, < 1 min; then run 28_locus_tables_r1.py)
"""
import argparse, collections, gzip, re, shutil, subprocess
from pathlib import Path
import pandas as pd
from Bio.Seq import Seq

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "results/antigen_family"; D = ROOT / "data/antigen_family"
CAND_R0 = D / "search/round0_rule/proteome_candidates_round0.tsv"   # written by 04b_family_members.py
SPECIES = {"tsol_wbps": "Taenia solium", "tsol_mex": "Taenia solium", "tsol_hua": "Taenia solium", "tsol_pun": "Taenia solium",
           "tsag": "Taenia saginata", "tasi": "Taenia asiatica", "tmul": "Taenia multiceps", "htae": "Hydatigera taeniaeformis",
           "emul": "Echinococcus multilocularis", "egra": "Echinococcus granulosus", "hmic": "Hymenolepis microstoma",
           "mcor": "Mesocestoides corti", "ssol": "Schistocephalus solidus"}
ASSEMBLY = {"tsol_wbps": "WBPS19 PRJNA170813 (TsM, Mexico)", "tsol_mex": "GCA_001870725.1 (TsM, Mexico)",
            "tsol_hua": "GCA_002082475.1 (Huancayo, Peru)", "tsol_pun": "GCA_002221735.1 (pooled 2 Peruvian worms)",
            "tsag": "WBPS19 PRJNA71493", "tasi": "WBPS19 PRJNA299871", "tmul": "WBPS19 PRJNA307624", "htae": "WBPS19 PRJEB534",
            "emul": "WBPS19 PRJEB122", "egra": "WBPS19 PRJNA754835", "hmic": "WBPS19 PRJEB124", "mcor": "WBPS19 PRJEB510",
            "ssol": "WBPS19 PRJEB527"}
GFF = {"tsag": "taenia_saginata.PRJNA71493", "tasi": "taenia_asiatica.PRJNA299871", "tmul": "taenia_multiceps.PRJNA307624",
       "htae": "hydatigera_taeniaeformis.PRJEB534", "emul": "echinococcus_multilocularis.PRJEB122",
       "egra": "echinococcus_granulosus.PRJNA754835", "hmic": "hymenolepis_microstoma.PRJEB124", "mcor": "mesocestoides_corti.PRJEB510"}
PROT_TAG = {"tsol_wbps": "tsol_wbps", "tsol_mex": "tsol_gb", "tsag": "tsag", "tasi": "tasi", "tmul": "tmul", "htae": "htae",
            "emul": "emul", "egra": "egra", "hmic": "hmic", "mcor": "mcor"}


def sh(c, **k):
    return subprocess.run(c, shell=True, check=True, executable="/bin/bash", **k)


def fasta(p):
    d, n = {}, None
    for l in open(p):
        l = l.rstrip()
        if l.startswith(">"):
            n = l[1:].split()[0]; d[n] = []
        elif n:
            d[n].append(l)
    return {k: "".join(v) for k, v in d.items()}


def ann_index(tag):
    f = ROOT / f"data/annotation/raw/wbps/{GFF[tag]}/{GFF[tag]}.WBPS19.annotations.gff3.gz"
    idx = collections.defaultdict(list)
    g = collections.defaultdict(list)
    with gzip.open(f, "rt") as fh:
        for l in fh:
            x = l.rstrip("\n").split("\t")
            if len(x) < 9 or x[2] != "CDS":
                continue
            m = re.search(r"Parent=transcript:([^;]+)", x[8]) or re.search(r"Parent=([^;]+)", x[8])
            g[(x[0], x[6], m.group(1))].append((int(x[3]), int(x[4])))
    for (c, s, t), v in g.items():
        idx[(c, s)].append((t, sorted(v)))
    return idx


def main():
    ap = argparse.ArgumentParser(description="round-0 deliverable tables (family_loci round-0 columns, isolate variation)")
    ap.add_argument("--outdir", type=Path, default=RES, help="output directory (default results/antigen_family)")
    ap.add_argument("--workdir", type=Path, default=D / "variation", help="directory for the blastn intermediate FASTA")
    a = ap.parse_args()
    out_dir, work = a.outdir, a.workdir
    out_dir.mkdir(parents=True, exist_ok=True); work.mkdir(parents=True, exist_ok=True)
    L = pd.read_csv(D / "loci/all_loci.tsv", sep="\t")
    L = L[L["class"].isin(["core", "core_fragment"])].copy()
    feats = pd.concat([pd.read_csv(D / "loci/core_loci_nontsol.features.tsv", sep="\t"),
                       pd.read_csv(D / "curation/tsol_protein_features.tsv", sep="\t")]).set_index("id")
    prot = fasta(D / "loci/locus_proteins.faa"); prot.update(fasta(D / "curation/tsol_curated.faa"))
    cur = pd.read_csv(D / "curation/tsol_models.tsv", sep="\t").set_index("locus")
    if not CAND_R0.exists():
        raise SystemExit(f"missing {CAND_R0}: run 04b_family_members.py first")
    mem = pd.read_csv(CAND_R0, sep="\t", index_col=0)   # ROUND-0 candidates (not the round-1 member table)
    rs = RES / "rnaseq_locus_support.tsv"   # written by 13_rnaseq_support.py into results/ (input, not --outdir)
    rna = pd.read_csv(rs, sep="\t") if rs.exists() else pd.DataFrame(columns=["locus", "library"])
    og = pd.read_csv(D / "variation/orthogroups.tsv", sep="\t").set_index("locus")
    rows = []
    for tag in SPECIES:
        sub = L[L.tag == tag]
        idx = ann_index(tag) if tag in GFF else None
        memtag = set(mem[mem.tag == PROT_TAG.get(tag, "")].gene_id) if tag in PROT_TAG else set()
        for r in sub.itertuples():
            row = dict(species=SPECIES[tag], assembly_tag=tag, assembly=ASSEMBLY[tag], locus=r.locus, source=r.source,
                       contig=r.contig, contig_len=r.contig_len, start=r.start, end=r.end, strand=r.strand,
                       subfamily_bestseed=r.subfamily, best_core_seed=r.best_core_hit.split("|")[-1] if isinstance(r.best_core_hit, str) else "",
                       best_core_bits=r.best_core_bits, core_minus_background_bits=r.core_minus_background_bits,
                       n_exons=r.n_exons, exons=r.exons, model_query=r.best_query, query_coverage=r.qcov,
                       identity_to_query=r.identity, frameshifts=r.frameshift, stop_codons_in_alignment=r.stopcodon,
                       contig_edge=r.contig_edge)
            if tag in cur.index.map(lambda s: s.split(":")[0]).unique() and r.locus in cur.index:
                c = cur.loc[r.locus]
                row.update(start=c.start, end=c.end, n_exons=c.n_exons, exons=c.exons, model_query=c.model_query,
                           model_basis=c.model_basis, completeness=c.completeness, model_tier=c.model_tier,
                           pseudogene_flag=c.pseudogene_evidence, intron_sites=c.intron_sites,
                           existing_model=c.existing_model if isinstance(c.existing_model, str) else "",
                           existing_model_class=c.existing_model_class,
                           existing_model_class_assessable=(c.model_tier != "partial_or_unresolved"),
                           orthogroup=og.loc[r.locus, "orthogroup"] if r.locus in og.index else "")
            elif tag.startswith("tsol"):
                row.update(completeness="ORF_fragment" if r.source == "orf_only" else "not_curated", model_tier="fragment")
            else:
                intact = r.source == "miniprot" and r.qcov >= 0.8 and r.frameshift == 0 and r.stopcodon == 0 and bool(r.has_stop) and not r.contig_edge
                comp = ("ORF_fragment" if r.source == "orf_only" else "complete_alignment" if intact else
                        "partial_contig_edge" if r.contig_edge else "disrupted" if (r.frameshift > 0 or r.stopcodon > 0) else "incomplete_alignment")
                row.update(completeness=comp, pseudogene_flag=bool(r.frameshift > 0 or r.stopcodon > 0), model_tier="automated")
                if idx is not None and r.source == "miniprot":
                    cds = [tuple(map(int, e.split("-"))) for e in r.exons.split(",")]
                    hits = [t for t, c in idx.get((r.contig, r.strand), []) if any(a <= e and b >= s for a, b in c for s, e in cds)]
                    genes = sorted({re.sub(r"(-mRNA-\d+|\.\d+|m\d+)$", "", h) for h in hits})
                    row.update(existing_model=",".join(genes),
                               existing_model_class=("missing" if not genes else "split" if len(genes) > 1 else "overlapping_gene"),
                               existing_model_in_proteome_family=any(g in memtag or any(m.startswith(g) for m in memtag) for g in genes))
            p = prot.get(r.locus, "")
            row["protein_length"] = len(p.replace("*", ""))
            row["protein"] = p
            if r.locus in feats.index:
                f = feats.loc[r.locus]
                row.update(sp_deepsig=f.sp_deepsig, sp_deepsig_cleave_after=f.sp_deepsig_cleave_after, sp_sigcleave=f.sp_sigcleave,
                           sp_sigcleave_cleave_after=f.sp_sigcleave_cleave_after, sp_consensus=f.sp_consensus,
                           fnIII_domains_OAF=f.fn3_oaf_domains, fnIII_pfam_subGA=f.fn3_pfam_subGA, nglyc_sequons=f.nglyc_sequons,
                           cysteines=f.cysteines, cterm_hydrophobic_kd=f.cterm_hydrophobic_kd)
            if tag == "tsol_wbps" and len(rna):
                rr = rna[rna.locus == r.locus]
                for lib in rr.itertuples():
                    row[f"rpm_exon_{lib.library}"] = lib.exon_rpm
                    row[f"introns_supported_{lib.library}"] = f"{lib.curated_introns_supported}/{lib.curated_introns}"
            rows.append(row)
    F = pd.DataFrame(rows)
    # subfamily assignment: only when the locus/protein is clearly close to a named prototype group
    # (>= 100 bits to a core seed); otherwise "divergent" (best-seed labels of weak hits are unreliable)
    F["subfamily"] = [s_ if b >= 100 else "divergent" for s_, b in zip(F.subfamily_bestseed, F.best_core_bits)]
    F.to_csv(out_dir / "family_loci.tsv", sep="\t", index=False)
    print("family_loci.tsv:", F.shape, "(round-0 columns; run 28_locus_tables_r1.py next to add the *_r1 columns)")
    # family_copy_number.tsv is no longer written here: 28_locus_tables_r1.py owns it (final rule).
    # isolate variation (assemblies)
    O = pd.read_csv(D / "variation/orthogroups.tsv", sep="\t")
    V = pd.read_csv(D / "variation/variants.tsv", sep="\t")
    curall = pd.read_csv(D / "curation/tsol_models.tsv", sep="\t").set_index("locus")
    rows = []
    for r in O[O.locus != O.reference].itertuples():
        v = V[(V.reference == r.reference) & (V.compared == r.locus)]
        ref = curall.loc[r.reference]
        rows.append(dict(orthogroup=r.orthogroup, reference_locus=r.reference, reference_assembly=r.reference.split(":")[0],
                         reference_model=ref.model_basis, reference_tier=ref.model_tier, reference_protein_len=ref.protein_len,
                         compared=r.locus, compared_assembly=r.assembly,
                         comparison_type=("same_isolate_control" if {r.reference.split(":")[0], r.assembly} == {"tsol_wbps", "tsol_mex"}
                                          else "Peru_vs_Peru_not_independent" if {r.reference.split(":")[0], r.assembly} == {"tsol_hua", "tsol_pun"}
                                          else "Mexico_vs_Peru"),
                         paralog_ambiguous=r.paralog_ambiguous, cds_bp_compared=r.cds_bp_compared, cds_len=r.cds_len,
                         snv=int((v.type == "SNV").sum()), indel_columns=int((v.type == "indel").sum()),
                         missense=int((v.consequence == "missense").sum()), synonymous=int((v.consequence == "synonymous").sum()),
                         aa_changes=";".join(f"{a}{p}{b}({reg})" for a, p, b, reg, c in zip(v.aa_ref, v.aa_pos, v.aa_alt, v.protein_region, v.consequence) if c == "missense"),
                         source="genome assembly"))
    # published sequences vs curated reference CDS
    meta = pd.read_csv(D / "refseqs/published_records.tsv", sep="\t")
    pub = fasta(D / "refseqs/published_cds.fna")
    tsol_pub = meta[(meta.organism == "Taenia solium") & meta.cds_id.notna() & ~meta["product"].fillna("").str.contains(
        r"(?<!1)8 kDa|14-kDa|14 kDa|TS18|Ts14|cytochrome|Tso22|TSO1|glucoprotein mRNA|oncosphere-specific|18 kDa glycoprotein|RS1", regex=True)]
    ref_cds = {}
    cds = fasta(D / "curation/tsol_curated.cds.fna")
    refs = set(O.reference)
    for k in refs:
        ref_cds[k] = cds[k]
    with open(work / "ref_cds.fna", "w") as f:
        for k, s in ref_cds.items():
            f.write(f">{k}\n{s}\n")
    with open(work / "pub_cds.fna", "w") as f:
        for k in tsol_pub.cds_id:
            if k in pub and pub[k]:
                f.write(f">{k}\n{pub[k]}\n")
    out = sh(f"source ${{ADHESOME_CONDA_BASE:-$(conda info --base)}}/etc/profile.d/conda.sh && conda activate adhesome && blastn -query {work}/pub_cds.fna "
             f"-subject {work}/ref_cds.fna -outfmt '6 qseqid sseqid pident length mismatch gapopen qlen slen qstart qend sstart send bitscore' "
             f"-evalue 1e-10 -max_hsps 1", capture_output=True, text=True).stdout
    best = {}
    for l in out.splitlines():
        x = l.split("\t")
        if x[0] not in best or float(x[12]) > float(best[x[0]][12]):
            best[x[0]] = x
    for k, x in best.items():
        mrow = tsol_pub[tsol_pub.cds_id == k].iloc[0]
        ref = curall.loc[x[1]]
        # amino-acid differences over the aligned CDS (ungapped hits only)
        aa = ""
        if x[5] == "0" and int(x[10]) < int(x[11]):
            q = pub[k][int(x[8]) - 1:int(x[9])]; s = ref_cds[x[1]][int(x[10]) - 1:int(x[11])]
            off = (int(x[10]) - 1) % 3
            qa = str(Seq(q[(3 - off) % 3:][: (len(q) - (3 - off) % 3) // 3 * 3]).translate())
            sa = str(Seq(s[(3 - off) % 3:][: (len(s) - (3 - off) % 3) // 3 * 3]).translate())
            a0 = (int(x[10]) - 1 + (3 - off) % 3) // 3
            aa = ";".join(f"{b}{a0 + i + 1}{a}" for i, (a, b) in enumerate(zip(qa, sa)) if a != b)
        rows.append(dict(orthogroup=O.set_index("locus").loc[x[1], "orthogroup"], reference_locus=x[1], reference_assembly=x[1].split(":")[0],
                         reference_model=ref.model_basis, reference_tier=ref.model_tier, reference_protein_len=ref.protein_len,
                         compared=f"{mrow.accession} {mrow['product']}", compared_assembly="published GenBank",
                         comparison_type=f"published ({mrow.country if isinstance(mrow.country, str) else 'country not given'})",
                         paralog_ambiguous="", cds_bp_compared=int(x[3]), cds_len=len(ref_cds[x[1]]), snv=int(x[4]),
                         indel_columns=int(x[5]), missense=len(aa.split(";")) if aa else 0, synonymous="", aa_changes=aa,
                         source=f"{mrow.reference}"[:120], pident=float(x[2])))
    IV = pd.DataFrame(rows)
    IV.to_csv(out_dir / "isolate_variation.tsv", sep="\t", index=False)
    V.to_csv(out_dir / "isolate_variants_detail.tsv", sep="\t", index=False)
    for f in ["tsol_curated.gff3", "tsol_curated.cds.fna", "tsol_curated.faa"]:
        shutil.copy(D / "curation" / f, out_dir / f)
    print(IV.groupby("comparison_type")[["snv", "missense"]].sum())


if __name__ == "__main__":
    main()
