"""ts_unit_species - The 18K unit across species; read-based copy number in other Taenia.

Core input (S2-06, delivered by WP2-B, B2):
  xsp_named_type_copy_number   r2_xsp_named_type_copy_number.tsv in the team's layout: species, run, named_type
                    (18K 16K 45W_d1 45W_d2 Tso31_d1 Tso31_d2), measure ('sum over assembled loci ...', 'unit copies per
                    haploid genome (...)', 'array units (...)', 'assembled loci' when the type has no locus),
                    n_assembled_loci, estimate, null_lo, null_hi, run_usable. (The registry row xsp_copy_number keeps
                    the schema this script was first written for and stays PENDING on columns.)
Other inputs (ready):
  xsp18k_unit_summary  one row per genome: unit hits of the T. solium 18K unit in the assembly
  type18_16_copies     assembled 18K / 16K loci per assembly (assembled loci, not copy numbers)
  key_numbers_tmul_pacbio  T. multiceps PacBio positive control (key, value, definition)
  reads_xspecies_runs  run, species, platform (library labels of part B)
Part A: one row per genome searched, in the canonical species order (genomes with no unit hit are kept).
Part B: one row per read run x target type (copies per haploid genome with the interval named by kind), plus the
T. multiceps PacBio positive control.
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _suppB as B  # noqa: E402
from _suppB import NA, ND, NS, figio, fx, integer  # noqa: E402
import tablelib  # noqa: E402

KEY = "ts_unit_species"
TID = tablelib.product_id(KEY)   # file / product id from figures/FIGURE_SET_FINAL.tsv
EXPECTED = ["species", "run", "named_type", "measure", "n_assembled_loci", "estimate", "null_lo", "null_hi",
            "run_usable"]
COLS = ["part", "species", "material", "complete_units", "partial_units", "identity", "aligned_bp", "strands",
        "spacing", "loci_18k", "loci_16k", "long_reads", "target", "copies", "copies_interval"]
LABELS = {"part": "Part", "species": "Species", "material": "Assembly or read run",
          "complete_units": "Complete 18K units in the assembly (n)", "partial_units": "Partial unit hits (n)",
          "identity": "Identity to the T. solium unit (range)", "aligned_bp": "Aligned length per hit (bp, range)",
          "strands": "Unit hits by contig strand", "spacing": "Spacing of same-strand neighbours (bp, range)",
          "loci_18k": "Assembled 18K-type loci (n)", "loci_16k": "Assembled 16K-type loci (n)",
          "long_reads": "Long reads across the units", "target": "Type", "copies": "Copies per haploid genome",
          "copies_interval": "Interval"}
PART_A = "A. Assembled 18K units and loci (assembled loci, not copy numbers)"
PART_B = "B. Read-based copies per haploid genome"


def rng(s, conv=float, dec=None):
    """'a-b' string -> (a, b) cell"""
    if s is None or (isinstance(s, float) and pd.isna(s)) or str(s).strip() in ("", "nan"):
        return NS
    m = re.fullmatch(r"\s*([\d.]+)\s*-\s*([\d.]+)\s*", str(s))
    if not m:
        raise ValueError(f"not a range: {s!r}")
    a, b = conv(m.group(1)), conv(m.group(2))
    return (B.Fx(a, dec), B.Fx(b, dec)) if dec is not None else (int(a), int(b))


def strands(s) -> str | B._State:
    if s is None or (isinstance(s, float) and pd.isna(s)):
        return ND
    s = str(s)
    return f"{s.count('+')} plus, {s.count('-')} minus"


def spacing(s):
    if s is None or (isinstance(s, float) and pd.isna(s)) or not str(s).strip():
        return NA
    v = [int(x) for x in str(s).split(";") if x.strip()]
    return (min(v), max(v))


def reconciled(recon: pd.DataFrame) -> dict:
    """the T. multiceps numbers from r2_tmul_array_reconciliation (sections b, c): all unit-like copies per
    technology (value, interval, null text) and the array-unit ranges (PacBio four definitions, Illumina k-mers three
    definitions, all eight); asserted equal to the team's reconciled range and to the Fig S12 legend"""
    def nums(s):
        return [float(x) for x in re.findall(r"(?<![\d.])(\d+\.\d+)(?![\d.])", str(s))]

    def parts(est):   # 'label value; label value; ...' -> [(label, value)]
        out = []
        for part in str(est).split(";"):
            v = nums(part)
            if v:
                out.append((part.strip(), v[-1]))
        return out
    b = recon[recon.section.str.startswith("b")]
    c = recon[recon.section.str.startswith("c")]
    allu = {}
    for tech in ("PacBio", "Illumina"):
        r = b[(b.technology == tech) & b.quantity.str.startswith("all unit-like")].iloc[0]
        v = nums(r.estimate)[0]
        iv = re.search(r"(\d+\.\d+)-(\d+\.\d+)\s*$", str(r.estimate)) if tech == "PacBio" else \
            re.search(r"interval of the median (\d+\.\d+)-(\d+\.\d+)", str(r.null_or_interval))
        if tech == "PacBio":   # 'interval from the control spread 5-95 % lo-hi; median-coverage version x'
            iv = re.search(r"control spread 5-95 % (\d+\.\d+)-(\d+\.\d+)", str(r.estimate))
        null = re.search(r"(5-95 %|2.5-97.5 %) (\d+\.\d+)-(\d+\.\d+)", str(r.null_or_interval))
        allu[tech] = (v, float(iv.group(1)), float(iv.group(2)),
                      f"{null.group(1).replace(' %', '%').replace('-', '–')} {null.group(2)}–{null.group(3)}")
    pb = [v for lab, v in parts(c[(c.technology == "PacBio") & c.quantity.str.startswith("array units per")].iloc[0].estimate)
          if "script 66" not in lab]
    il_all = [(lab, v) for lab, v in
              parts(c[(c.technology == "Illumina") & c.quantity.str.startswith("array units per")].iloc[0].estimate)
              if "mapping" not in lab]
    il_kmer = [v for lab, v in il_all if "HT junction" not in lab]
    eight = pb + [v for _lab, v in il_all]
    if len(pb) != 4 or len(il_kmer) != 3 or len(eight) != 8:
        raise ValueError(f"reconciliation layout changed: PacBio {pb}, Illumina {il_all}")
    rr = c[c.quantity.str.contains("reconciled range")].iloc[0]
    m = re.match(r"\s*(\d+\.\d)-(\d+\.\d)", str(rr.estimate))
    if not m or (round(min(eight), 1), round(max(eight), 1)) != (float(m.group(1)), float(m.group(2))):
        raise AssertionError(f"reconciled range {rr.estimate!r} vs the eight definitions {eight}")
    arr = {"PacBio": (min(pb), max(pb)), "Illumina": (min(il_kmer), max(il_kmer)), "all": (min(eight), max(eight))}
    # the Fig S12 legend quotes the same values: assert that table and legend cannot disagree
    leg = figio.REPO / "figures" / "legends" / "FigS12.md"
    if leg.exists():
        t = leg.read_text(encoding="utf-8")
        g = re.search(r"reconciled range is (\S+) array units.*?long-read depth (\S+) by four definitions, short-read "
                      r"k-mers (\S+) by three", t, flags=re.S)
        if g:
            want = [f"{lo:.1f}–{hi:.1f}" for lo, hi in (arr["all"], arr["PacBio"], arr["Illumina"])]
            if list(g.groups()) != want:
                raise AssertionError(f"Fig S12 legend {g.groups()} vs reconciliation table {want}")
            figio.note("{ref:ts_unit_species}: reconciled T. multiceps ranges equal to the Fig S12 legend")
    return {"all": allu, "array": arr}


def build(cn: pd.DataFrame):
    summ = figio.load("xsp18k_unit_summary")
    loci = figio.load("type18_16_copies")
    pac = figio.load("key_numbers_tmul_pacbio")
    recon = figio.load("tmul_array_reconciliation", comment="#")
    runs = figio.load("reads_xspecies_runs")
    pk = dict(zip(pac["key"].astype(str), pac["value"].astype(str)))
    rows = []
    summ = summ.assign(_k=summ["genome"].map(B.species_key)).sort_values("_k")
    for r in summ.itertuples():
        tag = r.genome
        lc = loci[loci["assembly_tag"] == tag]
        n18 = lc.loc[lc["type"] == "18K", "n_genome_loci"]
        n16 = lc.loc[lc["type"] == "16K", "n_genome_loci"]
        has = int(r.unit_hits_minimap2) > 0
        long_reads = NS
        if tag == "tmul":
            n_pb = int(runs["platform"].str.contains("PACBIO", case=False).sum())
            long_reads = (f"PacBio, {n_pb} runs: {int(float(pk['molecules_ge3_head_to_tail']))}/"
                          f"{int(float(pk['unit_molecules']))} unit-carrying molecules with at least 3 units joined "
                          f"head to tail; at most {int(float(pk['max_head_to_tail_units_one_read']))} on one read")
        material = (B.assembly_label(tag) if tag in B.sem.ASSEMBLY else "genome assembly")
        rows.append(dict(
            part=PART_A, species=B.species_name(tag), material=material,
            complete_units=integer(r.unit_length_hits) if has else B.zero_nd(r.unit_length_hits),
            partial_units=integer(r.partial_unit_hits) if has else B.zero_nd(r.partial_unit_hits),
            identity=rng(r.unit_identity_range, dec=3) if has else NA,
            aligned_bp=rng(r.unit_aligned_columns_range, conv=lambda x: int(float(x))) if has else NA,
            strands=strands(r.unit_strands) if has else NA,
            spacing=spacing(r.same_strand_spacings) if has else NA,
            loci_18k=integer(n18.iloc[0]) if len(n18) else NS,
            loci_16k=integer(n16.iloc[0]) if len(n16) else NS,
            long_reads=long_reads, target=NA, copies=NA, copies_interval=NA))
    # part B: read-based copy number per run x named type, in the layout delivered by the read team (S2-06,
    # r2_xsp_named_type_copy_number: species, run, named_type, measure, n_assembled_loci, estimate, null_lo, null_hi)
    miss = [c for c in EXPECTED if c not in cn.columns]
    if miss:
        raise figio.PendingInput("xsp_named_type_copy_number", f"columns missing {miss}; found {list(cn.columns)}")
    run_meta = runs.set_index("run")
    cn = cn[cn.run_usable.astype(str).isin(["True", "true"]) | cn.measure.eq("assembled loci")].copy()
    cn = cn.assign(_k=cn["species"].map(B.species_key), _t=cn["named_type"].map(B.type_order),
                   _u=cn["measure"].str.startswith("unit copies").map({True: 0, False: 1}))
    for r in cn.sort_values(["_k", "run", "_t", "named_type", "_u"]).itertuples():
        plat = run_meta.loc[r.run, "platform"] if r.run in run_meta.index else ""
        plat = re.sub(r"^(ILLUMINA|PACBIO_SMRT)\s+", "", str(plat)).replace("Illumina ", "")
        unit = str(r.named_type).split("_")[1] if "_" in str(r.named_type) else ""
        tlab = B.type_label(r.named_type) + (f", {unit}" if unit else "")
        if r.measure == "assembled loci":          # no locus of the type in the assembly
            target, copies, ivl = f"{tlab}: no assembled locus", ND, NA
        elif str(r.measure).startswith("unit copies"):
            target = f"{tlab}: copies of the unit per haploid genome"
            copies, ivl = fx(r.estimate, 2), B.ival(r.null_lo, r.null_hi, 2)
        elif str(r.measure).startswith("array units"):
            target = f"{tlab}: array units per haploid genome"
            copies, ivl = fx(r.estimate, 2), B.ival(r.null_lo, r.null_hi, 2)
        else:
            nl = integer(r.n_assembled_loci)
            target = (f"{tlab}: sum over {nl} assembled {'locus' if nl == 1 else 'loci'} (gene-equivalents of "
                      "read-based sequence)")
            copies, ivl = fx(r.estimate, 2), B.ival(r.null_lo, r.null_hi, 2)
        rows.append(dict(
            part=PART_B, species=B.species_name(r.species), material=f"{r.run}, {plat}".strip(", "),
            complete_units=NA, partial_units=NA, identity=NA, aligned_bp=NA, strands=NA, spacing=NA,
            loci_18k=NA, loci_16k=NA, long_reads=NA, target=target, copies=copies, copies_interval=ivl))
    kinds = {"unit copies: estimate divided by the 97.5 and 2.5 % quantiles of the per-gene null of the run; sums over "
             "assembled loci: the range a sum of as many single-copy loci would take (per-gene null)"}
    # T. multiceps: the read team's reconciliation of long and short reads (20:53; supersedes the 14:52 PacBio
    # positive-control row and the 17:06 wording): all unit-like copies per technology and the array-unit ranges
    rec = reconciled(recon)
    n_pb = int(runs["platform"].str.contains("PACBIO", case=False).sum())
    ill = runs[(runs.get("species", pd.Series(dtype=str)).astype(str).str.contains("multiceps")) &
               ~runs["platform"].str.contains("PACBIO", case=False)]["run"] if "species" in runs else pd.Series([], dtype=str)
    mat = {"PacBio": f"PacBio Sequel, {n_pb} runs (pooled)",
           "Illumina": (", ".join(ill) + ", " if len(ill) else "") + "Illumina HiSeq 2500"}
    for tech in ("PacBio", "Illumina"):
        v, lo, hi, null = rec["all"][tech]
        rows.append(dict(part=PART_B, species=B.species_name("tmul"), material=mat[tech], complete_units=NA,
                         partial_units=NA, identity=NA, aligned_bp=NA, strands=NA, spacing=NA, loci_18k=NA,
                         loci_16k=NA, long_reads=NA,
                         target=f"18K type: all unit-like copies per haploid genome (single-copy null {null})",
                         copies=fx(v, 2), copies_interval=B.ival(lo, hi, 2)))
    for tech, words in (("PacBio", "long-read depth, four definitions"), ("Illumina", "k-mers, three definitions")):
        lo, hi = rec["array"][tech]
        rows.append(dict(part=PART_B, species=B.species_name("tmul"), material=mat[tech], complete_units=NA,
                         partial_units=NA, identity=NA, aligned_bp=NA, strands=NA, spacing=NA, loci_18k=NA,
                         loci_16k=NA, long_reads=NA,
                         target=f"18K type: array units per haploid genome, range over definitions ({words})",
                         copies=NA, copies_interval=B.ival(lo, hi, 1)))
    lo, hi = rec["array"]["all"]
    rows.append(dict(part=PART_B, species=B.species_name("tmul"), material="PacBio and Illumina", complete_units=NA,
                     partial_units=NA, identity=NA, aligned_bp=NA, strands=NA, spacing=NA, loci_18k=NA, loci_16k=NA,
                     long_reads=NA, target="18K type: array units per haploid genome, reconciled range over eight "
                     "definitions (each value with its technology's single-copy null of about ±25–35%)",
                     copies=NA, copies_interval=B.ival(lo, hi, 1)))
    foot = (
        "Part A: hits of the T. solium 18K unit (the repeated unit of the TSOL18 locus) in each genome assembly; "
        "a complete unit covers the unit over its full length. Assembled loci are not copy numbers: an assembly can "
        "collapse copies into one locus. Genomes without a unit hit are listed (0, not detected).",
        "Identity: fraction of identical aligned bases to the T. solium unit, range over unit hits. Strand counts "
        "are relative to the assembled contig.",
        "T. solium assemblies are named by accession; WBPS19, the reference assembly (PRJNA170813).",
        "Part B: read-based copy number by 25-mers (read count of the target's 25-mers over the run's single-copy "
        "baseline), Illumina runs that pass the read QC of this study; the sums are gene-equivalents of read-based sequence, "
        "not gene numbers. Interval "
        f"kinds: {'; '.join(sorted(kinds)) if kinds else 'as given by the source'}.",
        "T. multiceps: reconciliation of the PacBio long reads and the Illumina reads of the same BioSample; all "
        "unit-like copies per technology with the interval from its single-copy null; array units as the range of "
        "the values of the array-unit definitions (long-read depth, head-to-tail junctions, aligned bases and "
        "25-mers). The assembly's ten units in two arms are not supported by reads: no read carries the sequence "
        "that the assembly places only in the second arm. The short-read 25-mer estimates agree with the long-read depth of "
        "the assembled genome's sample, the positive control of the cross-species copy number; each species rests on few "
        "libraries (column 'Runs').",
        "not detected: no unit hit.",
    )
    return B.frame(rows, COLS), foot


def main():
    figio.require_report("reads_locus")   # reads results/read_based/ (CONTRIBUTING 6.6)
    cn = figio.load("xsp_named_type_copy_number")   # S2-06 delivery (read team, 16:48; layout of the team)
    df, foot = build(cn)
    B.write(TID, df, title="The 18K unit across species; read-based copy number in other Taenia",
            footnotes=foot, column_labels=LABELS, species_columns=("species",),
            number_formats={c: B.fx_format for c in ("identity", "copies", "copies_interval")})


if __name__ == "__main__":
    figio.main_guard(main, TID)
