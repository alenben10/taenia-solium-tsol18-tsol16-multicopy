#!/usr/bin/env python
"""63_tsol18_insilico_digest.py - Task 2c (round 2, sub-team B2): in-silico restriction digest of the TSOL18 unit.

What a genomic Southern blot of a head-to-tail array would show: the unit is digested as a CIRCULAR sequence (this models
the unit-unit junction 5,363|1 of a head-to-tail repeat), so an enzyme that cuts k >= 1 times per unit gives k internal
fragments whose sizes do not depend on the copy number (band intensity does); an enzyme that cuts once gives one
unit-length band (5,363 bp); an enzyme that does not cut in the unit gives one large fragment of >= n x 5,363 bp plus
flanking sequence. The probe-relevant fragment is the one that carries the TSOL18 CDS (exons 1843-1894, 2088-2393,
2952-2986; span 1843-2986). The array-end fragment is the one from the last cut in the last unit into the flank of
contig_01408 (unit -> flank at 5,363|5,364); if the flank has no site before the contig end (18,098) only a lower
bound is given. The other array end is not assembled in T. solium (only the inverted junctions seen in reads, S1-01).
Uncertain bases: contig_01408 has N at 4,610, 5,062 (unit), 5,364 (first flank base) and 17,559 (flank); the referee
text names 4,610 and 5,061 (5,061 is a C; the N is at 5,062). For each enzyme every site that would be created by some
base at an N position is listed (N_possible_extra_sites); such a site is uncertain.
Comparison row: the T. multiceps reference unit (LG5:18,184,033-18,189,398, 5,366 bp; gene L364 at unit positions
1,832-2,976).
Enzymes: no enzyme of the older Southern-blot literature is named in any file of the repository (searched README,
reviews, paper texts), so the common commercially available 6-bp cutters below are used (Biopython Bio.Restriction,
REBASE data shipped with Biopython).
Inputs: data/reads/ref/tsol_wbps_mt.fa, data/antigen_family/genomes/tmul.fa
Output: results/read_based/r2_tsol18_unit_insilico_digest.tsv
Command: $(conda info --base)/envs/adhesome-reads/bin/python workflow/12_reads/63_tsol18_insilico_digest.py  (seconds)
"""
from __future__ import annotations

import importlib.util
from pathlib import Path

import Bio
from Bio import Restriction as RS
from Bio.Seq import Seq

spec = importlib.util.spec_from_file_location("xsp", Path(__file__).with_name("69_xsp_common.py"))
X = importlib.util.module_from_spec(spec); spec.loader.exec_module(X)

ENZ = ["EcoRI", "HindIII", "BamHI", "PstI", "XbaI", "SacI", "KpnI", "BglII", "EcoRV", "XhoI", "NcoI", "NdeI", "ClaI",
       "SalI", "SphI", "PvuII", "SpeI", "NheI", "ApaI", "SmaI", "ScaI", "StuI", "DraI", "SspI", "AseI", "NsiI", "MfeI",
       "AflII", "BclI", "PvuI", "HpaI", "BsrGI", "SacII", "MluI", "AvrII", "AgeI", "SnaBI", "NruI", "BspHI", "XmnI"]


def cuts(enz, seq, linear):
    return sorted(enz.search(Seq(seq), linear=linear))  # 1-based position of the first base after the cut


def n_extra(enz, seq, npos, linear):
    """Sites that some base at an N position would create (positions near that N)."""
    base = set(cuts(enz, seq, linear))
    extra = set()
    for p in npos:
        for b in "ACGT":
            s = seq[:p - 1] + b + seq[p:]
            for c in cuts(enz, s, linear):
                if c not in base and abs(c - p) <= enz.size + 10:
                    extra.add((p, b, c))
    return sorted(extra)


def tandem_fragments(cp, L):
    if not cp:
        return []
    fr = []
    for i, c in enumerate(cp):
        nxt = cp[i + 1] if i + 1 < len(cp) else cp[0] + L
        fr.append((c, nxt - 1, nxt - c))  # fragment from cut c to the base before the next cut (unit coordinates, may wrap)
    return fr


def overlap_wrap(a, b, L, s, e):
    """overlap of unit interval [a,b] (b may exceed L = wrap) with [s,e]"""
    tot = 0
    for off in (0, L):
        tot += max(0, min(b, e + off) - max(a, s + off) + 1)
    return tot


def main():
    contig = X.faidx(X.TSOL_REF, X.TSOL_CONTIG)
    tunit = contig[:5363]
    flank = contig[5363:]
    c, s, e = X.TMUL_REF_UNIT
    munit = X.faidx(X.TMUL, f"{c}:{s}-{e}")
    seqs = [("tsol_unit_contig01408_1-5363", tunit, (1843, 2986), [4610, 5062], True),
            ("tmul_refunit_LG5_18184033-18189398", munit, (1832, 2976), [], False)]
    rows = []
    for name, u, (cs, ce), npos, with_flank in seqs:
        L = len(u)
        for en in ENZ:
            enz = getattr(RS, en)
            cp = cuts(enz, u, linear=False)
            fr = tandem_fragments(cp, L)
            cds_fr = [f for f in fr if overlap_wrap(f[0], f[1], L, cs, ce) > 0]
            r = dict(sequence=name, unit_length=L, enzyme=en, site=str(enz.site), cuts_per_unit=len(cp),
                     cut_positions=";".join(map(str, cp)) or "none",
                     tandem_fragment_sizes_bp=";".join(str(f[2]) for f in sorted(fr, key=lambda f: -f[2])) or f">= n x {L} + flanks (no site in unit)",
                     unit_length_band="yes" if len(cp) == 1 else "no",
                     cds_carrying_fragment_bp=(";".join(f"{f[2]}({overlap_wrap(f[0], f[1], L, cs, ce)}/{ce - cs + 1} CDS-span bp)" for f in cds_fr)
                                               if cds_fr else f">= n x {L} + flanks"),
                     cds_span=f"{cs}-{ce}")
            if with_flank:
                ext = u + flank  # last unit + flank (linear), unit coordinates 1..5363 then flank 5364..18098
                fc = [p for p in cuts(enz, ext, linear=True) if p > 5363]
                last_unit_cut = cp[-1] if cp else None
                if last_unit_cut and fc:
                    r["array_end_fragment_bp"] = fc[0] - last_unit_cut
                elif last_unit_cut:
                    r["array_end_fragment_bp"] = f">= {len(ext) + 1 - last_unit_cut} (no flank site before contig end)"
                else:
                    r["array_end_fragment_bp"] = "array not cut (one fragment with all units)"
                r["first_flank_cut_contig_pos"] = fc[0] if fc else "none"
                nx = n_extra(enz, u, npos, linear=False) + [x for x in n_extra(enz, ext, [5364, 17559], linear=True) if x[2] > 5363]
                r["N_possible_extra_sites"] = ";".join(f"N{p}->{b}:cut{cpos}" for p, b, cpos in nx) or "none"
                hit_n = [p for p in cp if any(abs(p - n) <= enz.size for n in npos)]
                r["site_overlaps_N"] = ";".join(map(str, hit_n)) or "none"
            else:
                r["array_end_fragment_bp"] = "NA"; r["first_flank_cut_contig_pos"] = "NA"
                r["N_possible_extra_sites"] = "NA"; r["site_overlaps_N"] = "NA"
            r["biopython_version"] = Bio.__version__
            rows.append(r)
    X.write_tsv(X.RES / "r2_tsol18_unit_insilico_digest.tsv", rows, list(rows[0].keys()))
    for r in rows:
        if r["sequence"].startswith("tsol"):
            print(r["enzyme"], r["cuts_per_unit"], r["tandem_fragment_sizes_bp"], "| CDS:", r["cds_carrying_fragment_bp"],
                  "| end:", r["array_end_fragment_bp"], "| N:", r["N_possible_extra_sites"])


if __name__ == "__main__":
    main()
