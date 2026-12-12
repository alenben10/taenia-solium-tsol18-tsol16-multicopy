#!/usr/bin/env python3
"""Module 13, step 7: per-run QC table, run-run correlation structure and the fetch log.

Outputs
  results/xspecies_expression/qc_summary.tsv        one row per run (download, fastp, salmon, HISAT2, flags)
  results/xspecies_expression/run_correlations.tsv  within-species Spearman correlation of log2(TPM+1), genes with
                                                    TPM >= 1 in >= 1 run of the species
  manifests/xspecies_fetch_log.tsv                  URL, md5 expected/observed, spots expected/observed, pairs used, date
Flags
  exclude_from_calls = yes when salmon assigned < MIN_MAPPED (1,000,000) fragments: the stage mean of such a run is
                       dominated by sampling noise. Excluded runs stay in every table (TPM per run) and are marked.
  low_mapping        = salmon mapping rate < 30 %
  nearest_run_other_stage = the run correlates best with a run of a different stage although same-stage runs exist
Usage: python3 -I 07_qc_fetchlog.py <repo_root>
"""
import csv, json, sys
from pathlib import Path
import numpy as np
import pandas as pd

root = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[2]
D = root / "data/xspecies_expression"; out = root / "results/xspecies_expression"
MIN_MAPPED = 1_000_000


def prov(run):
    p = D / "fastq" / run / ".provenance.tsv"
    if not p.exists():
        return {}
    d = {}
    for l in open(p):
        k = l.rstrip("\n").split("\t")
        if len(k) >= 2 and k[0] and not k[0].startswith(("spots read", "reads read", "reads written")):
            d.setdefault(k[0], k[1])
    return d


def main():
    man = pd.read_csv(root / "manifests/xspecies_samples.tsv", sep="\t", dtype=str)
    rows, fetch = [], []
    for _, s in man.iterrows():
        r = s.run; pv = prov(r)
        row = dict(run=r, species_tag=s.species_tag, stage=s.stage, stage_group=s.stage_group, stage_verified=s.stage_verified,
                   n_runs_this_stage=s.n_runs_this_stage, spots_ena=s.spots_ena, spots_observed_sra=pv.get("spots_observed_sra", ""),
                   sra_md5_ok=("yes" if pv and pv.get("sra_md5_expected") == pv.get("sra_md5_observed") else "no" if pv else ""),
                   pairs_available=pv.get("pairs_available", ""), pairs_used=pv.get("pairs_used", ""),
                   capped=("yes" if pv and int(pv["pairs_used"]) < int(pv["pairs_available"]) else "no" if pv else ""),
                   pairs_kept_on_disk=pv.get("pairs_kept_on_disk", ""), read_length_per_mate=s.read_length_per_mate,
                   distinct_quality_chars=pv.get("distinct_quality_chars_first20k", ""))
        fj = D / "fastp" / f"{r}.fastp.json"
        if fj.exists():
            j = json.load(open(fj)); b, a = j["summary"]["before_filtering"], j["summary"]["after_filtering"]
            row.update(fastp_pairs_in=b["total_reads"] // 2, fastp_pairs_out=a["total_reads"] // 2,
                       fastp_pass_frac=round(a["total_reads"] / b["total_reads"], 4), q30_after=round(a["q30_rate"], 4),
                       gc_after=round(a["gc_content"], 4), duplication_rate=round(j.get("duplication", {}).get("rate", float("nan")), 4),
                       adapter_trimmed_reads=j.get("adapter_cutting", {}).get("adapter_trimmed_reads", ""))
        q = D / "salmon" / r
        if (q / "aux_info/meta_info.json").exists():
            m = json.load(open(q / "aux_info/meta_info.json")); lf = json.load(open(q / "lib_format_counts.json"))
            row.update(salmon_fragments=m["num_processed"], salmon_mapped=m["num_mapped"], salmon_mapping_rate=round(m["percent_mapped"], 2),
                       salmon_decoy_fragments=m.get("num_decoy_fragments", ""), salmon_dovetail=m.get("num_dovetail_fragments", ""),
                       library_type_inferred=lf.get("expected_format", ""),
                       compatible_fragment_ratio=round(lf.get("compatible_fragment_ratio", float("nan")), 4),
                       salmon_version=m.get("salmon_version", ""))
        hs = D / "hisat2" / f"{r}.hisat2.txt"
        if hs.exists():
            for l in open(hs):
                if l.strip().startswith("Overall alignment rate"):
                    row["hisat2_overall_alignment_rate"] = l.split(":")[1].strip()
            mf = D / "hisat2" / f"{r}.mapped_fragments.tsv"
            if mf.exists():
                row["hisat2_genome_mapped_fragments_first10M"] = pd.read_csv(mf, sep="\t").genome_mapped_fragments[0]
        mapped = row.get("salmon_mapped")
        row["low_mapping"] = "" if mapped is None else ("yes" if row["salmon_mapping_rate"] < 30 else "no")
        row["exclude_from_calls"] = "" if mapped is None else ("yes" if mapped < MIN_MAPPED else "no")
        rows.append(row)
        if pv:
            fetch.append(dict(run=r, species_tag=s.species_tag, url=pv.get("sra_url", ""), source=pv.get("source", ""),
                              md5_expected=pv.get("sra_md5_expected", ""), md5_observed=pv.get("sra_md5_observed", ""),
                              bytes=pv.get("sra_bytes", ""), spots_expected_ena=pv.get("spots_expected_ena", ""),
                              spots_ncbi_runinfo=s.spots_ncbi, spots_observed_sra=pv.get("spots_observed_sra", ""),
                              pairs_used=pv.get("pairs_used", ""), pairs_kept_on_disk=pv.get("pairs_kept_on_disk", ""),
                              date_utc=pv.get("date", "")))
    # reference FASTA fetches
    for tag in ("tmul", "egra", "emul", "hmic"):
        mc = D / "ref" / tag / "md5_check.tsv"
        if mc.exists():
            for x in csv.DictReader(open(mc), delimiter="\t"):
                fetch.append(dict(run="", species_tag=tag, url=("https://ftp.ebi.ac.uk/pub/databases/wormbase/parasite/releases/WBPS19/species/"
                                  + "/".join(x["file"].split(".")[0:2]).replace(tag + "/", "") + "/" + x["file"]) if "mRNA" in x["file"] else
                                  "local read-only copy (data/antigen_family/genomes or data/annotation/raw/wbps)",
                                  source="WBPS19 " + x["file"], md5_expected=x["md5_expected_WBPS19_CHECKSUMS"], md5_observed=x["md5_observed"],
                                  bytes="", spots_expected_ena="", spots_ncbi_runinfo="", spots_observed_sra="", pairs_used="",
                                  pairs_kept_on_disk="", date_utc=""))
    qc = pd.DataFrame(rows)
    # correlation structure
    cors = []
    qc["nearest_run"] = ""; qc["nearest_run_stage"] = ""; qc["nearest_run_rho"] = np.nan; qc["nearest_run_other_stage"] = ""
    for tag in qc.species_tag.unique():
        f = out / f"{tag}_gene_tpm.tsv"
        if not f.exists():
            continue
        t = pd.read_csv(f, sep="\t", index_col=0)
        t = t[(t >= 1).any(axis=1)]
        rho = np.log2(t + 1).rank().corr(method="pearson")  # Spearman
        st = dict(zip(man.run, man.stage))
        for a in rho.index:
            for b in rho.columns:
                if a < b:
                    cors.append(dict(species_tag=tag, run_a=a, stage_a=st[a], run_b=b, stage_b=st[b], spearman_rho=round(rho.loc[a, b], 4),
                                     same_stage="yes" if st[a] == st[b] else "no", n_genes=len(t)))
            o = rho.loc[a].drop(a)
            if o.empty:
                continue
            nb = o.idxmax(); i = qc.index[qc.run == a][0]
            same_exists = sum(1 for x in rho.index if x != a and st[x] == st[a]) > 0
            qc.loc[i, ["nearest_run", "nearest_run_stage", "nearest_run_rho"]] = [nb, st[nb], round(o.max(), 4)]
            qc.loc[i, "nearest_run_other_stage"] = ("yes" if (same_exists and st[nb] != st[a]) else "no" if same_exists else "n/a (single run of stage)")
    qc.to_csv(out / "qc_summary.tsv", sep="\t", index=False)
    if cors:
        pd.DataFrame(cors).to_csv(out / "run_correlations.tsv", sep="\t", index=False)
    pd.DataFrame(fetch).to_csv(root / "manifests/xspecies_fetch_log.tsv", sep="\t", index=False)
    print(qc[["run", "species_tag", "stage", "pairs_used", "salmon_mapping_rate", "library_type_inferred", "exclude_from_calls",
              "nearest_run_stage"]].to_string(), file=sys.stderr)


if __name__ == "__main__":
    main()
