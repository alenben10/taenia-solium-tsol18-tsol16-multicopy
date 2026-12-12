#!/usr/bin/env python3
"""07_runs_manifest.py - manifests/reads_runs.tsv: one row per downloaded run (URL, published vs downloaded md5/size,
spots expected vs obtained, subsampling, what was deleted). Run with the adhesome-reads python (-I)."""
import csv, json, os

REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
D = os.path.join(REPO, "data/reads")
OUT = os.path.join(REPO, "manifests/reads_runs.tsv")
RUNS = ["SRR14668031", "SRR524725", "SRR646564", "SRR650708", "SRR644531", "SRR522868", "SRR522869", "SRR522870"]


def main():
    runinfo = {}
    hdr = None
    for row in csv.reader(open(os.path.join(D, "meta/sra_runinfo_txid6204.csv"))):
        runinfo[row[0]] = row
    deleted = {}
    dl = os.path.join(D, "logs/deleted_files.tsv")
    if os.path.exists(dl):
        for line in open(dl):
            t, path, size, why = line.rstrip("\n").split("\t")
            deleted.setdefault(path.split("/")[-1].split(".")[0].split("_")[0], []).append(f"{path} ({size} B, {t[:16]}): {why}")
    rows = []
    for run in RUNS:
        ver = os.path.join(D, f"sra/{run}/{run}.verified")
        if not os.path.exists(ver):
            continue
        v = open(ver).read().rstrip("\n").split("\t")
        _, url, size_pub, md5_pub, size_got, md5_got, secs, date = v
        spots_sra = int(runinfo[run][3]) if run in runinfo else None
        ej = os.path.join(D, f"raw/{run}.extract.json")
        exp = obt = mode = blocks = ""
        if os.path.exists(ej):
            j = json.load(open(ej))
            if j.get("nblocks"):
                bt = os.path.join(D, f"raw/{run}.subsample_blocks.tsv")
                b = list(csv.DictReader(open(bt), delimiter="\t"))
                exp = sum(int(x["n_spots"]) for x in b)
                mode = f"subsample: {j['nblocks']} evenly spaced blocks of {j['block_spots']} spots (fastq-dump -N/-X)"
                blocks = ";".join(f"{x['first_spot']}-{x['last_spot']}" for x in b)
            else:
                exp = j["total_spots_in_sra"]
                mode = "all spots (fasterq-dump --split-3)"
            per = [j[k]["reads"] for k in ("file_1", "file_2", "file_SE") if k in j]
            obt = "/".join(str(x) for x in per)
            ok = all(x == exp for x in per)
        fpj = os.path.join(D, f"fastp/{run}.fastp.json")
        fin = ""
        if os.path.exists(fpj):
            fin = json.load(open(fpj))["summary"]["before_filtering"]["total_reads"]
        rows.append(dict(
            run=run, url=url, sra_size_published=size_pub, sra_md5_published=md5_pub,
            sra_size_downloaded=size_got, sra_md5_downloaded=md5_got,
            md5_size_match="yes" if (size_pub == size_got and md5_pub == md5_got) else "NO",
            vdb_validate="consistent" if "is consistent" in open(os.path.join(D, f"logs/02_vdbvalidate_{run}.log")).read() else "CHECK LOG",
            download_seconds=secs, download_date=date,
            spots_in_sra_metadata=spots_sra, spots_in_sra_file=(json.load(open(ej))["total_spots_in_sra"] if os.path.exists(ej) else ""),
            extraction=mode, spots_expected=exp, reads_obtained_per_mate=obt,
            spots_match=("yes" if ok else "NO") if os.path.exists(ej) else "not extracted",
            fastp_input_reads=fin, subsample_spot_ranges=blocks,
            bam=f"data/reads/bam/{run}.bam" if os.path.exists(os.path.join(D, f"bam/{run}.done")) else "not mapped",
            transient_files_deleted=" | ".join(deleted.get(run, [])) or "none yet",
        ))
    with open(OUT, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader(); w.writerows(rows)
    print(f"wrote {OUT} ({len(rows)} runs)")


if __name__ == "__main__":
    main()
