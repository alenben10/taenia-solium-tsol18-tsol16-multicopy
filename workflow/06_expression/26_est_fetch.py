#!/usr/bin/env python3
"""Brief B, step 26: download all Taenia solium EST records from NCBI nucleotide with E-utilities.

Query (nuccore): txid6204[Organism:exp] AND is_est[filter]   (txid6204 = Taenia solium)
Protocol: esearch with usehistory=y (WebEnv + query_key; the UID list is also retrieved, 10,000 per call, and
saved), then efetch from the history server in batches of BATCH records by retstart, twice: rettype=fasta and
rettype=gb&retmode=xml (GBSeq XML: source-feature qualifiers clone_lib, dev_stage, tissue_type, strain, note,
...).  <= 3 requests per second (one request then a >= 0.4 s pause), generic user agent, no e-mail / tool
parameter.  Every request is logged in manifests/rnaseq_est_fetch_log.tsv.  Resumable: batches whose files
exist and parse to the expected number of records are kept; if the history server session has expired, a new
esearch is made and the UID list must be identical (else the script stops).
Verification: per batch, number of FASTA records == number of GBSeq records == expected; at the end, the set of
accessions in FASTA == set in XML, n == esearch Count, and every GBSeq record carries keyword EST.
Outputs: data/rnaseq/est/raw/{fasta,gbseq}/batch_NNNN.*, data/rnaseq/est/esearch_uids.txt,
         data/rnaseq/est/tsol_est.fa (all records, header = accession.version), and 28_est_tables.py parses the XML.
Usage: python3 -I 26_est_fetch.py [REPO_ROOT]
"""
import datetime, sys, time, urllib.parse, urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else Path(__file__).resolve().parents[2]
E = ROOT / "data/rnaseq/est"; RAW = E / "raw"
LOG = ROOT / "manifests/rnaseq_est_fetch_log.tsv"
BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
TERM = "txid6204[Organism:exp] AND is_est[filter]"
BATCH = 500
UA = {"User-Agent": "Mozilla/5.0"}
_last = [0.0]


def get(util, params, tries=6):
    url = BASE + util + "?" + urllib.parse.urlencode(params)
    for k in range(tries):
        wait = 0.4 - (time.time() - _last[0])
        if wait > 0:
            time.sleep(wait)
        _last[0] = time.time()
        t0 = time.time(); status = "ok"; data = b""
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=180) as r:
                data = r.read()
            if b"<ERROR>" in data[:2000] or b'"error"' in data[:200]:
                status = "error_in_body"
        except Exception as ex:  # network / HTTP error -> retry with back-off
            status = f"exception:{type(ex).__name__}:{str(ex)[:80]}"
        with open(LOG, "a") as f:
            f.write(f"{datetime.datetime.now().isoformat(timespec='seconds')}\t{util}\t"
                    f"{urllib.parse.urlencode({k2: v for k2, v in params.items() if k2 != 'WebEnv'})}\t"
                    f"{status}\t{len(data)}\t{time.time() - t0:.1f}\n")
        if status == "ok":
            return data
        time.sleep(3 * (k + 1))
    raise RuntimeError(f"failed: {util} {params}")


def esearch():
    x = ET.fromstring(get("esearch.fcgi", dict(db="nuccore", term=TERM, usehistory="y", retmax=0)))
    return int(x.findtext("Count")), x.findtext("WebEnv"), x.findtext("QueryKey")


def uid_list(n, webenv, qk):
    ids = []
    for s in range(0, n, 10000):
        x = ET.fromstring(get("esearch.fcgi", dict(db="nuccore", WebEnv=webenv, query_key=qk, term=TERM,
                                                   retstart=s, retmax=10000, usehistory="y")))
        ids += [i.text for i in x.find("IdList")]
    return ids


def n_fasta(p):
    return sum(1 for l in open(p) if l.startswith(">")) if p.exists() else -1


def n_gbseq(p):
    if not p.exists():
        return -1
    try:
        return len(ET.parse(p).getroot().findall("GBSeq"))
    except ET.ParseError:
        return -2


def main():
    for d in ("fasta", "gbseq"):
        (RAW / d).mkdir(parents=True, exist_ok=True)
    if not LOG.exists():
        LOG.write_text("time\tutility\tparams\tstatus\tbytes\tseconds\n")
    n, webenv, qk = esearch()
    print(f"esearch Count = {n} for: {TERM}")
    uf = E / "esearch_uids.txt"
    ids = uid_list(n, webenv, qk)
    if len(ids) != n or len(set(ids)) != n:
        sys.exit(f"UID list length {len(ids)} / unique {len(set(ids))} != Count {n}")
    if uf.exists() and uf.read_text().split() != ids:
        sys.exit("UID list differs from the saved one (database changed?); remove raw/ and esearch_uids.txt to restart")
    uf.write_text("\n".join(ids) + "\n")
    (E / "esearch_query.txt").write_text(f"db=nuccore\nterm={TERM}\ncount={n}\n"
                                         f"date={datetime.date.today().isoformat()}\n")
    nb = (n + BATCH - 1) // BATCH
    for b in range(nb):
        exp = min(BATCH, n - b * BATCH)
        pf, px = RAW / f"fasta/batch_{b:04d}.fa", RAW / f"gbseq/batch_{b:04d}.xml"
        for p, kind, cnt in ((pf, "fasta", n_fasta), (px, "gbseq", n_gbseq)):
            if cnt(p) == exp:
                continue
            prm = dict(db="nuccore", WebEnv=webenv, query_key=qk, retstart=b * BATCH, retmax=BATCH)
            prm.update(dict(rettype="fasta", retmode="text") if kind == "fasta" else dict(rettype="gb", retmode="xml"))
            for attempt in range(4):
                data = get("efetch.fcgi", prm)
                p.write_bytes(data)
                if cnt(p) == exp:
                    break
                print(f"batch {b} {kind}: {cnt(p)} != {exp}, refetch"); time.sleep(5)
                if attempt == 1:   # history session may have expired: new esearch, same UID list required
                    n2, webenv, qk = esearch()
                    if n2 != n or uid_list(n2, webenv, qk) != ids:
                        sys.exit("database changed during download")
                    prm.update(WebEnv=webenv, query_key=qk)
            else:
                sys.exit(f"batch {b} {kind} failed")
        if b % 20 == 0:
            print(f"batch {b + 1}/{nb} ok", flush=True)
    # --- assemble + verify
    acc_fa, acc_x = [], set()
    with open(E / "tsol_est.fa.tmp", "w") as out:
        for b in range(nb):
            for l in open(RAW / f"fasta/batch_{b:04d}.fa"):
                if l.startswith(">"):
                    a = l[1:].split()[0]; acc_fa.append(a); out.write(f">{a}\n")
                elif l.strip():
                    out.write(l)
    nonest = 0; gis = set()
    for b in range(nb):
        for g in ET.parse(RAW / f"gbseq/batch_{b:04d}.xml").getroot().findall("GBSeq"):
            acc_x.add(g.findtext("GBSeq_accession-version"))
            kw = [k.text for k in g.findall("GBSeq_keywords/GBKeyword")]
            nonest += "EST" not in kw
            for s in g.findall("GBSeq_other-seqids/GBSeqid"):
                if s.text.startswith("gi|"):
                    gis.add(s.text[3:])
    ok = (len(acc_fa) == n and len(set(acc_fa)) == n and set(acc_fa) == acc_x and nonest == 0
          and (not gis or gis == set(ids)))
    print(f"FASTA records {len(acc_fa)} (unique {len(set(acc_fa))}); GBSeq records {len(acc_x)}; "
          f"records without EST keyword {nonest}; GI set == esearch UIDs: {gis == set(ids)}; Count {n}; OK={ok}")
    if not ok:
        sys.exit("verification FAILED")
    Path(E / "tsol_est.fa.tmp").rename(E / "tsol_est.fa")
    (E / "fetch.done").write_text(f"{datetime.datetime.now().isoformat()}\tcount={n}\n")


if __name__ == "__main__":
    main()
