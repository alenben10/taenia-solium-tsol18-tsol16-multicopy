"""Minimal reader for MMseqs2 DBs (stdlib only); random access by key.

<db>.index: key<TAB>offset<TAB>length (length includes the trailing NUL); data in <db> or <db>.0..N
(virtually concatenated). Copied/adapted from workflow/03_search/lib/search_tools.py (MMseqsDB).
"""
import os


class MMseqsDB:
    def __init__(self, prefix, keys=None):
        self.prefix = prefix
        if os.path.exists(prefix):
            self.files = [prefix]
        else:
            self.files = []
            i = 0
            while os.path.exists(f"{prefix}.{i}"):
                self.files.append(f"{prefix}.{i}")
                i += 1
            if not self.files:
                raise FileNotFoundError(f"no data file for MMseqs DB {prefix}")
        self.sizes = [os.path.getsize(f) for f in self.files]
        self.idx = {}
        want = set(keys) if keys is not None else None
        with open(prefix + ".index") as fh:
            for line in fh:
                k, off, ln = line.split("\t")
                k = int(k)
                if want is None or k in want:
                    self.idx[k] = (int(off), int(ln))
        self._fhs = [open(f, "rb") for f in self.files]

    def _read(self, off, ln):
        for fh, sz in zip(self._fhs, self.sizes):
            if off < sz:
                fh.seek(off)
                return fh.read(ln)
            off -= sz
        raise IndexError(off)

    def get(self, key):
        """payload bytes without trailing NUL, or None if the key is absent."""
        if key not in self.idx:
            return None
        off, ln = self.idx[key]
        return self._read(off, ln).rstrip(b"\0") if ln > 1 else b""

    def lines(self, key):
        p = self.get(key)
        if not p:
            return []
        return [l.decode() for l in p.split(b"\n") if l]

    def keys(self):
        return list(self.idx)

    def close(self):
        for fh in self._fhs:
            fh.close()


# ORF-level alignment record (align -a, alignment-output-mode 0):
# target bits seqid evalue qstart qend qlen tstart tend tlen backtrace
def parse_aln(line):
    f = line.split("\t")
    return {"target": int(f[0]), "bits": int(f[1]), "seqid": float(f[2]), "evalue": float(f[3]),
            "qstart": int(f[4]), "qend": int(f[5]), "qlen": int(f[6]), "tstart": int(f[7]),
            "tend": int(f[8]), "tlen": int(f[9]), "cigar": f[10] if len(f) > 10 else "", "raw": line}


def hsp_key(r):
    return (r["target"], r["qstart"], r["qend"], r["tstart"], r["tend"])
