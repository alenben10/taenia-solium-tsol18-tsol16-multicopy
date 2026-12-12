#!/usr/bin/env python3
"""envs/: one copy of every conda environment spec + explicit lock, with drift checks (review point R3-03).

    python workflow/repo_tools/sync_envs.py --check     # envs/ copies vs module sources, locks vs live envs
    python workflow/repo_tools/sync_envs.py --write     # (re)copy module specs/locks into envs/, generate missing
                                                        # locks READ-ONLY from the live env, write envs/environments.tsv
Exit status of --check: 0 = no drift; 1 = drift (a copy differs from its module source, or a lock differs from the
live environment); 2 = usage/environment error. Only read-only conda queries are used (`conda list -n ENV
--explicit --md5`, `conda list -n ENV`); no environment is created, modified or activated.

Uniform names in envs/:
  <env>.yml               copy of the module's spec file (the file `conda env create -f` uses)
  <env>.explicit.txt      copy of the module's explicit lock (conda list --explicit), or generated if none exists
  <env>.explicit_md5.txt  generated from the live env with --md5 where the module lock has no md5 sums
  <env>.pip.txt           pip packages (copy of the module's pip freeze, or generated from `conda list` pypi rows)
  <env>.lock.yml          copy of the module's `conda env export` lock, where one exists
"""
from __future__ import annotations

import argparse
import hashlib
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
ENVS = REPO / "envs"

# env -> module sources (repo-relative; None = none exists), key tools, stages
SPEC = {
    "adhesome": dict(yml="workflow/00_env/environment.yml", explicit="workflow/00_env/environment.explicit.txt",
                     lock="workflow/00_env/environment.lock.yml", pip=None,
                     tools=["python", "mmseqs2", "hmmer", "diamond", "orthofinder", "blast", "iqtree", "mafft",
                            "miniprot", "compleasm", "muscle", "aria2", "pandas"],
                     stages="01_data 02_library 03_search 04_loci 05_domains 07_run 08_adhesome 08b_outgroups "
                            "09_orthology 10_antigen_family 11_integration 14_host_interface"),
    "adhesome-quant": dict(yml="workflow/06_expression/environment.yml",
                           explicit="workflow/06_expression/environment.explicit.txt",
                           lock="workflow/06_expression/environment.lock.yml", pip=None,
                           tools=["python", "salmon", "fastp", "hisat2", "samtools", "sra-tools", "minimap2", "aria2",
                                  "r-base", "bioconductor-deseq2", "bioconductor-tximport"],
                           stages="06_expression 13_xspecies_expression (08_adhesome: aria2c)"),
    "adhesome-ipr": dict(yml="workflow/08_adhesome/env_adhesome-ipr.yml",
                         explicit="workflow/08_adhesome/env_adhesome-ipr.explicit.txt", lock=None, pip=None,
                         tools=["python", "openjdk", "perl"], stages="08_adhesome (InterProScan)"),
    "adhesome-deepsig": dict(yml="workflow/08_adhesome/env_adhesome-deepsig.yml",
                             explicit="workflow/08_adhesome/env_adhesome-deepsig.explicit.txt", lock=None, pip=None,
                             tools=["python", "deepsig", "tensorflow", "biopython"],
                             stages="08_adhesome (DeepSig, PredGPI) 10_antigen_family (09_protein_features)"),
    "adhesome-tmbed": dict(yml="workflow/08_adhesome/env_adhesome-tmbed.yml",
                           explicit="workflow/08_adhesome/env_adhesome-tmbed.explicit.txt", lock=None,
                           pip="workflow/08_adhesome/env_adhesome-tmbed.pip_freeze.txt",
                           tools=["python", "tmbed", "torch", "transformers"], stages="08_adhesome (TMbed)"),
    "adhesome-ortho": dict(yml="workflow/09_orthology/environment.adhesome-ortho.yml", explicit=None, lock=None,
                           pip=None, tools=["cafe"], stages="09_orthology (CAFE5)"),
    "adhesome-antigen": dict(yml="workflow/10_antigen_family/environment.yml",
                             explicit="workflow/10_antigen_family/environment.explicit.txt",
                             lock="workflow/10_antigen_family/environment.lock.yml", pip=None,
                             tools=["python", "hisat2", "samtools", "minimap2", "stringtie", "emboss", "paml",
                                    "hhsuite", "muscle", "bedtools"],
                             stages="10_antigen_family (11_integration, 14_host_interface: minimap2/samtools leaks)"),
    "adhesome-reads": dict(yml="workflow/12_reads/environment.yml",
                           explicit="workflow/12_reads/environment.explicit.txt",
                           lock="workflow/12_reads/environment.lock.yml", pip=None,
                           tools=["python", "bwa-mem2", "samtools", "mosdepth", "bcftools", "minimap2", "sra-tools"],
                           stages="12_reads (provisional, added in round 1)"),
}


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def conda_exe() -> str | None:
    return os.environ.get("CONDA_EXE") or shutil.which("conda")


def conda_out(args: list[str]) -> str | None:
    exe = conda_exe()
    if not exe:
        return None
    try:
        p = subprocess.run([exe, *args], capture_output=True, text=True, timeout=300)
    except (OSError, subprocess.TimeoutExpired):
        return None
    return p.stdout if p.returncode == 0 else None


def explicit_urls(text: str) -> set[str]:
    return {ln.split("#")[0].strip() for ln in text.splitlines() if ln.startswith("http")}


def has_md5(text: str) -> bool:
    return bool(re.search(r"^http\S+#[0-9a-f]{32}", text, re.M))


def pypi_rows(list_text: str) -> list[str]:
    out = []
    for ln in list_text.splitlines():
        f = ln.split()
        if len(f) >= 4 and f[-1] == "pypi" and not ln.startswith("#"):
            out.append(f"{f[0]}=={f[1]}")
    return sorted(out, key=str.lower)


def pip_set(text: str) -> set[str]:
    """Normalised pip packages: `name==version`; VCS installs (`name @ git+...`) count by name only; `name @ file://`
    entries are conda-managed packages that pip also lists and are ignored."""
    s = set()
    for ln in text.splitlines():
        ln = ln.strip()
        if not ln or ln.startswith("#"):
            continue
        if " @ " in ln:
            n, url = ln.split(" @ ", 1)
            if not url.startswith("file://"):
                s.add(n.strip().lower().replace("_", "-"))
        elif "==" in ln:
            n, v = ln.split("==", 1)
            s.add(f"{n.lower().replace('_', '-')}=={v}")
    return s


def pip_equal(freeze_text: str, live_rows: list[str]) -> bool:
    a, b = pip_set(freeze_text), pip_set("\n".join(live_rows))
    names_a = {x.split("==")[0] for x in a}
    # a VCS install in the freeze matches the same package (any version) in the live list
    b = {x for x in b if not ("==" in x and x.split("==")[0] in a)} | (a & names_a)
    return a == b


def versions(list_text: str, tools: list[str]) -> str:
    have = {}
    for ln in list_text.splitlines():
        f = ln.split()
        if len(f) >= 2 and not ln.startswith("#"):
            have.setdefault(f[0], f[1])
    return ", ".join(f"{t} {have[t]}" for t in tools if t in have)


def channels_of(yml: Path) -> str:
    chans, on = [], False
    for ln in yml.read_text().splitlines():
        if ln.startswith("channels:"):
            on = True
            continue
        if on:
            m = re.match(r"\s+-\s*(\S+)", ln)
            if m:
                chans.append(m.group(1))
            elif ln.strip() and not ln.startswith(" "):
                break
    return ",".join(chans)


def write(args) -> int:
    ENVS.mkdir(exist_ok=True)
    rows = []
    for env, s in SPEC.items():
        live_explicit = conda_out(["list", "-n", env, "--explicit", "--md5"])
        live_list = conda_out(["list", "-n", env])
        if live_explicit is None or live_list is None:
            print(f"error: cannot query conda env {env}", file=sys.stderr)
            return 2
        files = {}
        for kind, suffix in (("yml", ".yml"), ("explicit", ".explicit.txt"), ("lock", ".lock.yml"), ("pip", ".pip.txt")):
            src = s.get(kind)
            dst = ENVS / f"{env}{suffix}"
            if src and (REPO / src).is_file():
                shutil.copyfile(REPO / src, dst)
                files[kind] = (dst, src, sha256(REPO / src))
        if "explicit" not in files:  # generate read-only from the live env
            dst = ENVS / f"{env}.explicit.txt"
            dst.write_text(f"# generated by workflow/repo_tools/sync_envs.py --write from the live env '{env}' "
                           f"(conda list -n {env} --explicit --md5); no module lock existed\n" + live_explicit)
            files["explicit"] = (dst, "(generated from live env)", "")
        md5_file = ""
        if not has_md5(files["explicit"][0].read_text()):
            dst = ENVS / f"{env}.explicit_md5.txt"
            dst.write_text(f"# generated by workflow/repo_tools/sync_envs.py --write from the live env '{env}' "
                           f"(conda list -n {env} --explicit --md5)\n" + live_explicit)
            md5_file = dst.name
        pyp = pypi_rows(live_list)
        if pyp and "pip" not in files:
            dst = ENVS / f"{env}.pip.txt"
            dst.write_text(f"# pip packages of env '{env}' from `conda list -n {env}` (channel pypi)\n" + "\n".join(pyp) + "\n")
            files["pip"] = (dst, "(generated from live env)", "")
        lock_urls = explicit_urls(files["explicit"][0].read_text())
        live_urls = explicit_urls(live_explicit)
        same = lock_urls == live_urls
        pip_same = ""
        if "pip" in files:
            pip_same = "yes" if pip_equal(files["pip"][0].read_text(), pyp) else "NO"
        py = re.search(r"^python\s+(\S+)", live_list, re.M)
        rows.append(dict(
            env=env, spec_file=f"envs/{files['yml'][0].name}", lock_file=f"envs/{files['explicit'][0].name}",
            lock_md5_file=f"envs/{md5_file}" if md5_file else ("(lock has md5)" if has_md5(files["explicit"][0].read_text()) else ""),
            pip_file=f"envs/{files['pip'][0].name}" if "pip" in files else "",
            export_lock_file=f"envs/{files['lock'][0].name}" if "lock" in files else "",
            spec_source=files["yml"][1], spec_source_sha256=files["yml"][2],
            lock_source=files["explicit"][1], lock_source_sha256=files["explicit"][2],
            pip_source=files["pip"][1] if "pip" in files else "", pip_source_sha256=files["pip"][2] if "pip" in files else "",
            export_lock_source=files["lock"][1] if "lock" in files else "",
            export_lock_source_sha256=files["lock"][2] if "lock" in files else "",
            channels=channels_of(files["yml"][0]),
            python=py.group(1) if py else "(none)", key_tools=versions(live_list, s["tools"]), stages=s["stages"],
            n_packages_conda=len(live_urls), n_packages_pip=len(pyp),
            lock_equals_live=("yes" if same else f"NO (+{len(live_urls - lock_urls)} live-only, -{len(lock_urls - live_urls)} lock-only)"),
            pip_equals_live=pip_same,
        ))
    cols = list(rows[0].keys())
    with open(ENVS / "environments.tsv", "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")
    print(f"wrote envs/ ({len(rows)} environments) and envs/environments.tsv")
    return 0


def check(args) -> int:
    tsv = ENVS / "environments.tsv"
    if not tsv.is_file():
        print("error: envs/environments.tsv missing (run --write)", file=sys.stderr)
        return 2
    lines = tsv.read_text().splitlines()
    cols = lines[0].split("\t")
    drift = 0
    print("env\tcheck\tresult")
    for ln in lines[1:]:
        r = dict(zip(cols, ln.split("\t")))
        env = r["env"]
        # 1. envs/ copies vs their module sources (byte-identical)
        for f, src in (("spec_file", "spec_source"), ("lock_file", "lock_source"), ("pip_file", "pip_source"),
                       ("export_lock_file", "export_lock_source")):
            if not r.get(f) or not r.get(src) or r[src].startswith("("):
                continue
            a, b = REPO / r[f], REPO / r[src]
            if not b.is_file():
                print(f"{env}\t{r[f]} vs {r[src]}\tDRIFT: module source missing")
                drift += 1
            elif not a.is_file() or sha256(a) != sha256(b):
                print(f"{env}\t{r[f]} vs {r[src]}\tDRIFT: copy differs from module source")
                drift += 1
            else:
                print(f"{env}\t{r[f]} == {r[src]}\tok")
        # 2. lock vs live env
        if args.no_live:
            continue
        live = conda_out(["list", "-n", env, "--explicit", "--md5"])
        if live is None:
            print(f"{env}\tlive env\tDRIFT: env not found / conda not available")
            drift += 1
            continue
        lock = explicit_urls((REPO / r["lock_file"]).read_text())
        lv = explicit_urls(live)
        if lock == lv:
            print(f"{env}\t{r['lock_file']} vs live env ({len(lv)} pkgs)\tok")
        else:
            print(f"{env}\t{r['lock_file']} vs live env\tDRIFT: +{len(lv - lock)} live-only, -{len(lock - lv)} lock-only: "
                  f"{', '.join(sorted(u.rsplit('/', 1)[-1] for u in (lv ^ lock))[:6])}")
            drift += 1
        if r.get("pip_file"):
            lst = conda_out(["list", "-n", env]) or ""
            if pip_equal((REPO / r["pip_file"]).read_text(), pypi_rows(lst)):
                print(f"{env}\t{r['pip_file']} vs live pip packages\tok")
            else:
                print(f"{env}\t{r['pip_file']} vs live pip packages\tDRIFT")
                drift += 1
    print(f"# {drift} drift finding(s)")
    return 1 if drift else 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--check", action="store_true")
    g.add_argument("--write", action="store_true")
    ap.add_argument("--no-live", action="store_true", help="--check: skip the comparison with the live envs")
    a = ap.parse_args(argv)
    return write(a) if a.write else check(a)


if __name__ == "__main__":
    sys.exit(main())
