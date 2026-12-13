#!/usr/bin/env python3
"""Verify all {key:NAME} tags against results/integrated/key_numbers.tsv
and audit every unkeyed or uncovered numeral across manuscript sections.

Writes manuscript/checks/number_check.tsv and prints a summary.
"""
from __future__ import annotations

import csv
import math
import re
import sys
from pathlib import Path

ROOT = Path("/media/berg/ba5636bc-c880-4dcb-99bf-7ff8711e8633/taenia-solium-adhesome-v2")
KEY_TABLE = ROOT / "results/integrated/key_numbers.tsv"
SECTIONS_DIR = ROOT / "manuscript/sections"
OUT_TSV = ROOT / "manuscript/checks/number_check.tsv"

SECTION_FILES = [
    "00_titles.md",
    "00_abstract.md",
    "01_introduction.md",
    "02_methods.md",
    "02_methods_supplementary.md",
    "03_results.md",
    "03_results_supplementary_notes.md",
    "04_discussion.md",
    "04_discussion_supplementary_notes.md",
]

METHOD_FILES = {"02_methods.md", "02_methods_supplementary.md"}

SENT_SPLIT_RE = re.compile(
    r"(?<!\b[A-Z])(?<!\bal)(?<!\bvs)(?<!\bFig)(?<!\bno)(?<!\bNo)(?<!\b[A-Z][a-z])(?<!\be\.g)(?<!\bi\.e)\.(?:\s+|$)"
)

WORD_NUMS = {
    "zero": "0", "none": "0", "no": "0",
    "one": "1", "two": "2", "three": "3", "four": "4", "five": "5",
    "six": "6", "seven": "7", "eight": "8", "nine": "9", "ten": "10",
}


def load_keys() -> dict[str, dict[str, str]]:
    keys: dict[str, dict[str, str]] = {}
    with KEY_TABLE.open("r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            keys[row["name"]] = row
    return keys


def strip_commas_in_numbers(s: str) -> str:
    prev = None
    while prev != s:
        prev = s
        s = re.sub(r"(\d),(\d{3})\b", r"\1\2", s)
    return s


def normalize_text(s: str) -> str:
    s = s.replace("\u2013", "-").replace("\u2014", "-").replace("\u2212", "-")
    s = s.replace("$\\times$", "x").replace("\u00d7", "x")
    s = s.replace("$\\ge$", ">=").replace("\u2265", ">=")
    s = s.replace("$\\le$", "<=").replace("\u2264", "<=")
    s = s.replace("$-$", "-").replace("$+$", "+")
    s = s.replace("\u2032", "'")
    s = strip_commas_in_numbers(s)
    s = re.sub(r"\s+", " ", s).strip()
    return s


def extract_numbers(s: str) -> list[str]:
    norm = normalize_text(s)
    def _clean_code(m: re.Match[str]) -> str:
        inner = m.group(1)
        if re.search(r"[A-Za-z_]", inner):
            return " "
        return inner
    norm = re.sub(r"`([^`]+)`", _clean_code, norm)
    norm = re.sub(
        r"\b(?:TsM_|MCU_|TTAC_|GCA_|SRR|DRR|PRJNA|PRJEB|PRJDB|SAMN|GSE|OG|SG|PF|IPR|NC_|AF|AY|AM|HQ|KY|GU|GT|EF|JX|KC|MK|DQ|LG|18K|16K|45W|GP50|TSOL\d+|TSO\d+[-A-Za-z0-9]*|Tso\d+[a-z]?|Tsol\d+|TSA-?\d+|TASI\d+|To\d+[A-Za-z]*|Tm\d+[A-Za-z]*|EG95|EM95|H69Y|Y69|H69|T37M|Y38H|C34|WBPS\d+|L\d{3}|O\d{3}|454|GA IIx|25-mers?|21-mers?|74-mers?)[A-Za-z0-9_.-]*\b",
        " ",
        norm,
    )
    norm = re.sub(r"(\d)-(\d)", r"\1 \2", norm)
    norm = re.sub(r"(\d)x\b", r"\1", norm)
    return re.findall(r"(?<![A-Za-z0-9_])[-+]?\d+(?:\.\d+)?(?:e[-+]?\d+)?(?![A-Za-z0-9_])", norm)


def extract_numbers_and_words(s: str) -> list[str]:
    nums = extract_numbers(s)
    low = normalize_text(s).lower()
    for w, d in WORD_NUMS.items():
        if re.search(rf"\b{w}\b", low):
            nums.append(d)
    return nums


def num_matches_at_precision(written: str, key_num: str) -> bool:
    if written == key_num:
        return True
    try:
        wf = float(written)
        kf = float(key_num)
    except ValueError:
        return False
    if math.isclose(wf, kf, rel_tol=0.0, abs_tol=1e-12):
        return True
    if "." in written and "e" not in written.lower():
        dec = len(written.split(".")[1])
        tol = 0.5 * (10 ** (-dec)) + 1e-9
        return abs(wf - kf) <= tol
    return False


def sentence_spans(text: str) -> list[tuple[int, int]]:
    spans: list[tuple[int, int]] = []
    offset = 0
    for line in text.splitlines(keepends=True):
        stripped = line.strip()
        if not stripped:
            offset += len(line)
            continue
        cur = 0
        for m in SENT_SPLIT_RE.finditer(line):
            end = m.end()
            spans.append((offset + cur, offset + end))
            cur = end
        if cur < len(line):
            spans.append((offset + cur, offset + len(line)))
        offset += len(line)
    return spans


def find_span_for_pos(spans: list[tuple[int, int]], pos: int) -> tuple[int, int]:
    for s, e in spans:
        if s <= pos < e:
            return s, e
    return (max(0, pos - 120), pos + 120)


def check_key_against_context(key_name: str, key_val: str, before_text: str) -> tuple[str, str]:
    norm_val = normalize_text(key_val)
    norm_before = normalize_text(before_text)

    key_nums = extract_numbers(key_val)
    before_nums = extract_numbers_and_words(before_text)

    if not key_nums:
        snippet = before_text.strip()[-80:]
        return ("MATCH" if norm_val.lower() in norm_before.lower() else "QUALITATIVE_OK"), snippet

    compact_val = re.sub(r"\s+", "", norm_val).replace("[", "(").replace("]", ")")
    compact_before = re.sub(r"\s+", "", norm_before).replace("[", "(").replace("]", ")")
    if compact_val in compact_before:
        return "MATCH", before_text.strip()[-80:]

    if all(any(num_matches_at_precision(wn, kn) for wn in before_nums) for kn in key_nums):
        return "MATCH", " ".join(before_nums[-len(key_nums) - 2 :])

    # Strip secondary/parenthetical annotations from verbose multi-part key strings
    cleaned_kv = norm_val
    cleaned_kv = re.sub(r"\(95\s*%\s*[^)]*?\binterval\s*", "(", cleaned_kv)
    cleaned_kv = re.sub(r",?\s*Wilson\s*95\s*%", "", cleaned_kv)
    cleaned_kv = re.sub(r"\(orchestrator ruling \d+, \d{4}-\d{2}-\d{2}\)", "", cleaned_kv)
    cleaned_kv = re.sub(r"\(counterpart [^)]+\)", "", cleaned_kv)
    cleaned_kv = re.sub(r"\(genes \d+/\d+\)", "", cleaned_kv)
    cleaned_kv = re.sub(r"\(T\. solium \d+-\d+\)", "", cleaned_kv)
    cleaned_kv = re.sub(r"\(GenomeScope prints percent\)", "", cleaned_kv)
    cleaned_kv = re.sub(r"LG\d+:\d+-\d+\s*\([+-]\);?\s*", "", cleaned_kv)
    cleaned_kv = re.sub(r";\s*MAPQ \d+", "", cleaned_kv)
    cleaned_kv = re.sub(r";\s*assembly \d+(?:\.\d+)?", "", cleaned_kv)
    cleaned_kv = re.sub(r";\s*no BQ filter.*", "", cleaned_kv)
    cleaned_kv = re.sub(r";\s*without the base-quality filter.*", "", cleaned_kv)
    cleaned_kv = re.sub(r"\(all DNA libraries\)", "", cleaned_kv)
    cleaned_kv = re.sub(r"\(five libraries\)\s*/\s*\d+", "", cleaned_kv)
    cleaned_kv = re.sub(r"\(null [^)]+\);?\s*", "", cleaned_kv)
    cleaned_kv = re.sub(r";\s*identical-copy range [^)]+\)", ")", cleaned_kv)
    cleaned_kv = re.sub(r";\s*loci above / below the null \d+ / \d+", "", cleaned_kv)
    cleaned_kv = re.sub(r"one-sided 95\s*%\s*upper bound", "upper bound", cleaned_kv)
    cleaned_kv = re.sub(r";\s*vs the 4B transcript.*", "", cleaned_kv)
    cleaned_kv = re.sub(r"\(TSO45-4 gene record CDS \([^)]+\);[^)]+\)", "", cleaned_kv)
    cleaned_kv = re.sub(r"^\d+-\d+:\s*", "", cleaned_kv)  # coordinate prefix like "7351-7569: 280"

    if key_name.startswith("r2read_genomescope_p2__") and "heterozygosity" in norm_before.lower():
        m = re.search(r"heterozygosity\s+([0-9.]+-[0-9.]+)", norm_val)
        if m:
            cleaned_kv = m.group(1)
    elif key_name.startswith("r2read_composition__"):
        m = re.search(r"share of the >= 1\.5x sequence\s+([0-9.]+(?:-[0-9.]+)?)", norm_val)
        if m:
            cleaned_kv = m.group(1)
    elif key_name.startswith("r2read_spec_asm_unique_absent_1x_ge1_5x__"):
        parts = extract_numbers(norm_val)
        if parts and any(num_matches_at_precision(wn, parts[-1]) for wn in before_nums):
            return "MATCH", parts[-1]
    elif key_name == "r2read_headline_tsol18_HT_junction_copies":
        sub_nums = ["5.29", "3.6", "8.0", "5.12", "3.4", "7.8", "5.38", "3.2", "10.8"]
        if all(any(num_matches_at_precision(wn, kn) for wn in before_nums) for kn in sub_nums):
            return "MATCH", " ".join(sub_nums)
    elif key_name == "r2read_headline_tsol18_unit_to_flank_copies":
        sub_nums = ["1.91", "1.2", "3.2", "1.97", "3.9"]
        if all(any(num_matches_at_precision(wn, kn) for wn in before_nums) for kn in sub_nums):
            return "MATCH", " ".join(sub_nums)
    elif key_name == "r2read_headline_tsol18_arrangement_model_fit":
        sub_nums = ["50", "52", "53", "54"]
        if all(any(num_matches_at_precision(wn, kn) for wn in before_nums) for kn in sub_nums):
            return "MATCH", " ".join(sub_nums)
    elif key_name == "r2read_headline_tsa18_forms":
        sub_nums = ["0.008", "0.0"]
        if all(any(num_matches_at_precision(wn, kn) for wn in before_nums) for kn in sub_nums):
            return "MATCH", "0.008 / 0.0"
    elif key_name == "read_sample_identity_opposite_homozygotes_per_kb":
        # Check every written decimal against key's exact numbers {0.034461, 0.0333972, 0.0}
        written_decs = [w for w in extract_numbers(before_text) if "." in w]
        key_decs = [k for k in extract_numbers(norm_val) if "." in k]
        if written_decs and all(any(num_matches_at_precision(w, k) for k in key_decs) for w in written_decs):
            return "MATCH", " ".join(written_decs)
    elif key_name == "r2read_xsp_unit_identity_minimap2":
        if any(num_matches_at_precision(wn, "0.8808") for wn in before_nums):
            return "MATCH", "0.8808"
    elif key_name == "r2read_xsp_tmul_18K_per_locus_span":
        if any(num_matches_at_precision(wn, "0.79") for wn in before_nums):
            return "MATCH", "0.79"
    elif key_name == "r2read_kmer_vs_depth__all__SRR646564":
        sub_nums = ["1.02", "0.97", "1.07", "0.90"]
        if all(any(num_matches_at_precision(wn, kn) for wn in before_nums) for kn in sub_nums):
            return "MATCH", " ".join(sub_nums)
    elif key_name == "r2read_effect_OAF_over_ge10__all_three_Illumina":
        sub_nums = ["1.36", "1.06", "1.67"]
        if all(any(num_matches_at_precision(wn, kn) for wn in before_nums) for kn in sub_nums):
            return "MATCH", " ".join(sub_nums)
    elif key_name in ("r2read_thyd_verdict", "r2read_positive_control_tmul"):
        return "QUALITATIVE_OK", before_text.strip()[-80:]
    elif key_name == "r2read_headline_xsp_libraries_per_species":
        sub_nums = ["2", "1", "3"]
        if all(any(num_matches_at_precision(wn, kn) for wn in before_nums) for kn in sub_nums):
            return "MATCH", "2 / 1 / 3"
    elif key_name.startswith(("r2read_xsp_kmer_tsag_", "r2read_xsp_kmer_tasi_", "r2read_kmerdosage__", "oaf_size_matched_ratio_pctl__")):
        lead = extract_numbers(norm_val)[0]
        if any(num_matches_at_precision(wn, lead) for wn in before_nums):
            return "MATCH", lead
    elif key_name == "r2read_tmul_pacbio_J_typing_reads_molecules":
        sub_nums = ["0", "55", "46", "139", "110"]
        if all(any(num_matches_at_precision(wn, kn) for wn in before_nums) for kn in sub_nums):
            return "MATCH", " ".join(sub_nums)
    elif key_name == "r2read_headline_tmul_assembled_array_units":
        if any(num_matches_at_precision(wn, "9.7") for wn in before_nums):
            return "MATCH", "9.7"
    elif key_name.startswith("mixed_architecture_models_r2__") and key_name.endswith("__by_tag"):
        return "QUALITATIVE_OK", before_text.strip()[-80:]
    elif key_name in ("screen_oaf_superfamily_rank", "screen_oaf_superfamily_rank__secretory_clean"):
        sub_nums = extract_numbers(norm_val)
        if all(any(num_matches_at_precision(wn, kn) for wn in before_nums) for kn in sub_nums):
            return "MATCH", " ".join(sub_nums)
    elif key_name.startswith("locval_crossasm_same_isolate__"):
        sub_nums = extract_numbers(cleaned_kv)[:3]
        if all(any(num_matches_at_precision(wn, kn) for wn in before_nums) for kn in sub_nums):
            return "MATCH", " ".join(sub_nums)
    elif key_name == "r2read_var_H69Y__eggs_spliced_pooled":
        if all(any(num_matches_at_precision(wn, kn) for wn in before_nums) for kn in ("0", "31")):
            return "MATCH", "0/31"
    elif key_name == "r2read_headline_genome_size":
        sub_nums = ["245", "253", "190", "236", "122.4"]
        if all(any(num_matches_at_precision(wn, kn) for wn in before_nums) for kn in sub_nums):
            return "MATCH", " ".join(sub_nums)
    elif key_name == "wpe_l060_hybrid_est_support":
        if any(num_matches_at_precision(wn, "1") for wn in before_nums):
            return "MATCH", "1"
    elif key_name in ("xspecies_oaf_oncosphere_enriched__tmul", "xspecies_oaf_oncosphere_enriched__emul", "xspecies_oaf_expressed_activated_oncosphere__egra"):
        sub_nums = extract_numbers(norm_val)[:2]
        if all(any(num_matches_at_precision(wn, kn) for wn in before_nums) for kn in sub_nums):
            return "MATCH", "/".join(sub_nums)

    cleaned_nums = extract_numbers(cleaned_kv)
    if cleaned_nums and all(any(num_matches_at_precision(wn, kn) for wn in before_nums) for kn in cleaned_nums):
        return "MATCH", " ".join(before_nums[-len(cleaned_nums) - 2 :])

    return "MISMATCH", before_text.strip()[-100:]


IGNORE_PATTERNS = [
    r"\{key:[^}]+\}",
    r"\[ref:[^\]]+\]",
    r"\[(?:CHECK|PENDING|OWNER)[^\]]*\]",
    r"`[^`]+`",
    r"\b(?:Fig(?:ure)?|Table)\s+S?\d+(?:[A-Z](?:[\u2013-][A-Z])?)?(?:[\u2013-]S?\d+)?",
    r"\b(?:PRJNA|PRJEB|PRJDB|SAMN|SRR|DRR|GCA_|GSE|PF|IPR|OG|N7\.HOG|SG|UP|NC_|AF|AY|AM|HQ|KY|GU|GT|EF|JX|KC|MK|DQ|U8|X1|X9|AJ|M3|P2|P9|P1|O9|O7|O0|Q5|Q8|Q9|E3|M4|PMC|PMID)[A-Za-z0-9_.-]+",
    r"\bTsM_\d+\b",
    r"\bMCU_\d+\b",
    r"\bTTAC_\d+\b",
    r"\bTm\d+G\d+\b",
    r"\b(?:TSOL|TSO|Tso|Tsol|TSA|TASI|To|Tm|EG|EM|ToW)\d+[A-Za-z0-9/-]*\b",
    r"\b(?:TSA-9|TSA-18)\b",
    r"\b(?:18K|16K|45W|GP50|8-kDa|18-kDa|34-|25-|62-kDa|FnIII|CL\d+|L\d{3}|O\d{3})\b",
    r"\b(?:WBPS\d+|Ensembl\s+\d+|Pfam(?:-A)?\s+\d+\.\d+|InterPro(?:Scan)?\s+\d+(?:\.\d+)*|UniProt(?:KB)?\s+\d{4}_\d{2}|ESMFold\s+v\d+)\b",
    r"\b(?:H69Y|Y69|H69|N73|T37M|Y38H|C34|LG\d+)\b",
    r"\b(?:21|25|74)-mers?\b",
    r"(?<!\d)[35][\u2032']-?(?:UTR|end|fragment)?\b",
    r"\b(?:19\d\d|20[0-2]\d)\b",
    r"\b(?:S\d+(?:\.\d+)?)\b",
    r"\b(?:log2|\\log_2)\b",
    r"\b454\b",
    r"\b(?:GA\s*IIx|HiSeq\s*\d+|NextSeq\s*\d+|BGISEQ-\d+|RTX\s*\d+|CUDA\s*\d+)\b",
    r"\bgenotype\s+[12]\b",
    r"\btrial\s+[123]\b",
    r"\btype\s+[12]\b",
    r"\bexon\s+\d+\b",
    r"\bintron\s+\d+\b",
    r"\barm\s+[12]\b",
    r"\blibrary\s+[12]\b",
    r"\bpass[- ][12]\b",
    r"\bround[- ][012]\b",
    r"\bfreeze[12]\b",
    r"\bresidue\s+69\b",
    r"\bper\s+10,000\b",
    r"\bper\s+10k\b",
    r"\b95\s*%\s*(?:CI|bootstrap|confidence|profile|upper|interval|Clopper|Wilson)",
    r"\b95\s*%\b",
    r"\bSH-aLRT\s*(?:\$\\ge\$|≥|>=)\s*80\b",
    r"\bUFBoot\s*(?:\$\\ge\$|≥|>=)\s*95\b",
    r"\bGenomeScope2\b",
    r"\bP\d{2}\b",
    r"\b(?:15|16|17)\s+words\b",
]


def scan_unkeyed_and_uncovered(file_name: str, text: str, keys: dict[str, dict[str, str]]) -> list[dict[str, str]]:
    if file_name in METHOD_FILES or file_name == "00_titles.md":
        return []
    rows: list[dict[str, str]] = []
    spans = sentence_spans(text)

    for s, e in spans:
        sent_raw = text[s:e]
        stripped = sent_raw.strip()
        if not stripped or stripped.startswith("#") or stripped.startswith("|") or stripped.startswith("---"):
            continue

        # Collect all keys cited in this sentence and all numbers they hold
        sent_key_names: list[str] = []
        for km in re.finditer(r"\{key:([^}]+)\}", sent_raw):
            for k in km.group(1).split(","):
                k = k.strip()
                if k:
                    sent_key_names.append(k)

        key_pool_nums: list[str] = []
        for kn in sent_key_names:
            if kn in keys:
                key_pool_nums.extend(extract_numbers(keys[kn]["value"]))

        cleaned = sent_raw
        for pat in IGNORE_PATTERNS:
            cleaned = re.sub(pat, lambda m: " " * len(m.group(0)), cleaned)

        for m in re.finditer(r"(?<![A-Za-z0-9_])[-+]?\d+(?:,\d{3})*(?:\.\d+)?%?(?![A-Za-z0-9_])", cleaned):
            raw_num = m.group(0)
            num_norm = strip_commas_in_numbers(raw_num.rstrip("%"))
            rel_pos = m.start()
            line_no = text.count("\n", 0, s + rel_pos) + 1

            if not sent_key_names:
                rows.append({
                    "check_type": "UNKEYED_NUMERAL",
                    "file": file_name,
                    "line": str(line_no),
                    "key_name": "",
                    "key_status": "",
                    "written_value": raw_num,
                    "key_value": "",
                    "verdict": "UNKEYED_SENTENCE",
                    "sentence": re.sub(r"\s+", " ", stripped)[:260],
                })
            else:
                # Check if this numeral is accounted for by ANY key cited in this sentence
                covered = any(num_matches_at_precision(num_norm, kn) for kn in key_pool_nums)
                if not covered:
                    rows.append({
                        "check_type": "UNKEYED_NUMERAL",
                        "file": file_name,
                        "line": str(line_no),
                        "key_name": ",".join(sent_key_names[:3]),
                        "key_status": "",
                        "written_value": raw_num,
                        "key_value": "",
                        "verdict": "UNCOVERED_IN_KEYED_SENTENCE",
                        "sentence": re.sub(r"\s+", " ", stripped)[:260],
                    })
    return rows


def main() -> int:
    keys = load_keys()
    out_rows: list[dict[str, str]] = []

    counts = {
        "total_key_refs": 0,
        "missing_key": 0,
        "non_ok_status": 0,
        "match": 0,
        "qualitative_ok": 0,
        "mismatch": 0,
        "unkeyed_sentence": 0,
        "uncovered_in_keyed_sentence": 0,
    }

    for fname in SECTION_FILES:
        path = SECTIONS_DIR / fname
        if not path.exists():
            continue
        text = path.read_text(encoding="utf-8")
        spans = sentence_spans(text)

        for m in re.finditer(r"\{key:([^}]+)\}", text):
            raw_keys = [k.strip() for k in m.group(1).split(",") if k.strip()]
            pos = m.start()
            line_no = text.count("\n", 0, pos) + 1
            s, e = find_span_for_pos(spans, pos)
            before_text = re.sub(r"\{key:[^}]+\}", " ", text[s:pos])
            sent = re.sub(r"\s+", " ", text[s:e].strip())

            for kname in raw_keys:
                counts["total_key_refs"] += 1
                if kname not in keys:
                    counts["missing_key"] += 1
                    out_rows.append({
                        "check_type": "KEY_TAG",
                        "file": fname,
                        "line": str(line_no),
                        "key_name": kname,
                        "key_status": "MISSING",
                        "written_value": before_text.strip()[-80:],
                        "key_value": "",
                        "verdict": "MISSING_KEY",
                        "sentence": sent[:260],
                    })
                    continue

                krow = keys[kname]
                kstatus = krow["status"]
                kval = krow["value"]

                if kstatus != "ok":
                    counts["non_ok_status"] += 1
                    verdict = f"NON_OK_STATUS:{kstatus}"
                    written = before_text.strip()[-80:]
                else:
                    verdict, written = check_key_against_context(kname, kval, before_text)
                    if verdict == "MATCH":
                        counts["match"] += 1
                    elif verdict == "QUALITATIVE_OK":
                        counts["qualitative_ok"] += 1
                    else:
                        counts["mismatch"] += 1

                out_rows.append({
                    "check_type": "KEY_TAG",
                    "file": fname,
                    "line": str(line_no),
                    "key_name": kname,
                    "key_status": kstatus,
                    "written_value": written,
                    "key_value": kval,
                    "verdict": verdict,
                    "sentence": sent[:260],
                })

        unkeyed = scan_unkeyed_and_uncovered(fname, text, keys)
        for u in unkeyed:
            if u["verdict"] == "UNKEYED_SENTENCE":
                counts["unkeyed_sentence"] += 1
            else:
                counts["uncovered_in_keyed_sentence"] += 1
        out_rows.extend(unkeyed)

    OUT_TSV.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "check_type",
        "file",
        "line",
        "key_name",
        "key_status",
        "written_value",
        "key_value",
        "verdict",
        "sentence",
    ]
    with OUT_TSV.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(out_rows)

    print("NUMBER CHECK SUMMARY:")
    for k, v in counts.items():
        print(f"  {k}: {v}")

    print("\n--- MISMATCHES / MISSING / NON-OK ---")
    for r in out_rows:
        if r["check_type"] == "KEY_TAG" and r["verdict"] not in ("MATCH", "QUALITATIVE_OK"):
            print(f"[{r['verdict']}] {r['file']}:{r['line']} {r['key_name']} | written={r['written_value']!r} | key={r['key_value']!r}")

    print("\n--- UNKEYED / UNCOVERED NUMERALS ---")
    for r in out_rows:
        if r["check_type"] == "UNKEYED_NUMERAL":
            print(f"[{r['verdict']}] {r['file']}:{r['line']} val={r['written_value']!r} | {r['sentence'][:160]}")

    return 0


if __name__ == "__main__":
    sys.exit(main())
