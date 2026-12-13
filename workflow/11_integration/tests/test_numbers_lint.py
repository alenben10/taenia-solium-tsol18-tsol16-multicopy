"""Numbers lint (R3-27): spec reviews/round1/implementation/spec_integration_items.md, R3-27 table (e).

`test_template_is_clean` runs the lint on the REAL template and allow-list (finalised in integration phase 3: the
round-1 template has no result literal). The tests at the end check the RENDERED results/integrated/SYNTHESIS.md:
wording rules (nomenclature_wording_rules.tsv) outside the claims-withdrawn section, and that keys of status
`withdrawn` appear only in the claims-withdrawn and old -> new sections. All other tests use synthetic inputs."""
import importlib.util
import sys
from pathlib import Path

import pandas as pd
import pytest

D = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(D))
import numbers_lint as nl  # noqa: E402

HEADER = "id\tclass\tpattern\treason\n"


def allow(tmp_path, rows, name="allow.tsv"):
    p = tmp_path / name
    p.write_text(HEADER + "".join("\t".join(r) + "\n" for r in rows))
    return p


def lit(text, rows=(), tmp_path=None, **kw):
    a = nl.load_allowlist(allow(tmp_path, rows)) if rows else []
    return nl.lint(text, a, **kw)


def test_template_is_clean():
    found = nl.lint_file(D / "synthesis_template.md", D / "numbers_lint_allowlist.tsv", forbid_stats=True)
    assert found == [], f"{len(found)} literal(s), first: {[f.format() for f in found[:5]]}"


def test_placeholders_exempt():
    assert nl.lint("{{a}} genes and {{TABLE:tier1}}") == []


def test_placeholder_regex_shared_with_renderer():
    src = (D / "10_render_synthesis.py").read_text()
    assert "nl.PLACEHOLDER_RX" in src and r'r"\{\{([^}]+)\}\}"' not in src


def test_identifiers_exempt():
    assert nl.lint("TsM_000390400 PF20805 GCA_001870725.1 WBPS19 metazoa_odb12 log2 F2 C05 2026_04") == []


def test_paths_code_urls_exempt():
    assert nl.lint("`results/x_2.tsv` and https://x.org/a/123 and [t](results/x_2.tsv)") == []


def test_heading_and_list_numbers_exempt():
    assert nl.lint("## 3. Findings\n1. **Claim**") == []


def test_digit_kinds():
    f = nl.lint("13x larger, 8kb away, 2.5× smaller, -0.26, 1e-5, ~29 % over 126 aa")
    assert [x.literal for x in f] == ["13x", "8", "2.5×", "-0.26", "1e-5", "~29 %", "126"]
    assert {x.kind for x in f} == {"digit"}


def test_range_ratio():
    f = nl.lint("56–86 %, 7,896/7,896, 8 to 24")
    assert [x.kind for x in f] == ["range", "ratio", "range"]


def test_number_words():
    f = nl.lint("Two of the 14")
    assert [(x.literal, x.kind) for x in f] == [("Two", "word"), ("14", "digit")]


def test_code_number():
    f = nl.lint("`0.051`")
    assert len(f) == 1 and f[0].kind == "code_number"


def test_allowlist_exempts_in_context_only(tmp_path):
    f = lit("E ≤ 1e-5 and 1e-5", [("A1", "method_threshold", r"\bE ≤ 1e-5\b", "cut-off")], tmp_path)
    assert len(f) == 1 and f[0].literal == "1e-5" and f[0].col == 14


def test_allowlist_rejects_bare_number(tmp_path):
    with pytest.raises(ValueError):
        lit("q is 0.051 here", [("A1", "method_threshold", r"0\.051", "x")], tmp_path)


def test_allowlist_rejects_bare_number_found_only_in_text(tmp_path):
    # a pattern that passes the static probe but matches a bare number in the text
    p = allow(tmp_path, [("A1", "unit", r"(?<= )4\.25(?= )", "x")])
    with pytest.raises(nl.AllowlistError):
        nl.lint("value 4.25 here", nl.load_allowlist(p))


def test_allowlist_rejects_result_class(tmp_path):
    with pytest.raises(nl.AllowlistError):
        nl.load_allowlist(allow(tmp_path, [("A1", "result", r"\bwe found 17\b", "x")]))


def test_allowlist_rejects_empty_reason(tmp_path):
    with pytest.raises(nl.AllowlistError):
        nl.load_allowlist(allow(tmp_path, [("A1", "unit", r"\bper 10k\b", " ")]))


def test_unused_allowlist_row_fails(tmp_path):
    with pytest.raises(nl.AllowlistError):
        lit("nothing numeric here", [("A1", "unit", r"\bper 10k\b", "unit")], tmp_path)


def test_stat_symbols():
    f = nl.lint("BH q = {{oaf_mwu_bh_q}}, z = {{x}} and {{adhesome_z_tsol__strict}}")
    kinds = sorted(x.kind for x in f)
    assert kinds.count("stat_symbol") == 2 and kinds.count("stat_key") == 2


def test_stat_symbols_forbidden_by_default():
    assert [x.kind for x in nl.lint("p = {{a}}")] == ["stat_symbol"]
    assert nl.lint("p = {{a}}", forbid_stats=False) == []


def test_cli_exit_codes(tmp_path):
    t = tmp_path / "t.md"
    a = allow(tmp_path, [("A1", "unit", r"\bper 10k\b", "unit")])
    t.write_text("rate per 10k genes\n")
    assert nl.main(["--template", str(t), "--allowlist", str(a)]) == 0
    t.write_text("rate per 10k genes; We found 17 genes.\n")
    assert nl.main(["--template", str(t), "--allowlist", str(a)]) == 1
    a2 = allow(tmp_path, [("A1", "result", r"\bper 10k\b", "unit")], "bad.tsv")
    assert nl.main(["--template", str(t), "--allowlist", str(a2)]) == 2


def _renderer(monkeypatch, tmp_path):
    spec = importlib.util.spec_from_file_location("render10_test", D / "10_render_synthesis.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    out = tmp_path / "integrated"
    out.mkdir()
    pd.DataFrame({"name": ["n_genes", "enr"], "value": ["17", "OR 0.55 (p = 4.7e-04)"], "definition": ["", ""],
                  "old_value": ["", ""]}).to_csv(out / "key_numbers.tsv", sep="\t", index=False)
    return m, out


def test_renderer_refuses_on_literal(monkeypatch, tmp_path):
    m, out = _renderer(monkeypatch, tmp_path)
    t = tmp_path / "tpl.md"
    t.write_text("We found 17 genes.\n")
    a = allow(tmp_path, [])
    with pytest.raises(SystemExit) as e:
        m.main(template=t, allowlist=a, out=out)
    assert e.value.code == 3
    assert not (out / "SYNTHESIS.md").exists() and not (out / "old_vs_new.tsv").exists()


def test_renderer_renders_clean_template(monkeypatch, tmp_path):
    m, out = _renderer(monkeypatch, tmp_path)
    t = tmp_path / "tpl.md"
    t.write_text("We found {{n_genes}} genes.\n")
    m.main(template=t, allowlist=allow(tmp_path, []), out=out)
    assert (out / "SYNTHESIS.md").read_text() == "We found 17 genes.\n"


def test_rendered_has_no_stat_values(monkeypatch, tmp_path):
    """A key VALUE that embeds 'p = ...' passes the template lint but must be caught on the rendered text."""
    m, out = _renderer(monkeypatch, tmp_path)
    t = tmp_path / "tpl.md"
    t.write_text("Enrichment: {{enr}}.\n")
    with pytest.raises(SystemExit) as e:
        m.main(template=t, allowlist=allow(tmp_path, []), out=out)
    assert e.value.code == 3 and not (out / "SYNTHESIS.md").exists()


def test_check_rendered_detects_prose_drift():
    tpl = "We found {{n}} genes.\n"
    good = "We found " + nl.mark_value("n", "17") + " genes.\n"
    assert nl.check_rendered(good, tpl) == []
    assert nl.strip_marks(good) == "We found 17 genes.\n"
    bad = "We found " + nl.mark_value("n", "17") + " genes in 3 sets.\n"     # a number that is not a value
    assert [f.kind for f in nl.check_rendered(bad, tpl)] == ["render_mismatch"]


def test_check_rendered_ignores_tables():
    tpl = "Table:\n{{TABLE:t}}\n"
    marked = "Table:\n" + nl.mark_table("TABLE:t", "| p = 0.01 |\n|---|") + "\n"
    assert nl.check_rendered(marked, tpl) == []


# ------------------------------------------------------------------ rendered document (round 1): wording and key status
import re  # noqa: E402

import outroot  # noqa: E402

OUTD = outroot.integrated_dir()         # results/integrated, or the --outdir / ADHESOME_INTEGRATED_OUT tree of this run
FORBIDDEN = [r"surface candidate", r"no host homologue", r"no human homologue", r"Taeniidae-restricted",
             r"taeniid-restricted", r"\babsent\b", r"egg-detected", r"egg-expressed", r"TSO45-4B", r"\bnovel\b",
             r"\bstriking\b", r"\breveals?\b", r"\bTier[ -]?1\b", r"drug target"]
SECTION = re.compile(r"^## (\d+)\. ", re.M)


def _sections(text):
    """{section number: text}; text before the first numbered section under -1."""
    out, marks = {}, [(m.start(), int(m.group(1))) for m in SECTION.finditer(text)]
    out[-1] = text[: marks[0][0]] if marks else text
    for i, (pos, n) in enumerate(marks):
        out[n] = text[pos: marks[i + 1][0] if i + 1 < len(marks) else len(text)]
    return out


def _strip_for_wording(text):
    """code spans are file / column names; in TABLE rows (audit topics copied from other tables) a label quoted in
    quotation marks is a citation of the old wording. Prose gets no such exemption."""
    out = []
    for ln in text.splitlines():
        ln = re.sub(r"`[^`]*`", "", ln)
        if ln.lstrip().startswith("|"):
            ln = re.sub(r"(?<![A-Za-z0-9])'[^'|]{1,80}'(?![A-Za-z0-9])", "", ln)
            ln = re.sub(r'"[^"|]{1,80}"', "", ln)
        out.append(ln)
    return "\n".join(out)


def _rendered():
    p = OUTD / "SYNTHESIS.md"
    if not p.exists():
        pytest.skip("SYNTHESIS.md not rendered yet")
    return p.read_text(encoding="utf-8")


def test_rendered_wording_rules_outside_claims_withdrawn():
    sec = _sections(_rendered())
    assert 5 in sec and "Claims withdrawn" in sec[5].splitlines()[0]
    bad = []
    for n, txt in sec.items():
        if n == 5:
            continue
        t = _strip_for_wording(txt)
        for pat in FORBIDDEN:
            for m in re.finditer(pat, t, re.I):
                bad.append((n, pat, t[max(0, m.start() - 40): m.end() + 40].replace("\n", " ")))
        for sent in re.split(r"(?<=[.;])\s+|\n\|", t):
            if re.search(r"single-copy", sent, re.I) and re.search(r"TSOL1[68]", sent):
                bad.append((n, "single-copy next to TSOL18/TSOL16", sent[:120]))
    assert bad == [], bad[:5]


def test_rendered_claims_section_quotes_the_withdrawn_wording():
    s5 = _sections(_rendered())[5]
    for phrase in ("Taeniidae-restricted", "Tier 1", "surface candidates", "no host homologue", "TSO45-4B"):
        assert phrase.lower() in s5.lower(), phrase


def test_template_keys_exist_and_withdrawn_only_in_sections_5_6():
    K = pd.read_csv(OUTD / "key_numbers.tsv", sep="\t", dtype=str, keep_default_na=False).set_index("name")
    tpl = (D / "synthesis_template.md").read_text(encoding="utf-8")
    sec = _sections(tpl)
    missing, misplaced = [], []
    for n, txt in sec.items():
        for m in re.finditer(nl.PLACEHOLDER_RX, txt):
            k = m.group(1).strip()
            if k.startswith("TABLE:"):
                continue
            if k.startswith("r1old:"):          # round-1 value of a removed / changed key: section 5 only (renderer)
                assert n == 5, (n, k)
                continue
            if k not in K.index:
                missing.append(k)
            elif K.status[k] == "withdrawn" and n not in (5, 6):
                misplaced.append((n, k))
    assert missing == [] and misplaced == [], (missing, misplaced)
    # round 2: the withdrawn_r0__* / status-withdrawn keys were removed from key_numbers.tsv (key_numbers_removed.tsv);
    # section 5 now quotes no withdrawn value - only the status check above remains (never outside sections 5 / 6)
    assert not (K.status == "withdrawn").any() or any(K.status[m.group(1)] == "withdrawn" for m in re.finditer(r"\{\{([^}:]+)\}\}", sec[5]))


def test_rendered_has_no_withdrawn_tier_table_or_stat_symbols():
    txt = _rendered()
    assert "TABLE:" not in txt and "[[MISSING" not in txt
    prose = "\n".join(l for l in txt.splitlines() if not l.lstrip().startswith("|"))
    assert not nl.STAT.search(re.sub(r"`[^`]*`", "", prose))
