"""R3-30: issue counts over DISTINCT ids with one shared helper; resolutions never cut mid-word."""
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import intlib as I  # noqa: E402

C14 = ("model-extent dependence of the whole-protein reciprocal test: TSMEX_008042 (169 aa) is a 100 %-identical "
       "N-terminal fragment of TsM_001169900 (314 aa) - the fragment is a member (margin 5.4 bits), the full protein is "
       "closer to generic FnIII (-70.9); TSMEX_011772 (233 aa) extends TsM_001221200 (144 aa, member, +63.2) into "
       "sequence closer to generic FnIII (-249.9). A domain-level reciprocal test would remove this dependence; not "
       "fixable here (module 10). Both WBPS calls are kept; flagged in the reconciliation table.")


def test_items_count_distinct_ids():
    ci = pd.DataFrame(dict(id=["C01", "C03", "C03.a", "C03.b", "C04"],
                           status=["consistent", "resolved_here", "resolved_here", "resolved_here", "explained"]))
    c = I.issue_counts(ci)
    assert c["rows"] == 5 and c["distinct"] == 3 and sum(c["by_status"].values()) == 3 and c["resolved"] == 1


def test_resolution_not_cut_mid_word():
    s = I.whole_sentences(C14, 400)
    assert len(s) <= 400 and C14.startswith(s) and s.endswith((".", ";"))
    assert I.whole_sentences("short.", 400) == "short."
    long_word = "x" * 30 + " " + "y" * 500
    assert I.whole_sentences(long_word, 100).endswith(" ...")


def test_real_audit():
    ci = pd.read_csv(I.OUT / "consistency_issues.tsv", sep="\t", keep_default_na=False)
    c = I.issue_counts(ci)
    assert c["distinct"] == ci[ci.parent_id == ""].id.nunique()
    assert sum(c["by_status"].values()) == c["distinct"]
    assert set(ci.status) <= {"resolved_round1", "resolved_here", "explained", "consistent", "superseded",
                              "open_round2", "recorded_not_fixable"}
    for r in ci.itertuples():
        assert r.resolution.startswith(r.resolution_short)
        assert r.resolution_short == r.resolution or r.resolution_short.endswith((".", ";", "!", "?", "..."))
    assert {f"C{i:02d}" for i in range(1, 28)} <= set(ci.id)            # every round-0 issue re-audited
    K = pd.read_csv(I.OUT / "key_numbers.tsv", sep="\t", dtype=str).set_index("name").value
    assert int(K["consistency_items"]) == c["distinct"] and int(K["consistency_rows"]) == c["rows"]
