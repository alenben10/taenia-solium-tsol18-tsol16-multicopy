# Frozen family membership (`config/frozen/`)

Freeze id: **freeze1** (created 2026-12-12T13:33:40-05:00; previous freeze: none). Written by `workflow/lib/freeze_membership.py`
only; read through `workflow/lib/family_membership.py` only. Review point S3-04.

## What it is
One frozen copy of the module-10 round-1 membership of the FnIII-like oncosphere-antigen family (OAF) and the
oncA-like FnIII group, for every proteome tag and every genome assembly tag:

| file | content |
|---|---|
| `family_membership.tsv` | one row per (tag, gene_id); module-10 columns of `family_union_genes.tsv` + `count_class`, `in_OAF`, `in_oncA_like`, `in_union`, `freeze_id` |
| `family_loci_membership.tsv` | one row per genome locus (all assembly tags): class, `in_*`, round-1 status (`round0_listed_OAF_r1`, `round0_listed_not_OAF_r1`, `r1_addition`, `r1_supplement_selfmap`, `not_listed`), locus-model coordinates, member genes mapped onto the locus |
| `VERSION` | JSON: freeze id, time, rule, sha256 / rows / mtime of every source, per-tag counts, `sets_sha256` |
| `SHA256SUMS` | sha256 of the two tables (`sha256sum -c SHA256SUMS`) |
| `history/<id>/` | earlier freezes |

`round0_baseline/` is NOT part of this freeze (owned by the module-11 integration work).

## Counting rule (plain words)
Every gene is counted once, in exactly one `count_class`:
* `OAF_only`: at least one OAF unit, no oncA-like unit;
* `OAF_oncA_mixed`: units of both kinds (e.g. OAF-gen-oncA-oncA);
* `oncA_like_only`: oncA-like units, no OAF unit;
* `family_associated_noFnIII`: no FnIII unit; listed, never a member.

"OAF genes" (`in_OAF`) = OAF_only + mixed; "oncA-like unit-bearing genes" (`in_oncA_like`) = oncA_like_only + mixed.
A mixed gene is therefore in both sets; the two numbers overlap by the mixed genes and are never added.
The union (`in_union`) = OAF_only + mixed + oncA_like_only, each gene once. T. solium WBPS: 42 OAF, 18
oncA-like unit-bearing, 3 mixed, union 57.

## Use
Python: `sys.path.insert(0, str(REPO / "workflow" / "lib")); import family_membership as fm`, then
`fm.gene_sets("tsol_wbps")["OAF"]`, `fm.counts("tsol_wbps")`, `fm.loci("tsol_wbps")`, `fm.freeze_id()`,
`fm.oaf_members_frame()` / `fm.onca_like_frame()` (legacy column layout); the pre-revision membership as a named
baseline: `fm.gene_sets("tsol_wbps", version="round0")`. No script opens the module-10 member tables directly.
R (no R script needs membership at freeze 1):
`m <- read.delim("config/frozen/family_membership.tsv", colClasses = "character", na.strings = "NA");
oaf <- m$gene_id[m$tag == "tsol_wbps" & m$in_OAF == "True"]` (verify first with
`python -B workflow/lib/freeze_membership.py --check --frozen-only`).

## How to cut a new freeze (WP2-D final-integration lead only)
1. Module 10 has finished writing `results/antigen_family/` (`--check` reports which sources changed).
2. `python -B workflow/lib/freeze_membership.py --new-freeze freezeN [--annotation FILE] [--require-same-sets]`
   (validation is built in; it refuses to overwrite an existing id unless `--force`).
3. `python -B -m pytest -q -p no:cacheprovider tests/v2/test_family_membership.py`, then regenerate the modules that
   read membership (06, 08, 09, 12, 13, 14, 15, 11).
Nobody else writes into this directory; after freeze 2 any change of membership cannot enter the paper.
