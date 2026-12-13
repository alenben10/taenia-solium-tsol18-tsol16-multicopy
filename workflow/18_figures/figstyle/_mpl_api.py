"""The matplotlib layer of figstyle (everything except the pure-data name registry); re-exported by __init__."""
from __future__ import annotations

import matplotlib

from . import _state, names
from ._state import (FS, FS_PANEL, HMAIN_MM, HMAX_MM, HMIN_MM, LW_AXIS, LW_CTX, LW_DATA, LW_EMPH, LW_HAIR, MM, MS,
                     MS_DENSE, MS_OPEN, RNG_SEED, SYNTHETIC_NOTE, W1, W2, W15, FigstyleError, declare_number, rng)
from . import rc, profiles, palette, semantics, text, numbers, wording
from .palette import (BLUE, BRICK, DIV_BLUE_ORANGE, INK, LAVENDER, MASTER, N100, N200, N300, N500, N700, OLIVE, ORANGE,
                      PLUM, SEQ_BLUE, SEQ_GREY, TEAL, WHITE, colour, div_norm, map_colour, seq_norm, text_on, tint)
from .semantics import (ASSEMBLY, FAMILY, FAMILY_ORDER, GENOTYPE, GROUP, LIBRARY, LIBRARY_ORDER, SPECIES,
                        SPECIES_ORDER, STAGE, divergent, evidence_style, family_of, library_label, library_style,
                        species_entry, stage_label, stage_of)


def resolve_profile(profile: str | None = None) -> str:
    """journal profile: an explicit argument wins; else env FIG_PROFILE; else the key `profile` of
    workflow/18_figures/build_config.tsv (of $FIG_REPO in tests); else "plos". Unknown names raise KeyError."""
    import os
    from pathlib import Path
    if profile:
        return profiles.get(profile).key
    env = os.environ.get("FIG_PROFILE", "").strip()
    if env:
        return profiles.get(env).key
    here = Path(__file__).resolve().parent.parent
    cands = ([Path(os.environ["FIG_REPO"]) / "workflow" / "18_figures" / "build_config.tsv"]
             if os.environ.get("FIG_REPO") else []) + [here / "build_config.tsv"]
    for cfg in cands:
        if cfg.exists():
            for ln in cfg.read_text(encoding="utf-8").splitlines():
                parts = ln.split("\t")
                if not ln.lstrip().startswith("#") and len(parts) >= 2 and parts[0].strip() == "profile" \
                        and parts[1].strip():
                    return profiles.get(parts[1].strip()).key
            break
    return "plos"


def use(profile: str | None = None) -> None:
    """Agg backend, rcParams, colour maps, font check (Arial or Liberation Sans, else RuntimeError), RNG seed, profile
    (resolve_profile: argument, else FIG_PROFILE, else build_config.tsv `profile`, else "plos").
    Also forgets numbers declared and key numbers used earlier in this process."""
    matplotlib.use("Agg", force=True)
    from matplotlib import font_manager
    profile = resolve_profile(profile)
    names = {f.name for f in font_manager.fontManager.ttflist}
    found = [f for f in rc.FONTS if f in names]
    if not found:
        raise RuntimeError("neither Arial nor Liberation Sans is installed; figstyle does not fall back "
                           "(DejaVu Sans changes every layout)")
    params = dict(rc.RC)
    params["font.sans-serif"] = found
    matplotlib.rcParams.update(params)
    palette.register_cmaps()
    rc.install_linespacing()
    _state.STATE.update(used=True, profile=profile, font=found[0])
    _state.reseed()
    _state.DECLARED.clear()
    numbers.reset()


def RNG():
    """the module's random generator (seeded with RNG_SEED by use())"""
    return _state.RNG


from .geometry import (axes_size_mm, compact, figure, legend_outside, panel_letter, panel_letters,  # noqa: E402
                       row_heading, subfigures, subpanel, synthetic_note)
from . import geometry, marks, tracks, tree, matrix, synteny, dotplot, diagram, export  # noqa: E402
from .marks import (axis_break, band, binomial_row, cell_handles, class_dots, colourbar, direct_label,  # noqa: E402
                    dots, dumbbell, emphasis_lines, family_cell, family_handle, family_marker_handle, heatmap,
                    interval, key, key_handles, legend, library_handles, library_points, nested_bars,
                    nested_handles, range_bar, ranked_dots, ref_line, step_hist, strip, strip_cells, zero_line,
                    zero_position, density)
from .tracks import GeneModel, GeneStructure, LocusFigure, VariantSite, protein_row  # noqa: E402
from .tree import (CladeSpec, clades_from_table, collapsed_tree, stable_splits_from_table, tip_pages,  # noqa: E402
                   tree_key_handles)
from .matrix import (expression_blocks, group_brackets, group_key_handles, group_strip_top,  # noqa: E402
                     species_matrix)
from .synteny import ArrayRow, array_plot, reversed_handle  # noqa: E402
marks._register_arrow_handler()
from .dotplot import dotplot as dot_plot, kmer_rows  # noqa: E402
from .diagram import Box, flow  # noqa: E402
from .export import Finding, LintError, declare_species, lint, save  # noqa: E402
from .marks import (HEX_MM, Scale, bracket_heads, column_heads, direct_line_labels, ref_label,  # noqa: E402
                    scale)
from .raster import allow_on_ink  # noqa: E402
from .geometry import category_label, small_panel  # noqa: E402
from ._state import shape_size  # noqa: E402
from .wording import check_text  # noqa: E402
from .text import frac, gene, kb, n_label, num, pct, protein, rng as rng_text, species, set_species_labels, \
    set_tick_labels  # noqa: E402
