"""figstyle: the shared figure style of the Taenia solium oncosphere-antigen family paper.

    import sys; sys.path.insert(0, "<REPO>/workflow/18_figures")
    import figstyle as fs
    fs.use()                                     # first; every other drawing function raises before it
    fig, axes = fs.figure(fs.W2, 150, rows=2, cols=2)
    ...
    fs.panel_letters(axes.ravel())               # last, once
    fs.save(fig, "Fig2", data=df, outdir=figio.outdir(), colour_scale="FAMILY")

Specification: figures/style/module_spec.md; rules: figures/style/STYLE_GUIDE.md; reference: figstyle/API.md.
"""
from __future__ import annotations

from . import names  # noqa: F401  (pure data: importable without matplotlib)

try:
    import matplotlib
except ImportError:          # tables / legends without matplotlib: only figstyle.names and figstyle.wording work
    matplotlib = None

if matplotlib is None:
    from . import wording  # noqa: F401
    from .wording import check_text  # noqa: F401
else:
    from ._mpl_api import *  # noqa: F401,F403
    from ._mpl_api import use, resolve_profile, RNG  # noqa: F401
