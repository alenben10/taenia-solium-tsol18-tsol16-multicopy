"""Helpers for the module-08 tests (uniquely named so that several test directories can run in one pytest call)."""
import importlib.util
import sys
from pathlib import Path

W = Path(__file__).resolve().parents[1]
if str(W) not in sys.path:
    sys.path.insert(0, str(W))


def load_script(name):
    """Import a numbered module-08 script (e.g. '07_flatworm_core.py') without running main()."""
    spec = importlib.util.spec_from_file_location("adhesome08_" + name.replace(".py", "").replace("-", "_"), W / name)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod
