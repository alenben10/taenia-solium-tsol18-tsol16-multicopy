import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
from adhesome08_testutils import W  # noqa: E402,F401  (also puts workflow/08_adhesome on sys.path)


@pytest.fixture(scope="session")
def lib():
    import comparative_lib
    return comparative_lib


@pytest.fixture(scope="session")
def policy(lib):
    return lib.load_policy()


@pytest.fixture(scope="session")
def toy08(tmp_path_factory):
    """30_assign_families.py + 40_topology_classify.py run on the hand-designed toy repository (adhesome08_toyrepo)."""
    import adhesome08_toyrepo as ty
    root = ty.build(tmp_path_factory.mktemp("toy08"))
    genes, domains, summary = ty.run(root)
    return dict(genes=genes, tsol=genes[genes.species_tag == ty.T].set_index("gene_id"), domains=domains[ty.T],
                summary=summary, root=root)
