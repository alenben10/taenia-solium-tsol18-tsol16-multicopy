"""Journal profiles (module_spec.md section 2). A profile changes panel-letter case and the delivered copies, nothing else."""
from dataclasses import dataclass


@dataclass(frozen=True)
class Profile:
    key: str
    upper_letters: bool
    deliver: tuple          # formats the journal receives
    copy_name: str | None   # extra copy of the PDF, e.g. "Figure_{n}.pdf"


PROFILES = {
    "plos": Profile("plos", True, ("tif", "pdf"), None),
    "elsevier": Profile("elsevier", True, ("pdf",), "Figure_{n}.pdf"),
    "bmc": Profile("bmc", False, ("pdf",), None),
}


def get(key: str) -> Profile:
    if key not in PROFILES:
        raise KeyError(f"unknown profile {key!r}; known: {', '.join(PROFILES)}")
    return PROFILES[key]
