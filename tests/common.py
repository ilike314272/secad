"""Shared by the tests and benchmarks: import paths, example studies, and where case files are."""
import os
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "python"))
CASES = Path(os.environ.get("PG_CASES", ROOT / "templib/matpower-master/matpower-master/data"))

from pgweb.examples import grid, nine_bus  # noqa: E402,F401


def case_file(name):
    """A MATPOWER case, or None. They are not part of this repository."""
    path = CASES / f"{name}.m"
    return path if path.exists() else None
