"""Shared by the tests and benchmarks: import paths and example studies."""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "python"))

from pgweb.examples import grid, nine_bus  # noqa: E402,F401
