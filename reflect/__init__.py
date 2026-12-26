"""Paired real-transform FFT. Use plan(n) for a reusable verified circuit."""

from pathlib import Path
import sys

# The existing bridge scripts use sibling imports. Scope their search path
# changes to initial loading, including the inserts in bridge and walsh.
_saved = sys.path[:]
try:
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bridge"))
    from .api import Plan, plan
    from .verify import validate
finally:
    sys.path[:] = _saved
    del _saved

__all__ = ["Plan", "plan", "validate"]
