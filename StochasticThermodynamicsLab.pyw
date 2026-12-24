"""Double-click desktop launcher for the Stochastic Thermodynamics Research Lab."""

import sys
from pathlib import Path

root = Path(__file__).resolve().parent
if str(root) not in sys.path:
    sys.path.insert(0, str(root))

from sttools.lab.desktop import run_desktop

if __name__ == "__main__":
    raise SystemExit(run_desktop())
