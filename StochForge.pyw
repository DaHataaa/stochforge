"""Double-click desktop launcher for the StochForge."""

import sys
from pathlib import Path

root = Path(__file__).resolve().parent
if str(root) not in sys.path:
    sys.path.insert(0, str(root))

from stochforge.lab.desktop import run_desktop

if __name__ == "__main__":
    raise SystemExit(run_desktop())
