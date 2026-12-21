"""Assemble the arXiv submission bundle for the Project A article.

The bundle contains the standalone LaTeX source (``main.tex``), the two
figures in a ``figures/`` directory, arXiv metadata and a short upload note.
Run after ``paper/build_article.py`` so that ``project_a.tex`` is current.
"""

from __future__ import annotations

import shutil
import zipfile
from pathlib import Path

PAPER = Path(__file__).resolve().parent
ARXIV = PAPER / "arxiv"
ZIP = PAPER / "project_a_arxiv.zip"

TITLE = (
    "Observed semi-Markov entropy production and hidden dissipation "
    "in coarse-grained Markov chains"
)
AUTHOR = "Danila Hatuncev"
AFFILIATION = "Ryazan State Radio Engineering University"
EMAIL = "hata2019nc@gmail.com"
VERSION = "v1.39.2"

ABSTRACT = """We study dissipation visible through a deterministic coarse-graining of a finite-state stationary continuous-time Markov chain. For a block partition satisfying a checkable renewal/conditional-entry hypothesis, the observed block process is a finite-state semi-Markov process on directed observed edges with phase-type kernels. We develop the finite-state theory of this reduction, give an exact flux formula for the observed relative-entropy rate, and prove the conditional residual decomposition yielding the data-processing inequality. We characterise residual-free lifts and prove strict non-attainment for the canonical blind-cycle law. For the canonical model we give a certified two-state lower bound and prove that the strict gap is uniform over all finite hidden dimensions via a symmetric-tilt Loewner complete-monotonicity obstruction and an exact rational determinant certificate. An audited Lean 4 build and reproducible numerical/interval artefacts accompany the paper."""

METADATA = f"""Title: {TITLE}
Author: {AUTHOR}
Affiliation: {AFFILIATION}
Contact: {EMAIL}
Primary category: cond-mat.stat-mech
Cross-list: math.PR, math-ph
Comments: 32 pages, 2 figures; code and Lean artefacts at tag {VERSION}
Abstract: {ABSTRACT}
"""

README = """arXiv submission bundle
========================

Main file: main.tex (pdflatex-compatible; figures/ is required)
Compile locally with:
    pdflatex main.tex
    pdflatex main.tex

Metadata for the arXiv form is in metadata.txt.
Source repository: https://github.com/DaHataaa/sttools (tag v1.39.2).
"""


def main() -> None:
    src_tex = PAPER / "project_a.tex"
    if not src_tex.exists():
        raise SystemExit("run paper/build_article.py first")
    ARXIV.mkdir(parents=True, exist_ok=True)
    fig_dir = ARXIV / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    shutil.copy2(src_tex, ARXIV / "main.tex")
    for name in ("project_a_visibility_scan.png", "project_a_full_spectrum.png"):
        src = PAPER / "figures" / name
        if not src.exists():
            raise SystemExit(f"missing figure: {src}")
        shutil.copy2(src, fig_dir / name)
    (ARXIV / "metadata.txt").write_text(METADATA, encoding="utf-8")
    (ARXIV / "README.txt").write_text(README, encoding="utf-8")

    with zipfile.ZipFile(ZIP, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        for path in sorted(ARXIV.rglob("*")):
            if path.is_file():
                zf.write(path, path.relative_to(ARXIV).as_posix())
    print(f"wrote {ARXIV} and {ZIP.name} ({ZIP.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
