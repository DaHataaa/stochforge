"""Assemble an arXiv submission bundle for Project A or Project B.

Usage:
    python paper/build_arxiv.py            # Project A (default)
    python paper/build_arxiv.py --project b
"""

from __future__ import annotations

import argparse
import shutil
import zipfile
from pathlib import Path

PAPER = Path(__file__).resolve().parent

AUTHOR = "Danila Hatuncev"
AFFILIATION = "Ryazan State Radio Engineering University"
EMAIL = "hata2019nc@gmail.com"

TITLE_A = (
    "Observed semi-Markov entropy production and hidden dissipation "
    "in coarse-grained Markov chains"
)
TITLE_B = "A symmetric-tilt Loewner obstruction to tight Markovian coarse-grainings"

ABSTRACT_A = """We study dissipation visible through a deterministic coarse-graining of a finite-state stationary continuous-time Markov chain. For a block partition satisfying a checkable renewal/conditional-entry hypothesis, the observed block process is a finite-state semi-Markov process on directed observed edges with phase-type kernels. We develop the finite-state theory of this reduction, give an exact flux formula for the observed relative-entropy rate, and prove the conditional residual decomposition yielding the data-processing inequality. We characterise residual-free lifts and prove strict non-attainment for the canonical blind-cycle law. For the canonical model we give a certified two-state lower bound and prove that the strict gap is uniform over all finite hidden dimensions via a symmetric-tilt Loewner complete-monotonicity obstruction and an exact rational determinant certificate. An audited Lean 4 build and reproducible numerical/interval artefacts accompany the paper."""

ABSTRACT_B = """For a finite-state stationary continuous-time Markov chain observed through a deterministic block partition, we give a general algebraic obstruction to approaching the data-processing bound by finite Markov-renewal lifts of an arbitrary observed block. For phase-type block kernels H_ac(t)=v_a exp(tQ)r_c, we define the symmetric limiting matrix M with diagonal M_aa=H_aa and off-diagonal M_ac=sqrt(H_ac H_ca). We prove that any sequence of finite lifts with conditional residual tending to zero forces M to be completely monotone in Loewner order. Consequently, a strictly negative principal minor of a derivative matrix or of a block Hankel matrix certifies a uniform positive gap above the observed relative-entropy rate. A quantitative matrix-valued moment version turns a negative eigenvalue of a positive-time moment matrix into an explicit lower bound. The obstruction is stable under small parameter perturbations, extends to boundary-support kernels with zeros at the initial time via positive-time tests and to arbitrary nonnegative supports with symmetric observed channel support, and is sharp in the one-port class and for arbitrary-port blocks with diagonal hidden rates; a non-diagonal symmetric two-state example shows that the diagonal-rate class is strictly smaller than the exact tight class. The full converse is false: a five-port example with Loewner completely monotone M(t) but non-completely-positive M(0) admits no tight sequence, revealing a complete-positivity obstruction beyond derivative and Hankel tests; the same certificate gives the explicit bound sigma_cond >= 1.9e-3 for every finite lift. More generally, every multi-time block moment matrix with nonnegative test functions must be completely positive, and M(t) itself must be completely positive at every time (Corollary B1f); a second five-port counterexample has M(0) completely positive and diagonally dominant yet fails all-time complete positivity, with explicit bound sigma_cond >= 2e-6, and a third has M(t) completely positive for all t yet violates the multi-time moment condition (strict obstruction hierarchy, extending to every port count r>=5); for two rank-one spectral modes the multi-time CP moment condition is automatic (Proposition B4m); for four ports the remaining threshold question is reduced to a Diananda decomposition problem for 4x4 copositive matrices (Proposition B4n and Conjecture B4o). A general quantitative complete-positivity moment theorem bounds the gap for any copositive witness and test functions, with the explicit single-test-function bounds as special cases; the bound is stable under kernel perturbations and certifies hidden dissipation even when observed entropy production vanishes. For the entire canonical blind-cycle family with rho != 1, an explicit order-1 block-Hankel principal minor is strictly negative, and positive-time moments yield explicit dimension-free bounds sigma_cond >= 1.4e-8 at the default parameters and sigma_cond >= 8e-5 at a non-default two-port point where scalar diagonal tests pass. A concrete three-port example shows that diagonal complete-monotonicity tests are not sufficient. The tests are organised into an observable thermodynamic inference protocol and illustrated on a finite-affinity five-site ring where observed R_obs captures less than one percent of true hidden dissipation while the protocol certifies a positive gap beyond R_obs. Reproducible exact-arithmetic certificates accompany the paper; the finite rational certificates, Horn copositivity and the nonnegative-compression lemma are formally verified in Lean 4 with standard axioms only."""

B_REFERENCES = """arXiv submission bundle (Project B)
=================================

Main file: main.tex (pdflatex-compatible; no figures required)
Compile locally with:
    pdflatex main.tex
    pdflatex main.tex

Metadata for the arXiv form is in metadata.txt.
Source repository: https://github.com/DaHataaa/stochforge (tag %s).
"""


def _pdf_pages(pdf_path: Path):
    try:
        import pymupdf
    except ImportError:
        return None
    with pymupdf.open(pdf_path) as pdf:
        return pdf.page_count


def _bundle_a():
    arxiv = PAPER / "arxiv"
    zip_path = PAPER / "project_a_arxiv.zip"
    src_tex = PAPER / "project_a.tex"
    version = "v1.105.0"
    metadata = f"""Title: {TITLE_A}
Author: {AUTHOR}
Affiliation: {AFFILIATION}
Contact: {EMAIL}
Primary category: cond-mat.stat-mech
Cross-list: math.PR, math-ph
Comments: 32 pages, 2 figures; code and Lean artefacts at tag {version}
Abstract: {ABSTRACT_A}
"""
    readme = f"""arXiv submission bundle
========================

Main file: main.tex (pdflatex-compatible; figures/ is required)
Compile locally with:
    pdflatex main.tex
    pdflatex main.tex

Metadata for the arXiv form is in metadata.txt.
Source repository: https://github.com/DaHataaa/stochforge (tag {version}).
"""
    figures = (
        "project_a_visibility_scan.png",
        "project_a_full_spectrum.png",
    )
    return arxiv, zip_path, src_tex, metadata, readme, figures


def _bundle_b():
    arxiv = PAPER / "arxiv_b"
    zip_path = PAPER / "project_b_arxiv.zip"
    src_tex = PAPER / "project_b.tex"
    version = "v1.105.0"
    pages = _pdf_pages(PAPER / "project_b.pdf")
    pages_text = f"{pages} pages" if pages else "manuscript pages"
    metadata = f"""Title: {TITLE_B}
Author: {AUTHOR}
Affiliation: {AFFILIATION}
Contact: {EMAIL}
Primary category: cond-mat.stat-mech
Cross-list: math.PR, math-ph
Comments: {pages_text}; code and certificates at tag {version}
Abstract: {ABSTRACT_B}
"""
    readme = B_REFERENCES % version
    figures = ()
    return arxiv, zip_path, src_tex, metadata, readme, figures


def main(project: str = "a") -> None:
    if project == "a":
        arxiv, zip_path, src_tex, metadata, readme, figures = _bundle_a()
        first_step = "run paper/build_article.py first"
    else:
        arxiv, zip_path, src_tex, metadata, readme, figures = _bundle_b()
        first_step = "run paper/build_article.py --project b first"
    if not src_tex.exists():
        raise SystemExit(first_step)
    arxiv.mkdir(parents=True, exist_ok=True)
    fig_dir = arxiv / "figures"
    if figures:
        fig_dir.mkdir(parents=True, exist_ok=True)
    shutil.copy2(src_tex, arxiv / "main.tex")
    for name in figures:
        src = PAPER / "figures" / name
        if not src.exists():
            raise SystemExit(f"missing figure: {src}")
        shutil.copy2(src, fig_dir / name)
    (arxiv / "metadata.txt").write_text(metadata, encoding="utf-8")
    (arxiv / "README.txt").write_text(readme, encoding="utf-8")

    with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        for path in sorted(arxiv.rglob("*")):
            if path.is_file():
                zf.write(path, path.relative_to(arxiv).as_posix())
    print(f"wrote {arxiv} and {zip_path.name} ({zip_path.stat().st_size} bytes)")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--project", choices=("a", "b"), default="a",
        help="which manuscript bundle to assemble (default: a)",
    )
    args = parser.parse_args()
    main(args.project)
