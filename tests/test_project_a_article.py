from __future__ import annotations

import re
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PAPER = ROOT / "paper"


def test_project_a_article_formats_present_and_consistent():
    md_path = PAPER / "project_a.md"
    tex_path = PAPER / "project_a.tex"
    html_path = PAPER / "project_a.html"
    docx_path = PAPER / "project_a.docx"
    pdf_path = PAPER / "project_a.pdf"
    for path in (md_path, tex_path, html_path, docx_path, pdf_path):
        assert path.exists(), path
        assert path.stat().st_size > 20_000, path

    md = md_path.read_text(encoding="utf-8")
    assert md.count("\\(") == md.count("\\)")
    assert md.count("\\[") == md.count("\\]")
    assert "\\rm" not in md
    assert "Theorem A14" in md
    assert "Ryazan State Radio Engineering University" in md
    for figure in ("project_a_visibility_scan.png", "project_a_full_spectrum.png"):
        assert (PAPER / "figures" / figure).exists()

    tex = tex_path.read_text(encoding="utf-8")
    assert tex.count("{") == tex.count("}")
    assert "\\begin{document}" in tex and "\\end{document}" in tex
    assert tex.count("\\includegraphics") == 2
    assert all(ord(ch) < 128 for ch in tex)
    assert "\\author{Danila Hatuncev}" in tex
    assert "Ryazan State Radio Engineering University" in tex

    html = html_path.read_text(encoding="utf-8")
    assert html.count("<math") == html.count("</math>") > 500
    assert html.count("data:image/png;base64") == 2
    assert "\\(" not in html
    assert "Danila Hatuncev" in html
    assert "Ryazan State Radio Engineering University" in html

    with zipfile.ZipFile(docx_path) as zf:
        names = zf.namelist()
        document_xml = zf.read("word/document.xml").decode("utf-8")
    assert document_xml.count("<m:oMath") > 500
    assert len([n for n in names if n.startswith("word/media/")]) == 2
    assert "Danila Hatuncev" in document_xml
    assert "Ryazan State Radio Engineering University" in document_xml

    pdf_bytes = pdf_path.read_bytes()
    assert pdf_bytes[:4] == b"%PDF"
    assert pdf_bytes.rstrip().endswith(b"%%EOF")
    assert len(pdf_bytes) > 900_000
    try:
        import pymupdf
    except ImportError:
        pass
    else:
        with pymupdf.open(pdf_path) as pdf:
            assert pdf.page_count >= 15


def test_project_a_citations_order_and_portable_instructions():
    md = (PAPER / "project_a.md").read_text(encoding="utf-8")
    tex = (PAPER / "project_a.tex").read_text(encoding="utf-8")
    html = (PAPER / "project_a.html").read_text(encoding="utf-8")
    with zipfile.ZipFile(PAPER / "project_a.docx") as zf:
        docx_xml = zf.read("word/document.xml").decode("utf-8")

    assert "\\cite{gallavotti1995,hatano2001,seifert2012}" in md
    assert "\\cite{neuts1981,asmussen2003}" in md
    assert "D:\\Prog\\Science" not in md
    assert "git clone https://github.com/DaHataaa/stochforge.git" in md
    assert "cd stochforge" in md

    assert "Proposition A13" not in md
    assert "Corollary A9.1" in md
    assert (
        md.index("### Theorem A9")
        < md.index("### Corollary A9.1")
        < md.index("### Theorem A10")
    )

    refs = re.findall(
        r"^\d+\.\s+<!--\s*ref:([A-Za-z0-9_-]+)\s*-->", md, re.M
    )
    assert len(refs) == 12 and len(set(refs)) == 12
    cited_groups = re.findall(r"\\cite\{([^}]+)\}", md)
    cited = {
        key.strip()
        for group in cited_groups
        for key in group.split(",")
        if key.strip()
    }
    assert cited == set(refs)

    assert "\\cite{gallavotti1995,hatano2001,seifert2012}" in tex
    assert "\\begin{thebibliography}{99}" in tex
    assert "\\bibliography{" not in tex
    assert all(f"\\bibitem{{{key}}}" in tex for key in refs)
    assert "Proposition A13" not in tex and "Corollary A9.1" in tex
    assert "\\cite{" not in html and "[1, 2, 3]" in html
    assert "\\cite{" not in docx_xml and "[1, 2, 3]" in docx_xml


def test_arxiv_bundle_present_and_consistent():
    arxiv = PAPER / "arxiv"
    main_tex = arxiv / "main.tex"
    metadata = arxiv / "metadata.txt"
    zip_path = PAPER / "project_a_arxiv.zip"
    assert main_tex.exists() and main_tex.stat().st_size > 50_000
    assert metadata.exists()
    meta = metadata.read_text(encoding="utf-8")
    assert "Observed semi-Markov entropy production" in meta
    assert "cond-mat.stat-mech" in meta
    assert "Author: Danila Hatuncev" in meta
    assert "Affiliation: Ryazan State Radio Engineering University" in meta
    assert "\\author{Danila Hatuncev}" in main_tex.read_text(encoding="utf-8")
    assert "Ryazan State Radio Engineering University" in main_tex.read_text(encoding="utf-8")
    assert zip_path.exists() and zip_path.stat().st_size > 100_000
    with zipfile.ZipFile(zip_path) as zf:
        names = set(zf.namelist())
    assert "main.tex" in names
    assert "figures/project_a_visibility_scan.png" in names
    assert "figures/project_a_full_spectrum.png" in names
    assert "metadata.txt" in names
