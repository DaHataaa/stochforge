from __future__ import annotations

import re
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PAPER = ROOT / "paper"


def test_project_b_article_formats_present_and_consistent():
    md_path = PAPER / "project_b.md"
    tex_path = PAPER / "project_b.tex"
    html_path = PAPER / "project_b.html"
    docx_path = PAPER / "project_b.docx"
    pdf_path = PAPER / "project_b.pdf"
    for path in (md_path, tex_path, html_path, docx_path, pdf_path):
        assert path.exists(), path
        assert path.stat().st_size > 10_000, path

    md = md_path.read_text(encoding="utf-8")
    assert md.count("\\(") == md.count("\\)")
    assert md.count("\\[") == md.count("\\]")
    assert "\\rm" not in md
    assert "Ryazan State Radio Engineering University" in md
    assert "Theorem B7" in md and "Theorem B8" in md and "Theorem B9" in md
    assert "Theorem B10" in md and "Theorem B11" in md
    assert "Theorem B1b" in md and "Theorem B1c" in md
    assert "Theorem B4b" in md
    assert "Proposition B4c" in md
    assert "Theorem B1d" in md and "Theorem B4d" in md
    assert "Theorem B1e" in md
    assert "Corollary B1f" in md
    assert "Theorem B4e" in md
    assert "Theorem B4f" in md
    assert "Theorem B4g" in md
    assert "Theorem B4h" in md
    assert "Theorem B4i" in md
    assert "Theorem B4j" in md
    assert "Corollary B4k" in md
    assert "Corollary B4l" in md
    assert "Proposition B4m" in md
    assert "Proposition B4n" in md
    assert "Conjecture B4o" in md
    assert "Proposition B4x" in md
    assert "Proposition B4y" in md
    assert "Proposition B4z" in md
    assert "Boundary-support version" in md
    assert "Support-general version" in md
    assert "Proposition B6" in md
    assert "1.4\\cdot 10^{-8}" in md
    refs = re.findall(r"^\d+\.\s+<!--\s*ref:([A-Za-z0-9_-]+)\s*-->", md, re.M)
    assert len(refs) == 16 and len(set(refs)) == 16
    cited_groups = re.findall(r"\\cite\{([^}]+)\}", md)
    cited = {
        key.strip()
        for group in cited_groups
        for key in group.split(",")
        if key.strip()
    }
    assert cited == set(refs)

    tex = tex_path.read_text(encoding="utf-8")
    assert tex.count("{") == tex.count("}")
    assert "\\begin{document}" in tex and "\\end{document}" in tex
    assert all(ord(ch) < 128 for ch in tex)
    assert "\\author{Danila Hatuncev}" in tex
    assert "Ryazan State Radio Engineering University" in tex
    assert "\\begin{thebibliography}{99}" in tex
    assert "\\bibliography{" not in tex
    assert len(re.findall(r"\\bibitem\{", tex)) == 16
    assert "\\cite{" in tex

    html = html_path.read_text(encoding="utf-8")
    assert html.count("<math") == html.count("</math>") > 100
    assert "\\(" not in html and "\\cite{" not in html
    assert "Danila Hatuncev" in html
    assert "Ryazan State Radio Engineering University" in html
    assert re.search(r"Theorem\s+B7", html)

    with zipfile.ZipFile(docx_path) as zf:
        names = zf.namelist()
        document_xml = zf.read("word/document.xml").decode("utf-8")
    assert document_xml.count("<m:oMath") > 100
    assert "Danila Hatuncev" in document_xml
    assert "Ryazan State Radio Engineering University" in document_xml
    assert "\\cite{" not in document_xml

    pdf_bytes = pdf_path.read_bytes()
    assert pdf_bytes[:4] == b"%PDF"
    assert pdf_bytes.rstrip().endswith(b"%%EOF")
    try:
        import pymupdf
    except ImportError:
        return
    with pymupdf.open(pdf_path) as pdf:
        assert pdf.page_count >= 5
        text = "\n".join(page.get_text() for page in pdf)
    assert "A symmetric-tilt Loewner obstruction" in text
    assert re.search(r"Theorem\s+B7", text)
    assert re.search(r"Theorem\s+B8", text)
    assert re.search(r"Theorem\s+B9", text)
    assert re.search(r"Theorem\s+B10", text)
    assert re.search(r"Theorem\s+B11", text)
    assert "References" in text


def test_project_b_arxiv_bundle_present_and_consistent():
    arxiv = PAPER / "arxiv_b"
    main_tex = arxiv / "main.tex"
    metadata = arxiv / "metadata.txt"
    zip_path = PAPER / "project_b_arxiv.zip"
    assert main_tex.exists() and main_tex.stat().st_size > 15_000
    assert metadata.exists()
    assert zip_path.exists() and zip_path.stat().st_size > 8_000
    meta = metadata.read_text(encoding="utf-8")
    assert "A symmetric-tilt Loewner obstruction" in meta
    assert "Author: Danila Hatuncev" in meta
    assert "Affiliation: Ryazan State Radio Engineering University" in meta
    assert "cond-mat.stat-mech" in meta
    assert "tag v1.104.0" in meta
    tex = main_tex.read_text(encoding="utf-8")
    assert "\\author{Danila Hatuncev}" in tex
    assert "Ryazan State Radio Engineering University" in tex
    assert "\\begin{thebibliography}{99}" in tex
    with zipfile.ZipFile(zip_path) as zf:
        names = set(zf.namelist())
    assert "main.tex" in names
    assert "metadata.txt" in names
    assert "README.txt" in names
