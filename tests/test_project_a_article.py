from __future__ import annotations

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
    for figure in ("project_a_visibility_scan.png", "project_a_full_spectrum.png"):
        assert (PAPER / "figures" / figure).exists()

    tex = tex_path.read_text(encoding="utf-8")
    assert tex.count("{") == tex.count("}")
    assert "\\begin{document}" in tex and "\\end{document}" in tex
    assert tex.count("\\includegraphics") == 2
    assert all(ord(ch) < 128 for ch in tex)

    html = html_path.read_text(encoding="utf-8")
    assert html.count("<math") == html.count("</math>") > 500
    assert html.count("data:image/png;base64") == 2
    assert "\\(" not in html

    with zipfile.ZipFile(docx_path) as zf:
        names = zf.namelist()
        document_xml = zf.read("word/document.xml").decode("utf-8")
    assert document_xml.count("<m:oMath") > 500
    assert len([n for n in names if n.startswith("word/media/")]) == 2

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
    assert zip_path.exists() and zip_path.stat().st_size > 100_000
    with zipfile.ZipFile(zip_path) as zf:
        names = set(zf.namelist())
    assert "main.tex" in names
    assert "figures/project_a_visibility_scan.png" in names
    assert "figures/project_a_full_spectrum.png" in names
    assert "metadata.txt" in names
