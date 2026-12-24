"""Validate the built Project B manuscript in all output formats."""

from __future__ import annotations

import re
from pathlib import Path

import pymupdf
from docx import Document

ROOT = Path(__file__).resolve().parents[1]
PAPER = ROOT / "paper"
md = (PAPER / "project_b.md").read_text(encoding="utf-8")

print("=== Markdown checks ===")
print("lines:", len(md.splitlines()), "chars:", len(md))
print("inline math open/close:", md.count("\\("), md.count("\\)"))
print("display math open/close:", md.count("\\["), md.count("\\]"))
print("remaining \\rm:", md.count("\\rm"))
print("sections:", [l for l in md.splitlines() if l.startswith("## ")])
assert md.count("\\(") == md.count("\\)")
assert md.count("\\[") == md.count("\\]")
assert "\\rm" not in md
assert "placeholder" not in md.lower()

refs = re.findall(r"^\d+\.\s+<!--\s*ref:([A-Za-z0-9_-]+)\s*-->", md, re.M)
cited_groups = re.findall(r"\\cite\{([^}]+)\}", md)
cited = {
    key.strip()
    for group in cited_groups
    for key in group.split(",")
    if key.strip()
}
assert refs and len(refs) == len(set(refs))
assert cited == set(refs), (sorted(set(refs) - cited), sorted(cited - set(refs)))
print("references:", len(refs), "all cited")

html = (PAPER / "project_b.html").read_text(encoding="utf-8")
print("\n=== HTML checks ===")
print("size:", len(html))
print("<math> tags:", html.count("<math"), "</math>:", html.count("</math>"))
assert html.count("<math") == html.count("</math>") > 100
assert "\\(" not in html
assert "\\cite{" not in html
assert "A symmetric-tilt Loewner obstruction" in html
assert re.search(r"Theorem\s+B7", html)
assert "Danila Hatuncev" in html
assert "Ryazan State Radio Engineering University" in html

tex = (PAPER / "project_b.tex").read_text(encoding="utf-8")
print("\n=== LaTeX checks ===")
print("size:", len(tex))
print("braces open/close:", tex.count("{"), tex.count("}"))
print("non-ascii chars:", sorted(set(ch for ch in tex if ord(ch) > 127))[:30])
assert tex.count("{") == tex.count("}")
assert all(ord(ch) < 128 for ch in tex)
assert "\\begin{document}" in tex and "\\end{document}" in tex
assert "\\author{Danila Hatuncev}" in tex
assert "Ryazan State Radio Engineering University" in tex
assert "\\cite{" in tex
assert "\\begin{thebibliography}{99}" in tex
assert "\\bibliography{" not in tex
assert "Theorem B7" in tex
assert "Theorem B8" in tex
assert "Theorem B9" in tex
assert "Theorem B10" in tex
assert "Theorem B11" in tex
assert "Theorem B4b" in tex
assert "Proposition B4c" in tex
assert re.search(r"Boundary-support\s+version", tex)
assert re.search(r"Support-general\s+version", tex)
assert "Proposition B6" in tex
assert "1.4\\cdot 10^{-8}" in tex
assert len(re.findall(r"\\bibitem\{", tex)) == len(refs)

docx_path = PAPER / "project_b.docx"
print("\n=== DOCX checks ===")
doc = Document(docx_path)
with __import__("zipfile").ZipFile(docx_path) as z:
    xml = z.read("word/document.xml").decode("utf-8")
    names = z.namelist()
print("paragraphs:", len(doc.paragraphs), "tables:", len(doc.tables))
print("OMML oMath count:", xml.count("<m:oMath"))
assert xml.count("<m:oMath") > 100
assert "Danila Hatuncev" in xml
assert "Ryazan State Radio Engineering University" in xml
assert "\\cite{" not in xml
assert "Theorem B7" in xml

pdf_path = PAPER / "project_b.pdf"
print("\n=== PDF checks ===")
with pymupdf.open(pdf_path) as pdf:
    print("pages:", pdf.page_count)
    full_text = "\n".join(page.get_text() for page in pdf)
print("text chars:", len(full_text))
for needle in [
    "A symmetric-tilt Loewner obstruction",
    "Theorem B1",
    "References",
]:
    print(f"contains {needle!r}:", needle in full_text)
    assert needle in full_text
assert re.search(r"Theorem\s+B7", full_text)
assert re.search(r"Theorem\s+B8", full_text)
assert re.search(r"Theorem\s+B9", full_text)
assert re.search(r"Theorem\s+B10", full_text)
assert re.search(r"Theorem\s+B11", full_text)
assert re.search(r"Theorem\s+B4b", full_text)
assert re.search(r"Proposition\s+B4c", full_text)
assert re.search(r"Theorem\s+B1d", full_text)
assert re.search(r"Theorem\s+B1e", full_text)
assert re.search(r"Corollary\s+B1f", full_text)
assert re.search(r"Theorem\s+B4d", full_text)
assert re.search(r"Theorem\s+B4e", full_text)
assert re.search(r"Theorem\s+B4f", full_text)
assert re.search(r"Theorem\s+B4g", full_text)
assert re.search(r"Theorem\s+B4h", full_text)
assert re.search(r"Theorem\s+B4i", full_text)
assert re.search(r"Theorem\s+B4j", full_text)
assert re.search(r"Corollary\s+B4k", full_text)
assert re.search(r"Corollary\s+B4l", full_text)
assert re.search(r"Proposition\s+B4m", full_text)
assert re.search(r"Proposition\s+B4n", full_text)
assert re.search(r"Conjecture\s+B4o", full_text)
assert re.search(r"Boundary-support\s+version", full_text)
assert re.search(r"Support-general\s+version", full_text)
assert re.search(r"Proposition\s+B6", full_text)
assert "\\cite{" not in full_text
print("validation OK")
