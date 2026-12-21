"""Build the Project A article in HTML, LaTeX, DOCX and PDF formats."""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import pypandoc

ROOT = Path(__file__).resolve().parents[1]
PAPER = ROOT / "paper"
SRC = PAPER / "project_a.md"
FORMAT = "markdown+tex_math_single_backslash+pipe_tables"
PANDOC = pypandoc.get_pandoc_path()
TITLE = (
    "Observed semi-Markov entropy production and hidden dissipation "
    "in coarse-grained Markov chains"
)
AUTHOR = "Daniil"

HEADER_TEX = r"""
\usepackage{geometry}
\geometry{margin=2.3cm}
\usepackage{amsmath,amssymb}
\usepackage{graphicx}
\usepackage{booktabs}
\usepackage{longtable}
\usepackage{array}
\usepackage{caption}
\usepackage{microtype}
\usepackage[hidelinks]{hyperref}
\usepackage{xcolor}
\setlength{\parskip}{0.45em}
\setlength{\parindent}{0pt}
\renewcommand{\arraystretch}{1.12}
\captionsetup{font=small,labelfont=bf}
"""


def run(cmd, cwd=PAPER):
    print("+", " ".join(str(x) for x in cmd[:6]), "...")
    proc = subprocess.run(cmd, cwd=str(cwd), capture_output=True, text=True)
    if proc.returncode != 0:
        sys.stderr.write(proc.stdout + "\n" + proc.stderr + "\n")
        raise SystemExit(proc.returncode)
    if proc.stderr.strip():
        print(proc.stderr.strip())
    return proc.stdout


def prepare_source():
    """Copy the Markdown source without its H1 so metadata title is not duplicated."""
    text = SRC.read_text(encoding="utf-8")
    lines = text.splitlines()
    if lines and lines[0].startswith("# "):
        lines = lines[1:]
        while lines and not lines[0].strip():
            lines = lines[1:]
    stripped = PAPER / "_project_a_body.md"
    stripped.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return stripped


def build_html(body):
    out = PAPER / "project_a.html"
    run(
        [
            PANDOC,
            str(body),
            "-f",
            FORMAT,
            "-t",
            "html5",
            "--standalone",
            "--embed-resources",
            "--mathml",
            f"--css={PAPER / 'project_a.css'}",
            f"--metadata=title:{TITLE}",
            f"--metadata=author:{AUTHOR}",
            "--metadata=lang:en",
            "-o",
            str(out),
        ]
    )
    return out


def build_latex(body):
    out = PAPER / "project_a.tex"
    header = PAPER / "_header.tex"
    header.write_text(HEADER_TEX, encoding="utf-8")
    run(
        [
            PANDOC,
            str(body),
            "-f",
            FORMAT,
            "-t",
            "latex",
            "--standalone",
            f"--include-in-header={header}",
            "--variable=documentclass:article",
            "--variable=fontsize:11pt",
            f"--metadata=title:{TITLE}",
            f"--metadata=author:{AUTHOR}",
            "--metadata=lang:en",
            "-o",
            str(out),
        ]
    )
    header.unlink(missing_ok=True)
    # Make the standalone LaTeX source pdflatex-safe (ASCII only).
    tex = out.read_text(encoding="utf-8")
    tex = tex.replace("∎", r"\ensuremath{\blacksquare}")
    out.write_text(tex, encoding="utf-8")
    return out


def build_docx(body):
    out = PAPER / "project_a.docx"
    run(
        [
            PANDOC,
            str(body),
            "-f",
            FORMAT,
            "-t",
            "docx",
            f"--metadata=title:{TITLE}",
            f"--metadata=author:{AUTHOR}",
            "--metadata=lang:en",
            "--resource-path",
            str(PAPER),
            "-o",
            str(out),
        ]
    )
    # Word-friendly A4 page setup and footer page numbers.
    from docx import Document
    from docx.enum.text import WD_ALIGN_PARAGRAPH
    from docx.shared import Cm
    from docx.oxml import OxmlElement
    from docx.oxml.ns import qn

    doc = Document(out)
    # Keep each figure image together with its following caption.
    for para in doc.paragraphs:
        xml = para._p.xml
        if "<w:drawing" in xml or "<w:pict" in xml:
            para.paragraph_format.keep_with_next = True
            para.paragraph_format.keep_together = True
        if para.text.strip().startswith("Figure "):
            para.paragraph_format.keep_together = True
    for section in doc.sections:
        section.page_width = Cm(21.0)
        section.page_height = Cm(29.7)
        section.left_margin = Cm(2.25)
        section.right_margin = Cm(2.25)
        section.top_margin = Cm(2.1)
        section.bottom_margin = Cm(2.1)
        footer = section.footer
        p = footer.paragraphs[0] if footer.paragraphs else footer.add_paragraph()
        p.alignment = WD_ALIGN_PARAGRAPH.CENTER
        p.text = ""
        run_el = p.add_run()
        fld_begin = OxmlElement("w:fldChar")
        fld_begin.set(qn("w:fldCharType"), "begin")
        instr = OxmlElement("w:instrText")
        instr.set(qn("xml:space"), "preserve")
        instr.text = " PAGE "
        fld_end = OxmlElement("w:fldChar")
        fld_end.set(qn("w:fldCharType"), "end")
        run_el._r.append(fld_begin)
        run_el._r.append(instr)
        run_el._r.append(fld_end)
    doc.save(out)
    return out


def build_pdf():
    docx = PAPER / "project_a.docx"
    pdf = PAPER / "project_a.pdf"
    ps = f"""
$ErrorActionPreference = 'Stop'
$word = New-Object -ComObject Word.Application
$word.Visible = $false
$word.DisplayAlerts = 0
try {{
    $doc = $word.Documents.Open('{docx}')
    $doc.ExportAsFixedFormat('{pdf}', 17)
    $doc.Close($false)
}} finally {{
    $word.Quit()
    [System.Runtime.Interopservices.Marshal]::ReleaseComObject($word) | Out-Null
}}
"""
    run(["powershell", "-NoProfile", "-Command", ps], cwd=PAPER)
    return pdf


if __name__ == "__main__":
    body = prepare_source()
    try:
        out_html = build_html(body)
        out_tex = build_latex(body)
        out_docx = build_docx(body)
        out_pdf = build_pdf()
    finally:
        body.unlink(missing_ok=True)
    for p in (out_html, out_tex, out_docx, out_pdf):
        print(p.name, p.stat().st_size)
