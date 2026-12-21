"""Build Project A or Project B article in HTML, LaTeX, DOCX and PDF formats.

Usage:
    python paper/build_article.py            # Project A (default)
    python paper/build_article.py --project b
"""

from __future__ import annotations

import argparse
import re
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path

import pypandoc

ROOT = Path(__file__).resolve().parents[1]
PAPER = ROOT / "paper"
REF_HEADING = "## References"
REF_ENTRY_RE = re.compile(
    r"^(\d+)\.\s+<!--\s*ref:([A-Za-z0-9_-]+)\s*-->\s*(.*)$"
)
REF_TAG_RE = re.compile(r"<!--\s*ref:[A-Za-z0-9_-]+\s*-->\s*")
CITE_RE = re.compile(r"\\cite\{([^}]+)\}")
FORMAT = "markdown+tex_math_single_backslash+pipe_tables"
PANDOC = pypandoc.get_pandoc_path()
AUTHOR = "Danila Hatuncev"

TITLE_A = (
    "Observed semi-Markov entropy production and hidden dissipation "
    "in coarse-grained Markov chains"
)
TITLE_B = "A symmetric-tilt Loewner obstruction to tight Markovian coarse-grainings"


@dataclass(frozen=True)
class ArticleSpec:
    key: str
    stem: str
    source: Path
    title: str
    author: str
    css: Path


ARTICLES = {
    "a": ArticleSpec(
        key="a",
        stem="project_a",
        source=PAPER / "project_a.md",
        title=TITLE_A,
        author=AUTHOR,
        css=PAPER / "project_a.css",
    ),
    "b": ArticleSpec(
        key="b",
        stem="project_b",
        source=PAPER / "project_b.md",
        title=TITLE_B,
        author=AUTHOR,
        css=PAPER / "project_b.css",
    ),
}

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


def parse_references(lines, source: Path):
    """Return the start of the reference section and its keyed entries."""
    try:
        start = next(
            i for i, line in enumerate(lines) if line.strip() == REF_HEADING
        )
    except StopIteration as exc:
        raise SystemExit(f"missing {REF_HEADING!r} section in {source}") from exc
    entries = []
    current = None
    for raw in lines[start + 1 :]:
        match = REF_ENTRY_RE.match(raw)
        if match:
            if current is not None:
                entries.append(current)
            current = {
                "number": int(match.group(1)),
                "key": match.group(2),
                "text": match.group(3).strip(),
            }
        elif raw.startswith(" ") and raw.strip() and current is not None:
            current["text"] += " " + raw.strip()
        elif raw.strip() and current is not None:
            raise SystemExit(f"unexpected line in References: {raw!r}")
    if current is not None:
        entries.append(current)
    if not entries:
        raise SystemExit("References section has no keyed entries")
    keys = [entry["key"] for entry in entries]
    numbers = [entry["number"] for entry in entries]
    if len(set(keys)) != len(keys):
        raise SystemExit("duplicate citation key in References")
    if numbers != list(range(1, len(entries) + 1)):
        raise SystemExit("References must be numbered consecutively from 1")
    return start, entries


def citation_numbers(citation_body, key_to_number):
    keys = [key.strip() for key in citation_body.split(",") if key.strip()]
    if not keys:
        raise SystemExit("empty \\cite{}")
    missing = [key for key in keys if key not in key_to_number]
    if missing:
        raise SystemExit(f"undefined citation key(s): {', '.join(missing)}")
    return sorted(dict.fromkeys(key_to_number[key] for key in keys))


def render_text_citations(text, key_to_number):
    def replacement(match):
        numbers = citation_numbers(match.group(1), key_to_number)
        return "[" + ", ".join(str(n) for n in numbers) + "]"

    return CITE_RE.sub(replacement, text)


def latex_bibliography(entries):
    lines = [r"\begin{thebibliography}{99}", ""]
    for entry in entries:
        tex = pypandoc.convert_text(
            entry["text"], "latex", format="markdown+pipe_tables"
        ).strip()
        lines.append(r"\bibitem{" + entry["key"] + "}")
        lines.append(tex)
        lines.append("")
    lines.append(r"\end{thebibliography}")
    return "\n".join(lines)


def prepare_source(spec: ArticleSpec, target):
    """Write a Pandoc body with resolved citations for the target format."""
    text = spec.source.read_text(encoding="utf-8")
    lines = text.splitlines()
    if lines and lines[0].startswith("# "):
        lines = lines[1:]
        while lines and not lines[0].strip():
            lines = lines[1:]
    ref_start, entries = parse_references(lines, spec.source)
    key_to_number = {
        entry["key"]: entry["number"] for entry in entries
    }
    body = "\n".join(lines[:ref_start]).rstrip()
    used = {
        key.strip()
        for match in CITE_RE.finditer(body)
        for key in match.group(1).split(",")
        if key.strip()
    }
    unknown = sorted(used - set(key_to_number))
    if unknown:
        raise SystemExit(f"citation key(s) absent from References: {', '.join(unknown)}")
    if target == "latex":
        body += "\n\n" + latex_bibliography(entries) + "\n"
    else:
        body = render_text_citations(body, key_to_number)
        references = "\n".join(lines[ref_start:])
        references = REF_TAG_RE.sub("", references)
        body += "\n\n" + references + "\n"
    stripped = PAPER / f"_{spec.stem}_body.{target}.md"
    stripped.write_text(body, encoding="utf-8")
    return stripped


def build_html(spec: ArticleSpec, body):
    out = PAPER / f"{spec.stem}.html"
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
            f"--css={spec.css}",
            f"--metadata=title:{spec.title}",
            f"--metadata=author:{spec.author}",
            "--metadata=lang:en",
            "-o",
            str(out),
        ]
    )
    return out


def build_latex(spec: ArticleSpec, body):
    out = PAPER / f"{spec.stem}.tex"
    header = PAPER / f"_{spec.stem}_header.tex"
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
            f"--metadata=title:{spec.title}",
            f"--metadata=author:{spec.author}",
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


def build_docx(spec: ArticleSpec, body):
    out = PAPER / f"{spec.stem}.docx"
    run(
        [
            PANDOC,
            str(body),
            "-f",
            FORMAT,
            "-t",
            "docx",
            f"--metadata=title:{spec.title}",
            f"--metadata=author:{spec.author}",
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


def build_pdf(spec: ArticleSpec):
    docx = PAPER / f"{spec.stem}.docx"
    pdf = PAPER / f"{spec.stem}.pdf"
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


def build_project(spec: ArticleSpec):
    bodies = {}
    try:
        for target in ("html", "latex", "docx"):
            bodies[target] = prepare_source(spec, target)
        out_html = build_html(spec, bodies["html"])
        out_tex = build_latex(spec, bodies["latex"])
        out_docx = build_docx(spec, bodies["docx"])
        out_pdf = build_pdf(spec)
    finally:
        for body in bodies.values():
            body.unlink(missing_ok=True)
    return out_html, out_tex, out_docx, out_pdf


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--project", choices=sorted(ARTICLES), default="a",
        help="which manuscript to build (default: a)",
    )
    args = parser.parse_args()
    spec = ARTICLES[args.project]
    for p in build_project(spec):
        print(p.name, p.stat().st_size)
