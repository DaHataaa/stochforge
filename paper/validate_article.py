from __future__ import annotations

import re
import zipfile
from pathlib import Path

import fitz
from docx import Document

ROOT = Path(__file__).resolve().parents[1]
PAPER = ROOT / 'paper'
md = (PAPER / 'project_a.md').read_text(encoding='utf-8')

print('=== Markdown checks ===')
print('lines:', len(md.splitlines()), 'chars:', len(md))
print('inline math open/close:', md.count('\\('), md.count('\\)'))
print('display math open/close:', md.count('\\['), md.count('\\]'))
print('remaining \\rm:', md.count('\\rm'))
print('sections:', [l for l in md.splitlines() if l.startswith('## ')])

html = (PAPER / 'project_a.html').read_text(encoding='utf-8')
print('\n=== HTML checks ===')
print('size:', len(html))
print('<math> tags:', html.count('<math'), '</math>:', html.count('</math>'))
print('fallback class math:', html.count('class="math'))
print('raw inline math \\(:', html.count('\\('))
print('embedded png data URIs:', html.count('data:image/png;base64'))
print('<img tags:', html.count('<img'))
print('has title:', 'Observed semi-Markov entropy production' in html)
print('has Figure 1/2:', 'Figure 1.' in html, 'Figure 2.' in html)

tex = (PAPER / 'project_a.tex').read_text(encoding='utf-8')
print('\n=== LaTeX checks ===')
print('size:', len(tex))
print('braces open/close:', tex.count('{'), tex.count('}'))
print('non-ascii chars:', sorted(set(ch for ch in tex if ord(ch) > 127))[:30])
print('begin/end document:', tex.count('\\begin{document}'), tex.count('\\end{document}'))
print('includegraphics:', len(re.findall(r'\\includegraphics', tex)))
print('top lines:')
for line in tex.splitlines()[:45]:
    print(' ', line)

docx_path = PAPER / 'project_a.docx'
print('\n=== DOCX checks ===')
doc = Document(docx_path)
print('paragraphs:', len(doc.paragraphs), 'tables:', len(doc.tables))
with zipfile.ZipFile(docx_path) as z:
    xml = z.read('word/document.xml').decode('utf-8')
    names = z.namelist()
print('OMML oMath count:', xml.count('<m:oMath'))
print('media files:', [n for n in names if n.startswith('word/media/')])
print('paragraph headings:', [(p.style.name, p.text[:65]) for p in doc.paragraphs[:18]])
print('contains raw \\rm:', '\\rm' in xml, 'contains raw \\(:', '\\(' in xml)

pdf_path = PAPER / 'project_a.pdf'
print('\n=== PDF checks ===')
pdf = fitz.open(pdf_path)
print('pages:', pdf.page_count)
print('page sizes:', [(round(p.rect.width), round(p.rect.height)) for p in pdf][:3])
full_text = '\n'.join(page.get_text() for page in pdf)
print('text chars:', len(full_text))
for needle in ['Observed semi-Markov entropy production', 'Abstract', 'Theorem A14', 'References']:
    print(f'contains {needle!r}:', needle in full_text)
print('first page text sample:')
print(pdf[0].get_text()[:1200])
print('validation OK')
