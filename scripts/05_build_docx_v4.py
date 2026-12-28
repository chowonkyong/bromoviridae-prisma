#!/usr/bin/env python3
"""Build manuscript DOCX from the Markdown draft (Times 12, double spacing,
page numbers, continuous line numbers, embedded figures and tables)."""
import re
from pathlib import Path
from docx import Document
from docx.shared import Pt, Inches, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml.ns import qn
from docx.oxml import OxmlElement

BASE = Path(__file__).resolve().parent.parent
md = (BASE/"Bromoviridae_PRISMA_manuscript_v4.md").read_text()
doc = Document()
sec = doc.sections[0]
sec.top_margin = sec.bottom_margin = Inches(1)
sec.left_margin = sec.right_margin = Inches(1)
# continuous line numbers
ln = OxmlElement("w:lnNumType"); ln.set(qn("w:countBy"), "1"); ln.set(qn("w:restart"), "continuous")
sec._sectPr.append(ln)
# page number footer
footer_p = sec.footer.paragraphs[0]; footer_p.alignment = WD_ALIGN_PARAGRAPH.CENTER
run = footer_p.add_run()
fld = OxmlElement("w:fldSimple"); fld.set(qn("w:instr"), "PAGE")
run._r.append(fld)

style = doc.styles["Normal"]
style.font.name = "Times New Roman"; style.font.size = Pt(12)
style.paragraph_format.space_after = Pt(6)
style.paragraph_format.line_spacing = 2.0

def add_rich(par, text, size=12, bold_all=False):
    for tok in re.split(r"(\*\*.+?\*\*|\*.+?\*)", text):
        if not tok: continue
        r = par.add_run(tok.strip("*"))
        r.font.name = "Times New Roman"; r.font.size = Pt(size)
        if tok.startswith("**") or bold_all: r.bold = True
        elif tok.startswith("*"): r.italic = True

lines = md.splitlines(); i = 0
while i < len(lines):
    line = lines[i].strip(); i += 1
    if not line: continue
    m = re.match(r"!\[.*?\]\((.+?)\)", line)
    if m:
        p = doc.add_paragraph(); p.alignment = WD_ALIGN_PARAGRAPH.CENTER
        p.paragraph_format.line_spacing = 1.0
        p.add_run().add_picture(str(BASE/m.group(1)), width=Inches(6.3))
        continue
    if line.startswith("|"):
        rows = []
        while line.startswith("|"):
            rows.append([c.strip() for c in line.strip("|").split("|")])
            if i >= len(lines): break
            line = lines[i].strip(); i += 1
        rows = [r for r in rows if not all(set(c) <= set("- ") for c in r)]
        table = doc.add_table(rows=len(rows), cols=len(rows[0]))
        table.style = "Table Grid"
        for ri, row in enumerate(rows):
            for ci, cell in enumerate(row):
                p = table.cell(ri, ci).paragraphs[0]
                p.paragraph_format.line_spacing = 1.0
                add_rich(p, cell, size=9, bold_all=(ri == 0))
        doc.add_paragraph()
        continue
    if line.startswith("# "):
        p = doc.add_paragraph(); p.alignment = WD_ALIGN_PARAGRAPH.CENTER
        add_rich(p, line[2:], size=16, bold_all=True)
    elif line.startswith("## "):
        p = doc.add_paragraph(); add_rich(p, line[3:], size=13, bold_all=True)
    elif line.startswith("### "):
        p = doc.add_paragraph(); add_rich(p, line[4:], size=12, bold_all=True)
    else:
        p = doc.add_paragraph(); add_rich(p, line)

out = BASE/"Bromoviridae_PRISMA_manuscript_v4.docx"
doc.save(out); print(out)
