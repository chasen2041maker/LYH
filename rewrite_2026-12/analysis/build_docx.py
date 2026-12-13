"""Convert the rewritten Markdown manuscript into a formatted Word document.

Handles headings, paragraphs with inline bold/italic/code, pipe tables, images,
blockquote call-outs, and ordered/unordered lists. Chinese text is set in 宋体
with Times New Roman for Latin characters; headings use 黑体.
"""
import re
import sys
from pathlib import Path

from docx import Document
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_BREAK
from docx.oxml.ns import qn
from docx.shared import Cm, Pt, RGBColor

BODY_CJK, BODY_LAT, HEAD_CJK = "宋体", "Times New Roman", "黑体"


def set_fonts(run, cjk=BODY_CJK, lat=BODY_LAT, size=None, bold=None, italic=None,
              color=None, mono=False):
    if mono:
        cjk = lat = "Consolas"
    run.font.name = lat
    rpr = run._element.get_or_add_rPr()
    rf = rpr.find(qn("w:rFonts"))
    if rf is None:
        rf = rpr.makeelement(qn("w:rFonts"), {})
        rpr.insert(0, rf)
    rf.set(qn("w:ascii"), lat)
    rf.set(qn("w:hAnsi"), lat)
    rf.set(qn("w:eastAsia"), cjk)
    if size:
        run.font.size = Pt(size)
    if bold is not None:
        run.bold = bold
    if italic is not None:
        run.italic = italic
    if color:
        run.font.color.rgb = RGBColor(*color)


TOKEN = re.compile(r"(\*\*.+?\*\*|\*[^*\n]+?\*|`[^`]+?`|!\[[^\]]*\]\([^)]+\)|\[[^\]]+\]\([^)]+\))")


def add_runs(par, text, size=10.5, base_bold=False):
    """Write inline Markdown into a paragraph."""
    for piece in TOKEN.split(text):
        if not piece:
            continue
        if piece.startswith("**") and piece.endswith("**"):
            set_fonts(par.add_run(piece[2:-2]), size=size, bold=True)
        elif piece.startswith("*") and piece.endswith("*") and len(piece) > 2:
            set_fonts(par.add_run(piece[1:-1]), size=size, italic=True, bold=base_bold)
        elif piece.startswith("`") and piece.endswith("`"):
            set_fonts(par.add_run(piece[1:-1]), size=size - 1, mono=True, bold=base_bold)
        elif re.fullmatch(r"\[[^\]]+\]\([^)]+\)", piece):
            m = re.fullmatch(r"\[([^\]]+)\]\(([^)]+)\)", piece)
            set_fonts(par.add_run(m.group(1)), size=size, bold=base_bold,
                      color=(0x0D, 0x5A, 0x64))
        else:
            set_fonts(par.add_run(piece), size=size, bold=base_bold)


def shade(cell_or_par, hexcolor):
    el = cell_or_par._element
    pr = el.find(qn("w:tcPr")) if el.tag.endswith("tc") else el.get_or_add_pPr()
    if pr is None:
        pr = el.makeelement(qn("w:tcPr"), {})
        el.insert(0, pr)
    shd = pr.makeelement(qn("w:shd"), {})
    shd.set(qn("w:val"), "clear")
    shd.set(qn("w:fill"), hexcolor)
    pr.append(shd)


def build(md_path, out_path, img_root):
    md = Path(md_path).read_text(encoding="utf-8")
    doc = Document()
    sec = doc.sections[0]
    sec.page_width, sec.page_height = Cm(21.0), Cm(29.7)
    for attr, v in (("left_margin", 2.6), ("right_margin", 2.6),
                    ("top_margin", 2.5), ("bottom_margin", 2.5)):
        setattr(sec, attr, Cm(v))
    normal = doc.styles["Normal"]
    normal.font.size = Pt(10.5)
    normal.font.name = BODY_LAT
    normal.element.rPr.rFonts.set(qn("w:eastAsia"), BODY_CJK)
    normal.paragraph_format.space_after = Pt(6)
    normal.paragraph_format.line_spacing = 1.45

    lines = md.split("\n")
    i = 0
    while i < len(lines):
        ln = lines[i]
        s = ln.strip()

        if not s:
            i += 1
            continue

        if s == "---":
            i += 1
            continue

        # ---------------- images ----------------
        m = re.fullmatch(r"!\[([^\]]*)\]\(([^)]+)\)", s)
        if m:
            path = Path(img_root) / Path(m.group(2)).name
            if path.exists():
                p = doc.add_paragraph()
                p.alignment = WD_ALIGN_PARAGRAPH.CENTER
                p.paragraph_format.space_before = Pt(8)
                p.paragraph_format.space_after = Pt(2)
                p.add_run().add_picture(str(path), width=Cm(15.3))
            i += 1
            continue

        # ---------------- headings ----------------
        if s.startswith("#"):
            lvl = len(s) - len(s.lstrip("#"))
            txt = s.lstrip("#").strip()
            # Table captions sit one level below section headings so the
            # navigation outline stays readable.
            if lvl == 3 and re.match(r"(\u8868|\u8865\u5145\u8868)\s", txt):
                lvl = 4
            # Use the built-in Heading styles so Word builds a navigation
            # outline / TOC; run-level formatting below keeps the look.
            try:
                p = doc.add_paragraph(style="Heading %d" % min(lvl, 4))
            except KeyError:
                p = doc.add_paragraph()
            p.paragraph_format.keep_with_next = True
            p.paragraph_format.space_before = Pt(16 if lvl <= 2 else 11)
            p.paragraph_format.space_after = Pt(5)
            p.paragraph_format.line_spacing = 1.3
            if lvl == 1:
                p.alignment = WD_ALIGN_PARAGRAPH.CENTER
                p.paragraph_format.space_before = Pt(0)
                set_fonts(p.add_run(txt), cjk=HEAD_CJK, size=16, bold=True)
            else:
                size = {2: 13.5, 3: 12, 4: 11}.get(lvl, 10.5)
                set_fonts(p.add_run(txt), cjk=HEAD_CJK, size=size, bold=True,
                          color=(0x16, 0x2B, 0x37))
            i += 1
            continue

        # ---------------- tables ----------------
        if s.startswith("|"):
            rows = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                cells = [c.strip() for c in lines[i].strip().strip("|").split("|")]
                if not all(re.fullmatch(r":?-{2,}:?", c) for c in cells):
                    rows.append(cells)
                i += 1
            if rows:
                ncol = max(len(r) for r in rows)
                t = doc.add_table(rows=len(rows), cols=ncol)
                t.style = "Table Grid"
                t.alignment = WD_TABLE_ALIGNMENT.CENTER
                for ri, row in enumerate(rows):
                    for cj in range(ncol):
                        cell = t.cell(ri, cj)
                        cell.paragraphs[0].text = ""
                        par = cell.paragraphs[0]
                        par.paragraph_format.space_after = Pt(1)
                        par.paragraph_format.space_before = Pt(1)
                        par.paragraph_format.line_spacing = 1.12
                        txt = row[cj] if cj < len(row) else ""
                        txt = txt.replace("&nbsp;", " ")
                        txt = re.sub(r"\^([a-z])\^", r"（\1）", txt)
                        add_runs(par, txt, size=9, base_bold=(ri == 0))
                        if ri == 0:
                            shade(cell, "EDF2F4")
                        if cj > 0:
                            par.alignment = WD_ALIGN_PARAGRAPH.CENTER
                doc.add_paragraph().paragraph_format.space_after = Pt(2)
            continue

        # ---------------- blockquote call-out ----------------
        if s.startswith(">"):
            buf = []
            while i < len(lines) and lines[i].strip().startswith(">"):
                buf.append(lines[i].strip().lstrip(">").strip())
                i += 1
            p = doc.add_paragraph()
            p.paragraph_format.left_indent = Cm(0.7)
            p.paragraph_format.space_before = Pt(4)
            p.paragraph_format.space_after = Pt(8)
            add_runs(p, " ".join(x for x in buf if x), size=9.5)
            for r in p.runs:
                r.font.color.rgb = RGBColor(0x52, 0x66, 0x73)
            shade(p, "F7F9FA")
            continue

        # ---------------- lists ----------------
        m = re.match(r"^(\d+)\.\s+(.*)", s)
        if m or s.startswith(("- ", "* ")):
            p = doc.add_paragraph()
            p.paragraph_format.left_indent = Cm(0.75)
            p.paragraph_format.first_line_indent = Cm(-0.75)
            p.paragraph_format.space_after = Pt(3)
            marker = f"{m.group(1)}. " if m else "・"
            body = m.group(2) if m else s[2:]
            set_fonts(p.add_run(marker), size=10.5)
            add_runs(p, body)
            i += 1
            continue

        # ---------------- ordinary paragraph ----------------
        p = doc.add_paragraph()
        add_runs(p, s)
        i += 1

    doc.save(out_path)
    return out_path


if __name__ == "__main__":
    out = build(sys.argv[1], sys.argv[2], sys.argv[3])
    print("written:", out, Path(out).stat().st_size / 1e6, "MB")
