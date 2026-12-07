#!/usr/bin/env python3
"""Build a two-column, conference-style PDF from docs/paper.md.

The Markdown subset is intentionally small: headings, paragraphs, bullets,
pipe tables, block equations, and images.  The layout uses a full-width
title/abstract block on page 1, two columns thereafter, and a full-width
figure band that spans both columns.
"""
from __future__ import annotations

import os
import re
import sys
from xml.sax.saxutils import escape

from reportlab.lib import colors
from reportlab.lib.enums import TA_CENTER, TA_JUSTIFY, TA_LEFT
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.utils import ImageReader
from reportlab.platypus import (
    BaseDocTemplate,
    Frame,
    FrameBreak,
    Image,
    KeepTogether,
    NextPageTemplate,
    PageBreak,
    PageTemplate,
    Paragraph,
    Spacer,
    Table,
    TableStyle,
)

ROOT = os.path.dirname(os.path.abspath(__file__))
MD_PATH = os.path.join(ROOT, "paper.md")
PDF_PATH = os.path.join(ROOT, "paper.pdf")

PAGE_W, PAGE_H = A4
MARGIN = 46.0
COL_GAP = 16.0
COL_W = (PAGE_W - 2 * MARGIN - COL_GAP) / 2.0
TEXT_W = PAGE_W - 2 * MARGIN
HEADER_H = 272.0
FIGURE_BAND_H = 334.0

# ---------------------------------------------------------------------------
# Styles
# ---------------------------------------------------------------------------
TITLE = ParagraphStyle(
    "Title",
    fontName="Times-Bold",
    fontSize=17.4,
    leading=20.2,
    alignment=TA_CENTER,
    spaceAfter=5,
    textColor=colors.HexColor("#111111"),
)
SUBTITLE = ParagraphStyle(
    "Subtitle",
    fontName="Times-Italic",
    fontSize=11.4,
    leading=13.8,
    alignment=TA_CENTER,
    spaceAfter=8,
    textColor=colors.HexColor("#333333"),
)
AUTHOR = ParagraphStyle(
    "Author",
    fontName="Times-Bold",
    fontSize=10.6,
    leading=12.8,
    alignment=TA_CENTER,
    spaceAfter=1,
)
AFFIL = ParagraphStyle(
    "Affil",
    fontName="Times-Italic",
    fontSize=9.4,
    leading=11.2,
    alignment=TA_CENTER,
    textColor=colors.HexColor("#333333"),
)
EMAIL = ParagraphStyle(
    "Email",
    fontName="Times-Roman",
    fontSize=9.0,
    leading=10.8,
    alignment=TA_CENTER,
    textColor=colors.HexColor("#333333"),
    spaceBefore=2,
)
ABS_HEAD = ParagraphStyle(
    "AbsHead",
    fontName="Times-Bold",
    fontSize=9.4,
    leading=11.2,
    spaceBefore=8,
    spaceAfter=2,
)
ABSTRACT = ParagraphStyle(
    "Abstract",
    fontName="Times-Roman",
    fontSize=8.65,
    leading=10.55,
    alignment=TA_JUSTIFY,
    leftIndent=14,
    rightIndent=14,
    spaceAfter=2,
)
KEYWORDS = ParagraphStyle(
    "Keywords",
    fontName="Times-Roman",
    fontSize=8.2,
    leading=9.9,
    alignment=TA_LEFT,
    leftIndent=14,
    rightIndent=14,
    spaceBefore=4,
)
H1 = ParagraphStyle(
    "H1",
    fontName="Times-Bold",
    fontSize=10.7,
    leading=12.9,
    spaceBefore=7.5,
    spaceAfter=3,
    textColor=colors.HexColor("#111111"),
)
H2 = ParagraphStyle(
    "H2",
    fontName="Times-BoldItalic",
    fontSize=9.6,
    leading=11.6,
    spaceBefore=5.5,
    spaceAfter=1.8,
)
BODY = ParagraphStyle(
    "Body",
    fontName="Times-Roman",
    fontSize=9.05,
    leading=11.05,
    alignment=TA_JUSTIFY,
    firstLineIndent=9,
    spaceAfter=2.0,
)
BODY_NO_INDENT = ParagraphStyle(
    "BodyNoIndent",
    parent=BODY,
    firstLineIndent=0,
)
BULLET = ParagraphStyle(
    "Bullet",
    fontName="Times-Roman",
    fontSize=8.95,
    leading=10.9,
    alignment=TA_JUSTIFY,
    leftIndent=12,
    bulletIndent=2,
    spaceAfter=1.2,
)
EQUATION = ParagraphStyle(
    "Equation",
    fontName="Times-Italic",
    fontSize=9.0,
    leading=11.0,
    alignment=TA_CENTER,
    spaceBefore=4,
    spaceAfter=4,
)
CAPTION = ParagraphStyle(
    "Caption",
    fontName="Times-Italic",
    fontSize=7.7,
    leading=9.35,
    alignment=TA_JUSTIFY,
    spaceBefore=2.5,
    spaceAfter=2,
)
TABLE_HEAD = ParagraphStyle(
    "TableHead",
    fontName="Times-Bold",
    fontSize=6.85,
    leading=8.1,
    alignment=TA_LEFT,
)
TABLE_CELL = ParagraphStyle(
    "TableCell",
    fontName="Times-Roman",
    fontSize=6.75,
    leading=7.95,
    alignment=TA_LEFT,
)
REF = ParagraphStyle(
    "Ref",
    fontName="Times-Roman",
    fontSize=8.2,
    leading=9.85,
    alignment=TA_LEFT,
    leftIndent=13,
    firstLineIndent=-13,
    spaceAfter=1.6,
)

# ---------------------------------------------------------------------------
# Inline Markdown
# ---------------------------------------------------------------------------
def inline(text: str) -> str:
    text = escape(text)
    # Lightweight math notation: subscripts for the reward symbols.
    for token, repl in [
        ("R_verdict", "R<sub>verdict</sub>"),
        ("R_evidence", "R<sub>evidence</sub>"),
        ("R_calibration", "R<sub>calibration</sub>"),
        ("R_process", "R<sub>process</sub>"),
        ("w_v", "w<sub>v</sub>"),
        ("w_e", "w<sub>e</sub>"),
        ("w_c", "w<sub>c</sub>"),
        ("w_p", "w<sub>p</sub>"),
    ]:
        text = text.replace(token, repl)
    text = text.replace(" x ", " \u00d7 ")
    text = re.sub(r"\*\*(.+?)\*\*", r"<b>\1</b>", text)
    text = re.sub(r"(?<!\*)\*([^*]+?)\*(?!\*)", r"<i>\1</i>", text)
    text = re.sub(r"`([^`]+)`", r'<font name="Courier">\1</font>', text)
    return text


def split_table_row(line: str):
    line = line.strip()
    if line.startswith("|"):
        line = line[1:]
    if line.endswith("|"):
        line = line[:-1]
    return [c.strip() for c in line.split("|")]


def make_table(lines, col_width):
    header = split_table_row(lines[0])
    rows = []
    for line in lines[2:]:
        cells = split_table_row(line)
        if len(cells) < len(header):
            cells += [""] * (len(header) - len(cells))
        rows.append(cells[: len(header)])

    n = len(header)
    if n == 4 and header[0].lower() == "task":
        if "disease" in header[1].lower():
            widths = [94, 56, 52, 36]
        else:
            widths = [100, 42, 52, 24]
    elif n == 5 and header[0].lower() == "type":
        widths = [52, 45, 45, 45, 45]
    else:
        widths = [col_width / n] * n
    scale = col_width / sum(widths)
    widths = [w * scale for w in widths]

    data = [[Paragraph(inline(c), TABLE_HEAD) for c in header]]
    for r in rows:
        data.append([Paragraph(inline(c), TABLE_CELL) for c in r])
    table = Table(data, colWidths=widths, repeatRows=1, hAlign="LEFT")
    table.setStyle(
        TableStyle(
            [
                ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#ededed")),
                ("TEXTCOLOR", (0, 0), (-1, 0), colors.HexColor("#111111")),
                ("GRID", (0, 0), (-1, -1), 0.25, colors.HexColor("#b8b8b8")),
                ("VALIGN", (0, 0), (-1, -1), "TOP"),
                ("LEFTPADDING", (0, 0), (-1, -1), 2.6),
                ("RIGHTPADDING", (0, 0), (-1, -1), 2.6),
                ("TOPPADDING", (0, 0), (-1, -1), 2.0),
                ("BOTTOMPADDING", (0, 0), (-1, -1), 2.0),
            ]
        )
    )
    return table


# ---------------------------------------------------------------------------
# Parse front matter and abstract
# ---------------------------------------------------------------------------
def read_source():
    with open(MD_PATH, encoding="utf-8") as f:
        raw = f.read().splitlines()
    if not raw or raw[0].strip() != "---":
        raise SystemExit("paper.md must start with YAML front matter")
    end = raw.index("---", 1)
    meta = {}
    for line in raw[1:end]:
        if ":" in line:
            k, v = line.split(":", 1)
            meta[k.strip()] = v.strip()
    body = raw[end + 1 :]

    # Abstract is the first "# Abstract" block.
    try:
        start = next(i for i, l in enumerate(body) if l.strip() == "# Abstract")
    except StopIteration:
        raise SystemExit("paper.md must contain '# Abstract'")
    try:
        nxt = next(i for i in range(start + 1, len(body)) if body[i].startswith("# "))
    except StopIteration:
        nxt = len(body)
    abstract_lines = body[start + 1 : nxt]
    body = body[:start] + body[nxt:]

    abstract_paras = []
    keywords = None
    buf = []
    for line in abstract_lines + [""]:
        if not line.strip():
            if buf:
                txt = " ".join(x.strip() for x in buf).strip()
                if txt.lower().startswith("**keywords:**"):
                    keywords = txt
                else:
                    abstract_paras.append(txt)
                buf = []
        else:
            buf.append(line)
    return meta, abstract_paras, keywords, body


# ---------------------------------------------------------------------------
# Body flowables
# ---------------------------------------------------------------------------
def body_flowables(lines, base_dir):
    out = []
    refs = []
    i = 0
    in_refs = False
    wide_figure = False
    wide_band = 334

    def flush_paragraph(buf):
        if not buf:
            return
        text = " ".join(x.strip() for x in buf).strip()
        if not text:
            return
        if in_refs and text.startswith("["):
            refs.append(Paragraph(inline(text), REF))
        else:
            out.append(Paragraph(inline(text), BODY))

    buf = []
    while i < len(lines):
        line = lines[i]
        stripped = line.strip()

        if stripped == "":
            flush_paragraph(buf)
            buf = []
            i += 1
            continue

        mwide = re.match(r"\[\[WIDE_FIGURE(?::(\d+))?\]\]$", stripped)
        if mwide:
            flush_paragraph(buf)
            buf = []
            wide_figure = True
            wide_band = int(mwide.group(1)) if mwide.group(1) else 334
            i += 1
            continue
        if stripped == "[[/WIDE_FIGURE]]":
            wide_figure = False
            i += 1
            continue

        if stripped.startswith("# "):
            flush_paragraph(buf)
            buf = []
            title = stripped[2:].strip()
            in_refs = title.lower().startswith("references")
            out.append(Paragraph(inline(title), H1))
            i += 1
            continue

        if stripped.startswith("## "):
            flush_paragraph(buf)
            buf = []
            out.append(Paragraph(inline(stripped[3:].strip()), H2))
            i += 1
            continue

        if stripped.startswith("|"):
            flush_paragraph(buf)
            buf = []
            table_lines = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                table_lines.append(lines[i])
                i += 1
            if len(table_lines) >= 2:
                out.append(KeepTogether([make_table(table_lines, COL_W), Spacer(1, 4)]))
            continue

        if stripped.startswith("- "):
            flush_paragraph(buf)
            buf = []
            while i < len(lines) and lines[i].strip().startswith("- "):
                item = lines[i].strip()[2:].strip()
                out.append(Paragraph(inline(item), BULLET, bulletText="\u2022"))
                i += 1
            out.append(Spacer(1, 2))
            continue

        if stripped.startswith("> "):
            flush_paragraph(buf)
            buf = []
            out.append(Paragraph(inline(stripped[2:].strip()), EQUATION))
            i += 1
            continue

        m = re.match(r"!\[(.*?)\]\((.*?)\)", stripped)
        if m:
            flush_paragraph(buf)
            buf = []
            caption, rel = m.group(1), m.group(2)
            path = rel if os.path.isabs(rel) else os.path.join(base_dir, rel)
            iw, ih = ImageReader(path).getSize()
            if wide_figure:
                width = TEXT_W
                height = width * ih / iw
                out.append(NextPageTemplate(f"figure_top_{wide_band}"))
                out.append(PageBreak())
                out.append(Image(path, width=width, height=height))
                out.append(Paragraph(inline(caption), CAPTION))
                out.append(FrameBreak())
                out.append(NextPageTemplate("two_col"))
            else:
                width = COL_W
                height = width * ih / iw
                out.append(KeepTogether([Image(path, width=width, height=height), Paragraph(inline(caption), CAPTION)]))
            i += 1
            continue

        buf.append(line)
        i += 1

    flush_paragraph(buf)
    if refs:
        mid = (len(refs) + 1) // 2
        left = refs[:mid]
        right = refs[mid:]
        ref_table = Table([[left, right]], colWidths=[COL_W, COL_W], hAlign="LEFT")
        ref_table.setStyle(
            TableStyle(
                [
                    ("VALIGN", (0, 0), (-1, -1), "TOP"),
                    ("LEFTPADDING", (0, 0), (-1, -1), 0),
                    ("RIGHTPADDING", (0, 0), (-1, -1), 8),
                    ("TOPPADDING", (0, 0), (-1, -1), 0),
                    ("BOTTOMPADDING", (0, 0), (-1, -1), 0),
                ]
            )
        )
        out.append(ref_table)
    return out


# ---------------------------------------------------------------------------
# Document layout
# ---------------------------------------------------------------------------
def footer(canvas, doc):
    canvas.saveState()
    canvas.setFont("Times-Roman", 7.8)
    canvas.setFillColor(colors.HexColor("#555555"))
    canvas.drawString(MARGIN, 27, "Frontier Life Science Bench 1.0 Seed")
    canvas.drawRightString(PAGE_W - MARGIN, 27, str(doc.page))
    canvas.restoreState()


def build():
    meta, abstract_paras, keywords, body_lines = read_source()

    doc = BaseDocTemplate(
        PDF_PATH,
        pagesize=A4,
        leftMargin=MARGIN,
        rightMargin=MARGIN,
        topMargin=MARGIN,
        bottomMargin=MARGIN,
        title=meta.get("title", "Frontier Life Science Bench 1.0 Seed"),
        author=meta.get("author", "Scaling"),
        subject=meta.get("title", ""),
        creator="docs/build_paper.py",
    )

    first = PageTemplate(
        id="first",
        frames=[
            Frame(MARGIN, PAGE_H - MARGIN - HEADER_H, TEXT_W, HEADER_H, id="header",
                  leftPadding=0, rightPadding=0, topPadding=0, bottomPadding=0),
            Frame(MARGIN, MARGIN, COL_W, PAGE_H - 2 * MARGIN - HEADER_H - 10, id="left",
                  leftPadding=0, rightPadding=0, topPadding=0, bottomPadding=0),
            Frame(MARGIN + COL_W + COL_GAP, MARGIN, COL_W, PAGE_H - 2 * MARGIN - HEADER_H - 10, id="right",
                  leftPadding=0, rightPadding=0, topPadding=0, bottomPadding=0),
        ],
        onPage=footer,
    )
    two_col = PageTemplate(
        id="two_col",
        frames=[
            Frame(MARGIN, MARGIN, COL_W, PAGE_H - 2 * MARGIN, id="left",
                  leftPadding=0, rightPadding=0, topPadding=0, bottomPadding=0),
            Frame(MARGIN + COL_W + COL_GAP, MARGIN, COL_W, PAGE_H - 2 * MARGIN, id="right",
                  leftPadding=0, rightPadding=0, topPadding=0, bottomPadding=0),
        ],
        onPage=footer,
    )
    def figure_template(band_h):
        return PageTemplate(
            id=f"figure_top_{band_h}",
            frames=[
                Frame(MARGIN, PAGE_H - MARGIN - band_h, TEXT_W, band_h, id="figure",
                      leftPadding=0, rightPadding=0, topPadding=0, bottomPadding=0),
                Frame(MARGIN, MARGIN, COL_W, PAGE_H - 2 * MARGIN - band_h - 10, id="left",
                      leftPadding=0, rightPadding=0, topPadding=0, bottomPadding=0),
                Frame(MARGIN + COL_W + COL_GAP, MARGIN, COL_W, PAGE_H - 2 * MARGIN - band_h - 10, id="right",
                      leftPadding=0, rightPadding=0, topPadding=0, bottomPadding=0),
            ],
            onPage=footer,
        )
    doc.addPageTemplates([first, two_col] + [figure_template(h) for h in (210, 230, 250, 275, 300, 330, 334)])

    story = [NextPageTemplate("two_col")]
    if meta.get("logo"):
        logo_path = os.path.join(ROOT, meta["logo"])
        liw, lih = ImageReader(logo_path).getSize()
        logo_w = 120.0
        logo = Image(logo_path, width=logo_w, height=logo_w * lih / liw)
        logo.hAlign = "CENTER"
        story.append(logo)
        story.append(Spacer(1, 5))
    story.append(Paragraph(inline(meta.get("title", "")), TITLE))
    if meta.get("subtitle"):
        story.append(Paragraph(inline(meta["subtitle"]), SUBTITLE))
    story.append(Paragraph(inline(meta.get("author", "")), AUTHOR))
    if meta.get("affiliation"):
        story.append(Paragraph(inline(meta["affiliation"]), AFFIL))
    if meta.get("email"):
        story.append(Paragraph(inline(meta["email"]), EMAIL))
    story.append(Paragraph("Abstract", ABS_HEAD))
    for p in abstract_paras:
        story.append(Paragraph(inline(p), ABSTRACT))
    if keywords:
        story.append(Paragraph(inline(keywords), KEYWORDS))
    story.append(FrameBreak())

    story.extend(body_flowables(body_lines, ROOT))
    doc.build(story)
    print("wrote", PDF_PATH)


if __name__ == "__main__":
    build()
