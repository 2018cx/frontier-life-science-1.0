#!/usr/bin/env python3
"""Build the Frontier Life Science 1.0 technical report PDF from Markdown.

This is a small, dependency-light renderer for the subset of Markdown used in
docs/technical-report.md: headings, paragraphs, lists, pipe tables, fenced code,
images, and inline bold/italic/code/links. It is intentionally not a general
Markdown implementation.

Usage:
    /tmp/report-venv/bin/python docs/build_report.py
"""

from __future__ import annotations

import html
import re
from pathlib import Path

from reportlab.lib import colors
from reportlab.lib.enums import TA_CENTER, TA_JUSTIFY, TA_LEFT
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.lib.units import mm
from reportlab.platypus import (
    BaseDocTemplate,
    Frame,
    HRFlowable,
    Image,
    KeepTogether,
    NextPageTemplate,
    PageBreak,
    PageTemplate,
    Paragraph,
    Preformatted,
    Spacer,
    Table,
    TableStyle,
)
from reportlab.platypus.tableofcontents import TableOfContents

ROOT = Path(__file__).resolve().parent
MD_PATH = ROOT / "technical-report.md"
PDF_PATH = ROOT / "technical-report.pdf"

PAGE_W, PAGE_H = A4
MARGIN_X = 20 * mm
MARGIN_TOP = 22 * mm
MARGIN_BOTTOM = 20 * mm
CONTENT_W = PAGE_W - 2 * MARGIN_X

INK = colors.HexColor("#111111")
MUTED = colors.HexColor("#5A5A5A")
RULE = colors.HexColor("#B8B8B8")
HAIRLINE = colors.HexColor("#D8D8D8")
PALE = colors.HexColor("#F3F3F3")
ACCENT = colors.HexColor("#1F3A5F")
NAVY = INK
BLUE = ACCENT
GRAY = MUTED
LIGHT_GRAY = PALE
MID_GRAY = HAIRLINE
ORANGE = colors.HexColor("#8A3B12")

# ---------------------------------------------------------------------------
# Styles


def styles() -> dict[str, ParagraphStyle]:
    base = getSampleStyleSheet()
    s: dict[str, ParagraphStyle] = {}
    s["Body"] = ParagraphStyle(
        "Body",
        parent=base["BodyText"],
        fontName="Times-Roman",
        fontSize=10.2,
        leading=14.2,
        alignment=TA_JUSTIFY,
        spaceAfter=5.2,
        textColor=INK,
    )
    s["H1"] = ParagraphStyle(
        "H1",
        parent=base["Heading1"],
        fontName="Times-Bold",
        fontSize=14,
        leading=17,
        textColor=INK,
        spaceBefore=17,
        spaceAfter=6,
        keepWithNext=True,
    )
    s["H2"] = ParagraphStyle(
        "H2",
        parent=base["Heading2"],
        fontName="Times-Bold",
        fontSize=11.4,
        leading=14,
        textColor=INK,
        spaceBefore=11,
        spaceAfter=4,
        keepWithNext=True,
    )
    s["H3"] = ParagraphStyle(
        "H3",
        parent=base["Heading3"],
        fontName="Times-BoldItalic",
        fontSize=10.4,
        leading=13,
        textColor=INK,
        spaceBefore=8,
        spaceAfter=3,
        keepWithNext=True,
    )
    s["Bullet"] = ParagraphStyle(
        "Bullet",
        parent=s["Body"],
        leftIndent=12,
        bulletIndent=2,
        spaceAfter=3,
        alignment=TA_LEFT,
    )
    s["Numbered"] = ParagraphStyle(
        "Numbered",
        parent=s["Body"],
        leftIndent=15,
        bulletIndent=1,
        spaceAfter=3,
        alignment=TA_LEFT,
    )
    s["Code"] = ParagraphStyle(
        "Code",
        parent=base["Code"],
        fontName="Courier",
        fontSize=7.2,
        leading=9,
        leftIndent=0,
        spaceBefore=4,
        spaceAfter=8,
        backColor=PALE,
        borderColor=HAIRLINE,
        borderWidth=0.4,
        borderPadding=5,
    )
    s["Caption"] = ParagraphStyle(
        "Caption",
        parent=s["Body"],
        fontName="Times-Italic",
        fontSize=8.2,
        leading=10.5,
        alignment=TA_CENTER,
        textColor=MUTED,
        spaceBefore=3,
        spaceAfter=8,
        keepWithNext=True,
    )
    s["TableText"] = ParagraphStyle(
        "TableText",
        parent=base["BodyText"],
        fontName="Times-Roman",
        fontSize=7.2,
        leading=9,
        alignment=TA_LEFT,
        textColor=INK,
    )
    s["TableHeader"] = ParagraphStyle(
        "TableHeader",
        parent=s["TableText"],
        fontName="Times-Bold",
        textColor=INK,
    )
    s["Title"] = ParagraphStyle(
        "Title",
        parent=base["Title"],
        fontName="Times-Bold",
        fontSize=28,
        leading=33,
        textColor=INK,
        alignment=TA_CENTER,
        spaceAfter=7,
    )
    s["Subtitle"] = ParagraphStyle(
        "Subtitle",
        parent=s["Body"],
        fontName="Times-Roman",
        fontSize=13,
        leading=17,
        textColor=colors.HexColor("#2B2B2B"),
        alignment=TA_CENTER,
        spaceAfter=8,
    )
    s["Author"] = ParagraphStyle(
        "Author",
        parent=s["Body"],
        fontName="Times-Roman",
        fontSize=11,
        leading=14,
        textColor=INK,
        alignment=TA_CENTER,
        spaceAfter=2,
    )
    s["Affiliation"] = ParagraphStyle(
        "Affiliation",
        parent=s["Body"],
        fontName="Times-Roman",
        fontSize=8.8,
        leading=11,
        textColor=MUTED,
        alignment=TA_CENTER,
        spaceAfter=2,
    )
    s["Meta"] = ParagraphStyle(
        "Meta",
        parent=s["Body"],
        fontName="Times-Roman",
        fontSize=8.4,
        leading=11,
        textColor=MUTED,
        alignment=TA_CENTER,
        spaceAfter=0,
    )
    s["Kicker"] = ParagraphStyle(
        "Kicker",
        parent=s["Body"],
        fontName="Helvetica",
        fontSize=7.8,
        leading=10,
        textColor=ACCENT,
        alignment=TA_CENTER,
        spaceAfter=8,
    )
    s["MetaLabel"] = ParagraphStyle(
        "MetaLabel",
        parent=s["TableText"],
        fontName="Times-Bold",
        fontSize=8.6,
        leading=11,
        textColor=INK,
    )
    s["MetaValue"] = ParagraphStyle(
        "MetaValue",
        parent=s["TableText"],
        fontName="Times-Roman",
        fontSize=8.6,
        leading=11,
    )
    s["AbstractHeading"] = ParagraphStyle(
        "AbstractHeading",
        parent=s["H1"],
        fontName="Times-Bold",
        fontSize=10.5,
        leading=13,
        alignment=TA_CENTER,
        spaceBefore=8,
        spaceAfter=5,
    )
    s["Keywords"] = ParagraphStyle(
        "Keywords",
        parent=s["Body"],
        fontName="Times-Roman",
        fontSize=8.5,
        leading=11,
        textColor=MUTED,
        alignment=TA_LEFT,
        spaceBefore=5,
        spaceAfter=0,
    )
    s["TOCHeading"] = ParagraphStyle(
        "TOCHeading",
        parent=s["H1"],
        fontName="Times-Bold",
        fontSize=15,
        leading=18,
        alignment=TA_LEFT,
        spaceBefore=0,
        spaceAfter=4,
    )
    s["TOC0"] = ParagraphStyle(
        "TOC0",
        parent=s["Body"],
        fontName="Times-Bold",
        fontSize=9.4,
        leading=11.8,
        leftIndent=0,
        firstLineIndent=0,
        spaceBefore=2.4,
        spaceAfter=0,
        alignment=TA_LEFT,
    )
    s["TOC1"] = ParagraphStyle(
        "TOC1",
        parent=s["Body"],
        fontName="Times-Roman",
        fontSize=8.8,
        leading=10.6,
        leftIndent=14,
        firstLineIndent=0,
        spaceBefore=0,
        spaceAfter=0,
        alignment=TA_LEFT,
    )
    return s


# ---------------------------------------------------------------------------
# Inline Markdown


def inline(text: str) -> str:
    """Convert a small inline Markdown subset to ReportLab paragraph markup."""
    # Protect code spans first.
    codes: list[str] = []

    def stash(match: re.Match[str]) -> str:
        codes.append(match.group(1))
        return f"\x00CODE{len(codes) - 1}\x00"

    text = re.sub(r"`([^`]+)`", stash, text)
    text = html.escape(text, quote=False)

    # Links: [label](url)
    def link(match: re.Match[str]) -> str:
        label, url = match.group(1), match.group(2)
        return f'<link href="{html.escape(url, quote=True)}" color="#1F3A5F">{label}</link>'

    text = re.sub(r"\[([^\]]+)\]\(([^)]+)\)", link, text)
    # Bold before italic.
    text = re.sub(r"\*\*([^*]+)\*\*", r"<b>\1</b>", text)
    text = re.sub(r"(?<!\*)\*([^*\n]+)\*(?!\*)", r"<i>\1</i>", text)

    # Restore code spans, escaping their contents for XML.
    for i, code in enumerate(codes):
        safe = html.escape(code, quote=False)
        text = text.replace(f"\x00CODE{i}\x00", f'<font name="Courier" size="8">{safe}</font>')
    return text


# ---------------------------------------------------------------------------
# Markdown block parser


def is_table_line(line: str) -> bool:
    return line.strip().startswith("|") and line.strip().endswith("|")


def parse_table(lines: list[str]) -> tuple[list[str], list[list[str]]]:
    rows: list[list[str]] = []
    for line in lines:
        if re.match(r"^\|[\s:\-|]+\|$", line.strip()):
            continue
        cells = [c.strip() for c in line.strip().strip("|").split("|")]
        rows.append(cells)
    return rows[0], rows[1:]


def col_widths(header: list[str]) -> list[float]:
    n = len(header)
    joined = " ".join(header).lower()
    if n == 6 and "backing paper" in joined:
        weights = [0.055, 0.235, 0.10, 0.16, 0.37, 0.08]
    elif n == 3 and "what it checks" in joined:
        weights = [0.32, 0.07, 0.61]
    elif n == 3 and "what it asks" in joined:
        weights = [0.32, 0.07, 0.61]
    elif n == 3 and "root cause" in joined:
        weights = [0.31, 0.35, 0.34]
    elif n == 4 and "primary failure" in joined:
        weights = [0.26, 0.13, 0.09, 0.52]
    elif n == 2:
        weights = [0.16, 0.84]
    else:
        weights = [1.0 / n] * n
    return [CONTENT_W * w for w in weights]


def make_table(lines: list[str], s: dict[str, ParagraphStyle]) -> Table:
    header, body = parse_table(lines)
    data: list[list[Paragraph]] = []
    data.append([Paragraph(inline(c), s["TableHeader"]) for c in header])
    for row in body:
        row = row + [""] * (len(header) - len(row))
        data.append([Paragraph(inline(c), s["TableText"]) for c in row[: len(header)]])
    table = Table(data, colWidths=col_widths(header), repeatRows=1, hAlign="LEFT")
    style = [
        ("BACKGROUND", (0, 0), (-1, 0), PALE),
        ("TEXTCOLOR", (0, 0), (-1, 0), INK),
        ("LINEBELOW", (0, 0), (-1, 0), 0.6, RULE),
        ("VALIGN", (0, 0), (-1, -1), "TOP"),
        ("GRID", (0, 0), (-1, -1), 0.25, HAIRLINE),
        ("LEFTPADDING", (0, 0), (-1, -1), 4),
        ("RIGHTPADDING", (0, 0), (-1, -1), 4),
        ("TOPPADDING", (0, 0), (-1, -1), 3.2),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 3.2),
    ]
    for i in range(1, len(data)):
        if i % 2 == 0:
            style.append(("BACKGROUND", (0, i), (-1, i), colors.HexColor("#FAFAFA")))
    table.setStyle(TableStyle(style))
    return table


def build_story(md: str, s: dict[str, ParagraphStyle]) -> tuple[list, dict]:
    """Return flowables for the body plus parsed front matter."""
    # Front matter
    fm: dict[str, str] = {}
    if md.startswith("---\n"):
        end = md.find("\n---\n", 4)
        if end != -1:
            for line in md[4:end].splitlines():
                if ":" in line:
                    k, v = line.split(":", 1)
                    fm[k.strip()] = v.strip()
            md = md[end + 5 :]

    # Pull the abstract out so it can be placed before the TOC.
    abstract = ""
    m = re.search(r"^# Abstract\s*\n(.*?)(?=^# )", md, re.S | re.M)
    if m:
        abstract = m.group(1).strip()
        md = md[: m.start()] + md[m.end() :]

    story: list = []
    lines = md.splitlines()
    i = 0
    para_buf: list[str] = []
    table_buf: list[str] = []
    code_buf: list[str] = []
    in_code = False
    in_table = False

    def flush_para() -> None:
        nonlocal para_buf
        if para_buf:
            text = " ".join(x.strip() for x in para_buf)
            story.append(Paragraph(inline(text), s["Body"]))
            para_buf = []

    def flush_table() -> None:
        nonlocal table_buf
        if table_buf:
            story.append(make_table(table_buf, s))
            story.append(Spacer(1, 7))
            table_buf = []

    while i < len(lines):
        raw = lines[i]
        line = raw.rstrip("\n")
        stripped = line.strip()

        if in_code:
            if stripped.startswith("```"):
                code_text = "\n".join(code_buf)
                story.append(KeepTogether([Preformatted(code_text, s["Code"])]))
                code_buf = []
                in_code = False
            else:
                code_buf.append(raw)
            i += 1
            continue

        if stripped.startswith("```"):
            flush_para()
            flush_table()
            in_code = True
            i += 1
            continue

        if is_table_line(stripped):
            flush_para()
            in_table = True
            table_buf.append(stripped)
            i += 1
            continue

        if in_table:
            flush_table()
            in_table = False

        if not stripped:
            flush_para()
            i += 1
            continue

        if stripped == "---":
            flush_para()
            story.append(Spacer(1, 3))
            story.append(HRFlowable(width="100%", thickness=0.6, color=MID_GRAY, spaceAfter=7))
            i += 1
            continue

        image_match = re.match(r"!\[([^\]]*)\]\(([^)]+)\)", stripped)
        if image_match:
            flush_para()
            path = (ROOT / image_match.group(2)).resolve()
            img = Image(str(path))
            iw, ih = img.imageWidth, img.imageHeight
            img.drawWidth = CONTENT_W
            img.drawHeight = CONTENT_W * ih / iw
            story.append(KeepTogether([Spacer(1, 4), img]))
            i += 1
            continue

        heading = re.match(r"^(#{1,3})\s+(.*)$", stripped)
        if heading:
            flush_para()
            level = len(heading.group(1))
            text = heading.group(2).strip()
            style = {1: s["H1"], 2: s["H2"], 3: s["H3"]}[level]
            if text == "4.2 Endpoint configuration":
                story.append(PageBreak())
            story.append(Paragraph(inline(text), style))
            i += 1
            continue

        # Captions: "Table N." or "Figure N."
        if re.match(r"^(Table|Figure)\s+\d+\.", stripped):
            flush_para()
            story.append(Paragraph(inline(stripped), s["Caption"]))
            i += 1
            continue

        bullet = re.match(r"^[-*]\s+(.*)$", stripped)
        if bullet:
            flush_para()
            story.append(Paragraph(inline(bullet.group(1)), s["Bullet"], bulletText="•"))
            i += 1
            continue

        numbered = re.match(r"^(\d+)\.\s+(.*)$", stripped)
        if numbered:
            flush_para()
            story.append(
                Paragraph(inline(numbered.group(2)), s["Numbered"], bulletText=f"{numbered.group(1)}.")
            )
            i += 1
            continue

        para_buf.append(stripped)
        i += 1

    flush_para()
    flush_table()
    return story, fm, abstract


# ---------------------------------------------------------------------------
# Document


class ReportDoc(BaseDocTemplate):
    def __init__(self, filename: str, **kwargs):
        super().__init__(filename, **kwargs)
        frame_title = Frame(
            24 * mm,
            24 * mm,
            PAGE_W - 48 * mm,
            PAGE_H - 48 * mm,
            id="title",
            leftPadding=0,
            rightPadding=0,
            topPadding=0,
            bottomPadding=0,
        )
        frame_body = Frame(
            MARGIN_X,
            MARGIN_BOTTOM,
            CONTENT_W,
            PAGE_H - MARGIN_TOP - MARGIN_BOTTOM,
            id="body",
            leftPadding=0,
            rightPadding=0,
            topPadding=0,
            bottomPadding=0,
        )
        self.addPageTemplates([
            PageTemplate(id="title", frames=[frame_title], onPage=self._title_page),
            PageTemplate(id="body", frames=[frame_body], onPage=self._body_page),
        ])

    def _footer(self, canvas, doc):
        canvas.saveState()
        canvas.setFont("Times-Roman", 8.6)
        canvas.setFillColor(MUTED)
        canvas.drawCentredString(PAGE_W / 2, 11 * mm, str(doc.page))
        canvas.restoreState()

    def _title_page(self, canvas, doc):
        self._footer(canvas, doc)

    def _body_page(self, canvas, doc):
        canvas.saveState()
        canvas.setFont("Helvetica", 7.1)
        canvas.setFillColor(MUTED)
        canvas.drawString(MARGIN_X, PAGE_H - 12 * mm, "FRONTIER SCIENCE 1.0")
        canvas.drawRightString(PAGE_W - MARGIN_X, PAGE_H - 12 * mm, getattr(self, "report_version", "TECHNICAL REPORT 1.2"))
        canvas.setStrokeColor(HAIRLINE)
        canvas.setLineWidth(0.4)
        canvas.line(MARGIN_X, PAGE_H - 14.2 * mm, PAGE_W - MARGIN_X, PAGE_H - 14.2 * mm)
        canvas.restoreState()
        self._footer(canvas, doc)

    def afterFlowable(self, flowable):
        if isinstance(flowable, Paragraph):
            name = flowable.style.name
            if name == "H1":
                self.notify("TOCEntry", (0, flowable.getPlainText(), self.page))
            elif name == "H2":
                self.notify("TOCEntry", (1, flowable.getPlainText(), self.page))


def main() -> None:
    md = MD_PATH.read_text(encoding="utf-8")
    s = styles()
    body, fm, abstract = build_story(md, s)

    story: list = []
    # Title page: a single-column, conference-paper front page.
    story.append(NextPageTemplate("title"))
    story.append(Spacer(1, 27 * mm))
    story.append(Paragraph(
        f"FRONTIER LIFE SCIENCE BENCHMARK  ·  {fm.get('version', 'Technical Report 1.2').upper()}",
        s["Kicker"],
    ))
    story.append(Paragraph(fm.get("title", "Frontier Science 1.0"), s["Title"]))
    story.append(Paragraph(fm.get("subtitle", ""), s["Subtitle"]))
    story.append(Spacer(1, 6 * mm))
    story.append(Paragraph("RSI Bio Benchmark", s["Author"]))
    story.append(Paragraph(
        "Frontier Life Science 1.0  ·  scalingx666-ai/frontier-life-science-1.0",
        s["Affiliation"],
    ))
    story.append(Paragraph(
        f"{fm.get('date', '')}  ·  commit {fm.get('commit', 'working tree')}  ·  {fm.get('status', '')}",
        s["Meta"],
    ))
    story.append(Spacer(1, 5 * mm))
    story.append(HRFlowable(width="62%", thickness=0.6, color=RULE, hAlign="CENTER", spaceAfter=2))
    story.append(Paragraph("Abstract", s["AbstractHeading"]))
    for para in abstract.split("\n\n"):
        if para.strip():
            story.append(Paragraph(inline(" ".join(para.split())), s["Body"]))
    story.append(Paragraph(
        "Keywords: benchmark, AI agents, computational biology, target discovery, "
        "drug-target engagement, Harbor, reproducible evaluation.",
        s["Keywords"],
    ))

    # Contents
    story.append(NextPageTemplate("body"))
    story.append(PageBreak())
    story.append(Paragraph("Contents", s["TOCHeading"]))
    story.append(Spacer(1, 4 * mm))
    toc = TableOfContents()
    toc.levelStyles = [s["TOC0"], s["TOC1"]]
    toc.dotsMinLevel = 99
    story.append(toc)

    # Body
    story.append(PageBreak())
    story.extend(body)

    doc = ReportDoc(
        str(PDF_PATH),
        pagesize=A4,
        leftMargin=MARGIN_X,
        rightMargin=MARGIN_X,
        topMargin=MARGIN_TOP,
        bottomMargin=MARGIN_BOTTOM,
        title=fm.get("title", "Frontier Science 1.0"),
        author="RSI Bio Benchmark",
        subject=fm.get("subtitle", ""),
        creator="docs/build_report.py",
    )
    doc.report_version = fm.get("version", "Technical Report 1.2").upper()
    doc.multiBuild(story)
    print(f"wrote {PDF_PATH}")


if __name__ == "__main__":
    main()
