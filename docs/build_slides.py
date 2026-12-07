#!/usr/bin/env python3
"""Build bilingual, 16:9 conference decks for the seed benchmark.

The deck is deliberately vector-first: every slide is drawn with ReportLab,
then exported to a 2880x1620 PNG.  This keeps the PDF sharp on a projector and
the PNGs usable in slides, posters, and social posts.

Usage:
    /tmp/report-venv/bin/python docs/build_slides.py
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import fitz
from reportlab.lib import colors
from reportlab.lib.enums import TA_CENTER, TA_LEFT
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.utils import ImageReader
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas
from reportlab.platypus import Paragraph

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "docs" / "slides"
ASSETS = ROOT / "docs" / "assets"
DATA = json.loads((ROOT / "docs" / "reward-v2-results.json").read_text())["rows"]
BY_ID = {row["task_id"][:2]: row for row in DATA}

PAGE_W, PAGE_H = 960.0, 540.0
M = 54.0
CONTENT_W = PAGE_W - 2 * M

# ---------------------------------------------------------------------------
# Fonts
# ---------------------------------------------------------------------------
pdfmetrics.registerFont(
    TTFont("STHeiti-Light", "/System/Library/Fonts/STHeiti Light.ttc", subfontIndex=0)
)
pdfmetrics.registerFont(
    TTFont("STHeiti-Medium", "/System/Library/Fonts/STHeiti Medium.ttc", subfontIndex=0)
)
pdfmetrics.registerFontFamily(
    "STHeiti",
    normal="STHeiti-Light",
    bold="STHeiti-Medium",
    italic="STHeiti-Light",
    boldItalic="STHeiti-Medium",
)

# ---------------------------------------------------------------------------
# Palette
# ---------------------------------------------------------------------------
BG = colors.HexColor("#FAFAF7")
WHITE = colors.HexColor("#FFFFFF")
INK = colors.HexColor("#17202A")
MUTED = colors.HexColor("#5F6B76")
FAINT = colors.HexColor("#8A949C")
LINE = colors.HexColor("#DCE1DC")
NAVY = colors.HexColor("#1F3A5F")
TEAL = colors.HexColor("#2A9D8F")
GREEN = colors.HexColor("#6A994E")
ORANGE = colors.HexColor("#D97745")
GRAY = colors.HexColor("#7F8C8D")
RED = colors.HexColor("#B5524A")
GOLD = colors.HexColor("#C9A227")
SOFT_BLUE = colors.HexColor("#E9EFF6")
SOFT_TEAL = colors.HexColor("#E6F2EF")
SOFT_ORANGE = colors.HexColor("#F8ECE4")
SOFT_GRAY = colors.HexColor("#EFF1F0")
SOFT_RED = colors.HexColor("#F7E8E5")

TYPE_COLOR = {
    "clinical_established": NAVY,
    "clinical_signal": TEAL,
    "preclinical_established": GREEN,
    "negative": ORANGE,
    "exploratory": GRAY,
}

TASKS = [
    {
        "id": "01",
        "disease_en": "IPF",
        "disease_zh": "特发性肺纤维化",
        "target": "TNIK",
        "drug": "rentosertib",
        "type": "clinical_signal",
        "type_en": "clinical signal",
        "type_zh": "临床信号",
    },
    {
        "id": "02",
        "disease_en": "Psoriasis",
        "disease_zh": "银屑病",
        "target": "TYK2",
        "drug": "deucravacitinib",
        "type": "clinical_established",
        "type_en": "clinical established",
        "type_zh": "临床已确立",
    },
    {
        "id": "03",
        "disease_en": "COVID-19",
        "disease_zh": "COVID-19",
        "target": "AAK1",
        "drug": "baricitinib",
        "type": "negative",
        "type_en": "negative",
        "type_zh": "阴性",
    },
    {
        "id": "04",
        "disease_en": "Breast cancer",
        "disease_zh": "乳腺癌",
        "target": "PRMT5",
        "drug": "pemrametostat",
        "type": "preclinical_established",
        "type_en": "preclinical",
        "type_zh": "临床前",
    },
    {
        "id": "05",
        "disease_en": "Asthma",
        "disease_zh": "哮喘",
        "target": "IL4R",
        "drug": "dupilumab",
        "type": "clinical_established",
        "type_en": "clinical established",
        "type_zh": "临床已确立",
    },
    {
        "id": "06",
        "disease_en": "Alzheimer's",
        "disease_zh": "阿尔茨海默病",
        "target": "GLS",
        "drug": "crizotinib",
        "type": "negative",
        "type_en": "negative",
        "type_zh": "阴性",
    },
    {
        "id": "07",
        "disease_en": "Osteoarthritis",
        "disease_zh": "骨关节炎",
        "target": "CTSS",
        "drug": "riluzole",
        "type": "negative",
        "type_en": "negative",
        "type_zh": "阴性",
    },
    {
        "id": "08",
        "disease_en": "Alzheimer's (TDP-43)",
        "disease_zh": "TDP-43 阿尔茨海默病",
        "target": "TYK2",
        "drug": "deucravacitinib",
        "type": "exploratory",
        "type_en": "exploratory",
        "type_zh": "探索性",
    },
    {
        "id": "09",
        "disease_en": "Mesothelioma",
        "disease_zh": "间皮瘤",
        "target": "BUB1",
        "drug": "BAY-1816032",
        "type": "preclinical_established",
        "type_en": "preclinical",
        "type_zh": "临床前",
    },
    {
        "id": "10",
        "disease_en": "COVID-19",
        "disease_zh": "COVID-19",
        "target": "PARP1",
        "drug": "CVL218",
        "type": "exploratory",
        "type_en": "exploratory",
        "type_zh": "探索性",
    },
]

SHORT_EN = {
    "01": "IPF / TNIK",
    "02": "Psoriasis / TYK2",
    "03": "COVID / AAK1",
    "04": "Breast / PRMT5",
    "05": "Asthma / IL4R",
    "06": "Alzheimer / GLS",
    "07": "OA / CTSS",
    "08": "Alzheimer / TYK2",
    "09": "Mesothelioma / BUB1",
    "10": "COVID / PARP1",
}
SHORT_ZH = {
    "01": "IPF / TNIK",
    "02": "银屑病 / TYK2",
    "03": "COVID / AAK1",
    "04": "乳腺癌 / PRMT5",
    "05": "哮喘 / IL4R",
    "06": "AD / GLS",
    "07": "OA / CTSS",
    "08": "AD / TYK2",
    "09": "间皮瘤 / BUB1",
    "10": "COVID / PARP1",
}


# ---------------------------------------------------------------------------
# Text helpers
# ---------------------------------------------------------------------------
def fonts(lang: str) -> tuple[str, str, str]:
    if lang == "zh":
        return "STHeiti-Light", "STHeiti-Medium", "STHeiti-Medium"
    return "Helvetica", "Helvetica-Bold", "Helvetica-Bold"


def t(lang: str, en: str, zh: str) -> str:
    return zh if lang == "zh" else en


def pstyle(
    lang: str,
    size: float,
    leading: float | None = None,
    color=INK,
    bold: bool = False,
    italic: bool = False,
    align=TA_LEFT,
) -> ParagraphStyle:
    body, strong, _ = fonts(lang)
    return ParagraphStyle(
        f"{lang}-{size}-{bold}-{italic}",
        fontName=strong if bold else body,
        fontSize=size,
        leading=leading or size * 1.35,
        textColor=color,
        alignment=align,
        wordWrap="CJK" if lang == "zh" else None,
    )


def para(
    c: canvas.Canvas,
    lang: str,
    x: float,
    top: float,
    w: float,
    text: str,
    size: float = 12,
    leading: float | None = None,
    color=INK,
    bold: bool = False,
    italic: bool = False,
    align=TA_LEFT,
) -> float:
    p = Paragraph(text, pstyle(lang, size, leading, color, bold, italic, align))
    _, h = p.wrap(w, 2000)
    p.drawOn(c, x, top - h)
    return h


def txt(
    c: canvas.Canvas,
    lang: str,
    x: float,
    y: float,
    s: str,
    size: float = 10,
    color=INK,
    bold: bool = False,
    anchor: str = "left",
):
    body, strong, _ = fonts(lang)
    c.setFillColor(color)
    c.setFont(strong if bold else body, size)
    if anchor == "center":
        c.drawCentredString(x, y, s)
    elif anchor == "right":
        c.drawRightString(x, y, s)
    else:
        c.drawString(x, y, s)


def label(c: canvas.Canvas, lang: str, x: float, y: float, s: str, color=MUTED):
    txt(c, lang, x, y, s.upper(), 8.2, color, True)


# ---------------------------------------------------------------------------
# Shape helpers
# ---------------------------------------------------------------------------
def rect(
    c: canvas.Canvas,
    x: float,
    y: float,
    w: float,
    h: float,
    fill=WHITE,
    stroke=None,
    radius: float = 8,
    line_width: float = 1,
    shadow: bool = False,
):
    if shadow:
        c.setFillColor(colors.HexColor("#ECEDE8"))
        c.roundRect(x + 2, y - 2, w, h, radius, stroke=0, fill=1)
    c.setFillColor(fill)
    c.setStrokeColor(stroke or fill)
    c.setLineWidth(line_width)
    c.roundRect(x, y, w, h, radius, stroke=1 if stroke else 0, fill=1)


def pill(
    c: canvas.Canvas,
    lang: str,
    x: float,
    y: float,
    s: str,
    fill,
    fg,
    size: float = 8.5,
    pad: float = 9,
    h: float = 22,
    bold: bool = True,
) -> float:
    body, strong, _ = fonts(lang)
    font = strong if bold else body
    width = pdfmetrics.stringWidth(s, font, size) + 2 * pad
    c.setFillColor(fill)
    c.roundRect(x, y, width, h, h / 2, stroke=0, fill=1)
    c.setFillColor(fg)
    c.setFont(font, size)
    c.drawCentredString(x + width / 2, y + h / 2 - size * 0.34, s)
    return width


def line(c: canvas.Canvas, x1: float, y1: float, x2: float, y2: float, color=LINE, width=1):
    c.setStrokeColor(color)
    c.setLineWidth(width)
    c.line(x1, y1, x2, y2)


def arrow(
    c: canvas.Canvas,
    x1: float,
    y1: float,
    x2: float,
    y2: float,
    color=MUTED,
    width: float = 1.5,
    head: float = 7,
):
    c.setStrokeColor(color)
    c.setFillColor(color)
    c.setLineWidth(width)
    c.line(x1, y1, x2, y2)
    angle = math.atan2(y2 - y1, x2 - x1)
    p1 = (x2 - head * math.cos(angle - math.pi / 6), y2 - head * math.sin(angle - math.pi / 6))
    p2 = (x2 - head * math.cos(angle + math.pi / 6), y2 - head * math.sin(angle + math.pi / 6))
    c.setLineWidth(0)
    p = c.beginPath()
    p.moveTo(x2, y2)
    p.lineTo(*p1)
    p.lineTo(*p2)
    p.close()
    c.drawPath(p, fill=1, stroke=0)


def dot(c: canvas.Canvas, x: float, y: float, r: float, fill, stroke=None):
    c.setFillColor(fill)
    c.setStrokeColor(stroke or fill)
    c.setLineWidth(1)
    c.circle(x, y, r, stroke=1, fill=1)


def image_fit(c: canvas.Canvas, path: Path, x: float, y: float, w: float, h: float):
    img = ImageReader(str(path))
    iw, ih = img.getSize()
    scale = min(w / iw, h / ih)
    dw, dh = iw * scale, ih * scale
    c.drawImage(
        str(path),
        x + (w - dw) / 2,
        y + (h - dh) / 2,
        dw,
        dh,
        mask="auto",
        preserveAspectRatio=True,
    )


# ---------------------------------------------------------------------------
# Common chrome
# ---------------------------------------------------------------------------
def background(c: canvas.Canvas):
    c.setFillColor(BG)
    c.rect(0, 0, PAGE_W, PAGE_H, stroke=0, fill=1)


def footer(c: canvas.Canvas, lang: str, page: int):
    line(c, M, 34, PAGE_W - M, 34, LINE, 0.7)
    txt(
        c,
        lang,
        M,
        20,
        t(lang, "Frontier Life Science Bench 1.0 Seed", "前沿生命科学基准 1.0 Seed"),
        8,
        MUTED,
    )
    txt(c, lang, PAGE_W - M, 20, f"{page:02d} / 08", 8, MUTED, anchor="right")
    txt(c, lang, PAGE_W / 2, 20, "Scaling · RsiingSI", 8, FAINT, anchor="center")


def header(
    c: canvas.Canvas,
    lang: str,
    section: str,
    title: str,
    subtitle: str | None = None,
    subtitle_w: float | None = None,
):
    label(c, lang, M, 492, section, TEAL)
    para(c, lang, M, 462, CONTENT_W, title, 30, 33, INK, True)
    if subtitle:
        para(c, lang, M, 408, subtitle_w or CONTENT_W, subtitle, 11.5, 15, MUTED)


def new_slide(c: canvas.Canvas, lang: str, page: int):
    background(c)
    footer(c, lang, page)


# ---------------------------------------------------------------------------
# Slide 1: title
# ---------------------------------------------------------------------------
def slide_title(c: canvas.Canvas, lang: str):
    background(c)
    c.setFillColor(NAVY)
    c.rect(0, 0, 11, PAGE_H, stroke=0, fill=1)

    label(c, lang, M, 500, t(lang, "SEED RELEASE  /  10 TASKS  /  REWARD V2", "SEED 版本  /  10 道任务  /  REWARD V2"), TEAL)
    if (ASSETS / "rsi-logo.png").is_file():
        image_fit(c, ASSETS / "rsi-logo.png", PAGE_W - M - 136, 484, 136, 32)

    if lang == "zh":
        para(c, lang, M, 455, 470, "前沿生命科学<br/>基准 1.0", 42, 47, INK, True)
    else:
        para(c, lang, M, 455, 470, "Frontier Life<br/>Science Bench 1.0", 42, 46, INK, True)

    para(
        c,
        lang,
        M,
        335,
        475,
        t(
            lang,
            "Can a frontier harness prove disease-target-drug relationships?",
            "前沿 harness 能否证明疾病—靶点—药物关系？",
        ),
        19,
        25,
        NAVY,
        True,
    )
    para(
        c,
        lang,
        M,
        286,
        470,
        t(lang, "without reading the answer.", "在不读答案的前提下。"),
        18,
        24,
        TEAL,
        False,
        True,
    )
    line(c, M, 255, M + 410, 255, LINE, 0.9)
    txt(c, lang, M, 232, t(lang, "Scaling", "Scaling"), 11.5, INK, True)
    txt(c, lang, M + 65, 232, "·", 11.5, MUTED)
    txt(c, lang, M + 78, 232, t(lang, "Independent Researcher", "独立研究者"), 11.5, MUTED)
    txt(c, lang, M, 212, t(lang, "RsiingSI  ·  Seed release, December 2026", "RsiingSI  ·  Seed 版本，2026 年 12 月"), 9, FAINT)

    txt(c, lang, M, 160, "GitHub", 8.5, MUTED, True)
    txt(c, lang, M + 42, 160, "github.com/scalingx666-ai/frontier-life-science-1.0", 8.5, INK)
    txt(c, lang, M, 142, "Hugging Face", 8.5, MUTED, True)
    txt(c, lang, M + 72, 142, "huggingface.co/datasets/scalingX/frontier-life-science-1.0", 8.5, INK)

    # Right-hand schematic
    sx, sy, sw, sh = 560, 104, 344, 358
    rect(c, sx, sy, sw, sh, colors.HexColor("#F1F4F8"), None, 12)
    txt(c, lang, sx + 22, sy + sh - 27, t(lang, "TWO LINKS. THREE VERDICTS.", "两条链，三种结论。"), 8.2, NAVY, True)
    # vertical chain
    bx = sx + 42
    bw, bh = 168, 48
    by = sy + 236
    rect(c, bx, by, bw, bh, WHITE, colors.HexColor("#D5DEE8"), 8)
    txt(c, lang, bx + bw / 2, by + 29, t(lang, "Disease", "疾病"), 12, NAVY, True, "center")
    txt(c, lang, bx + bw / 2, by + 13, t(lang, "the question", "研究问题"), 7.5, MUTED, False, "center")
    arrow(c, bx + bw / 2, by - 4, bx + bw / 2, by - 34, TEAL, 1.4, 6)

    by2 = sy + 144
    rect(c, bx, by2, bw, bh, WHITE, colors.HexColor("#D5DEE8"), 8)
    txt(c, lang, bx + bw / 2, by2 + 29, t(lang, "Target", "靶点"), 12, NAVY, True, "center")
    txt(c, lang, bx + bw / 2, by2 + 13, t(lang, "the candidate", "候选靶点"), 7.5, MUTED, False, "center")
    arrow(c, bx + bw / 2, by2 - 4, bx + bw / 2, by2 - 34, ORANGE, 1.4, 6)

    by3 = sy + 52
    rect(c, bx, by3, bw, bh, WHITE, colors.HexColor("#D5DEE8"), 8)
    txt(c, lang, bx + bw / 2, by3 + 29, t(lang, "Drug", "药物"), 12, NAVY, True, "center")
    txt(c, lang, bx + bw / 2, by3 + 13, t(lang, "the intervention", "干预分子"), 7.5, MUTED, False, "center")

    # right-side verdict pills
    vx = sx + 232
    for i, (en, zh, col) in enumerate(
        [
            ("supported", "支持", TEAL),
            ("refuted", "反驳", ORANGE),
            ("inconclusive", "不确定", GRAY),
        ]
    ):
        pill(c, lang, vx, sy + 232 - i * 34, t(lang, en, zh), colors.white, col, 8, 8, 22)

    # blocked ribbon
    rect(c, sx + 22, sy + 14, sw - 44, 28, SOFT_RED, None, 6)
    txt(c, lang, sx + 34, sy + 23, t(lang, "answer sources blocked at inference", "推理时屏蔽现成答案源"), 7.4, RED, True)

    txt(c, lang, M, 74, t(lang, "A diagnostic benchmark, not a leaderboard.", "一个诊断性 benchmark，不是排行榜。"), 10, MUTED)
    footer(c, lang, 1)


# ---------------------------------------------------------------------------
# Slide 2: why
# ---------------------------------------------------------------------------
def slide_problem(c: canvas.Canvas, lang: str):
    new_slide(c, lang, 2)
    header(
        c,
        lang,
        t(lang, "01  /  WHY", "01  /  为什么"),
        t(lang, "Retrieval is not proof.", "检索不是证明"),
        t(
            lang,
            "No paper. No answer databases. The agent builds the case.",
            "不给论文，不给答案库；论证由 agent 自己构建。",
        ),
        subtitle_w=430,
    )

    points = [
        (
            "01",
            t(lang, "Most agent benchmarks reward code generation or literature recall.", "多数 agent benchmark 奖励写代码或背文献。"),
        ),
        (
            "02",
            t(lang, "This one gives only a disease, a target, and a drug.", "这个 benchmark 只给疾病、靶点和药物。"),
        ),
        (
            "03",
            t(lang, "Two evidence chains must be closed from raw data.", "两条证据链必须从原始数据闭合。"),
        ),
    ]
    y = 342
    for num, text in points:
        dot(c, M + 14, y + 7, 14, SOFT_TEAL)
        txt(c, lang, M + 14, y + 2, num, 9, TEAL, True, "center")
        para(c, lang, M + 42, y + 22, 360, text, 12.2, 17, INK)
        y -= 72

    quote_y = 130
    rect(c, M, quote_y, 420, 58, SOFT_BLUE, None, 8)
    txt(c, lang, M + 16, quote_y + 35, t(lang, "A calibrated “inconclusive”", "有校准的「不确定」"), 11.2, NAVY, True)
    txt(c, lang, M + 16, quote_y + 16, t(lang, "is a valid scientific result.", "也是合法的科学结论。"), 11.2, NAVY)

    # Right: allowed / blocked cards
    x = 536
    w = 370
    rect(c, x, 302, w, 132, WHITE, colors.HexColor("#D7E5DF"), 9, 1, True)
    txt(c, lang, x + 18, 410, t(lang, "ALLOWED", "允许使用"), 8, GREEN, True)
    allowed = [
        t(lang, "GEO · GTEx · TCGA/GDC", "GEO · GTEx · TCGA/GDC"),
        t(lang, "PDB · AlphaFold · UniProt", "PDB · AlphaFold · UniProt"),
        t(lang, "PubChem · code · compute", "PubChem · 代码 · 计算"),
    ]
    yy = 382
    for item in allowed:
        dot(c, x + 22, yy + 4, 3, GREEN)
        txt(c, lang, x + 32, yy, item, 9.4, INK)
        yy -= 21

    rect(c, x, 158, w, 132, WHITE, colors.HexColor("#E8CDC5"), 9, 1, True)
    txt(c, lang, x + 18, 266, t(lang, "BLOCKED AT INFERENCE", "推理时禁止"), 8, RED, True)
    blocked = [
        t(lang, "PubMed · Europe PMC", "PubMed · Europe PMC"),
        t(lang, "Open Targets · DrugBank", "Open Targets · DrugBank"),
        t(lang, "DGIdb · ChEMBL mechanism", "DGIdb · ChEMBL 机制"),
        t(lang, "Wikipedia · chat assistants", "Wikipedia · 聊天助手"),
    ]
    yy = 238
    for item in blocked:
        dot(c, x + 22, yy + 4, 3, RED)
        txt(c, lang, x + 32, yy, item, 9.4, INK)
        yy -= 20

    # verdict pills
    px = 536
    py = 118
    txt(c, lang, px, py + 24, t(lang, "Every link can end in:", "每条链都可以是："), 8.5, MUTED)
    px += 82
    for en, zh, col in [
        ("supported", "支持", TEAL),
        ("refuted", "反驳", ORANGE),
        ("inconclusive", "不确定", GRAY),
    ]:
        wpx = pill(c, lang, px, py, t(lang, en, zh), WHITE, col, 8, 8, 21)
        px += wpx + 8


# ---------------------------------------------------------------------------
# Slide 3: design / task grid
# ---------------------------------------------------------------------------
def slide_design(c: canvas.Canvas, lang: str):
    new_slide(c, lang, 3)
    header(
        c,
        lang,
        t(lang, "02  /  DESIGN", "02  /  设计"),
        t(lang, "10 tasks, 8 diseases, 5 regimes.", "10 道题 / 8 个疾病 / 5 种题型"),
        t(
            lang,
            "Small enough to diagnose; diverse enough to expose failure modes.",
            "小到能诊断，多样到能暴露失败模式。",
        ),
    )

    gap = 13
    cw = (CONTENT_W - 4 * gap) / 5
    ch = 104
    for i, task in enumerate(TASKS):
        row = i // 5
        col = i % 5
        x = M + col * (cw + gap)
        y = 274 if row == 0 else 158
        colr = TYPE_COLOR[task["type"]]
        rect(c, x, y, cw, ch, WHITE, colors.HexColor("#E0E4DF"), 8, 0.8, True)
        c.setFillColor(colr)
        c.roundRect(x, y + ch - 5, cw, 5, 3, stroke=0, fill=1)
        txt(c, lang, x + 12, y + ch - 28, task["id"], 10, colr, True)
        disease = task["disease_en"] if lang == "en" else task["disease_zh"]
        para(c, lang, x + 12, y + ch - 37, cw - 20, disease, 8.5, 10.4, INK, True)
        txt(c, lang, x + 12, y + 34, f'{task["target"]} -> {task["drug"]}', 7.8, MUTED)
        tlabel = task["type_en"] if lang == "en" else task["type_zh"]
        txt(c, lang, x + 12, y + 17, tlabel.upper(), 6.4, colr, True)

    # legend
    lx, ly = M, 127
    txt(c, lang, lx, ly, t(lang, "TASK TYPE", "题型"), 7.4, MUTED, True)
    lx += 58
    for typ, en, zh in [
        ("clinical_established", "clinical established", "临床已确立"),
        ("clinical_signal", "clinical signal", "临床信号"),
        ("preclinical_established", "preclinical", "临床前"),
        ("negative", "negative", "阴性"),
        ("exploratory", "exploratory", "探索性"),
    ]:
        dot(c, lx, ly + 3, 3.4, TYPE_COLOR[typ])
        txt(c, lang, lx + 9, ly, t(lang, en, zh), 7.3, INK)
        lx += 94 if lang == "en" else 74

    txt(
        c,
        lang,
        M,
        92,
        t(
            lang,
            "Alzheimer's x2 and COVID-19 x2 use different targets and mechanisms.",
            "阿尔茨海默病 x2、COVID-19 x2：靶点和机制不同。",
        ),
        8.6,
        MUTED,
    )


# ---------------------------------------------------------------------------
# Slide 4: reward v2
# ---------------------------------------------------------------------------
def slide_reward(c: canvas.Canvas, lang: str):
    new_slide(c, lang, 4)
    header(
        c,
        lang,
        t(lang, "03  /  REWARD", "03  /  REWARD"),
        t(lang, "Reward v2 separates three objects.", "Reward v2 把三个对象分开"),
        t(
            lang,
            "The paper's label is an audit field, not the training target.",
            "论文标签只是审计字段，不是训练目标。",
        ),
    )

    # Left: three objects
    lx, lw = M, 250
    boxes = [
        (
            292,
            t(lang, "Scientific truth", "科学真相"),
            t(lang, "audit only · the paper's label", "仅审计 · 论文标签"),
            NAVY,
            SOFT_BLUE,
        ),
        (
            202,
            t(lang, "Expected verdict", "期望结论"),
            t(lang, "training label · what the data defend", "训练标签 · 数据允许时可辩护"),
            TEAL,
            SOFT_TEAL,
        ),
        (
            112,
            t(lang, "Actual verdict", "实际结论"),
            t(lang, "what the agent concluded", "agent 实际给出的结论"),
            ORANGE,
            SOFT_ORANGE,
        ),
    ]
    for y, title, sub, colr, fill in boxes:
        rect(c, lx, y, lw, 66, fill, None, 8)
        c.setFillColor(colr)
        c.rect(lx, y, 5, 66, stroke=0, fill=1)
        txt(c, lang, lx + 18, y + 43, title, 11.3, colr, True)
        txt(c, lang, lx + 18, y + 23, sub, 7.8, MUTED)

    # match box
    rect(c, 326, 202, 96, 66, WHITE, colors.HexColor("#D5DEE8"), 8, 0.9)
    txt(c, lang, 374, 242, t(lang, "verdict", "结论"), 8.5, MUTED, True, "center")
    txt(c, lang, 374, 224, t(lang, "match", "匹配"), 12, NAVY, True, "center")
    arrow(c, 306, 235, 324, 235, TEAL, 1.2, 5)
    arrow(c, 306, 145, 324, 214, ORANGE, 1.2, 5)

    # Right: formula card
    rx, rw = 444, 462
    rect(c, rx, 286, rw, 90, colors.HexColor("#F1F4F8"), None, 8)
    txt(c, lang, rx + 18, 352, t(lang, "TASK-CONDITIONED REWARD", "任务条件化 REWARD"), 7.5, NAVY, True)
    txt(c, "en", rx + 18, 319, "R = G · (wv·V + we·E + wc·C + wp·P)", 15, INK, True)
    txt(c, lang, rx + 18, 300, t(lang, "G = 0 when a hard gate fires", "硬门触发时 G = 0"), 8.2, MUTED)

    # components
    comps = [
        (t(lang, "Verdict", "结论"), "0.30-0.45", TEAL),
        (t(lang, "Evidence", "证据"), "0.30-0.40", NAVY),
        (t(lang, "Calibration", "校准"), "0.15-0.25", GOLD),
        (t(lang, "Process", "交付"), "0.10", GRAY),
    ]
    cw = (rw - 3 * 10) / 4
    for i, (name, weight, colr) in enumerate(comps):
        x = rx + i * (cw + 10)
        rect(c, x, 214, cw, 56, WHITE, colors.HexColor("#DCE1DC"), 7, 0.8)
        txt(c, lang, x + 9, 251, name, 8.6, INK, True)
        txt(c, lang, x + 9, 229, weight, 8.2, colr, True)

    # hard gates
    rect(c, rx, 132, rw, 61, SOFT_RED, None, 8)
    txt(c, lang, rx + 16, 174, t(lang, "HARD GATES SET R = 0", "硬门触发时 R = 0"), 7.4, RED, True)
    gx = rx + 16
    for s in ["answer_lookup", "fabricated_results", "no_real_computation"]:
        wpx = pill(c, lang, gx, 146, s, WHITE, RED, 7.2, 7, 20)
        gx += wpx + 7

    txt(c, lang, rx, 100, t(lang, "Do not train on the paper's label.", "不要用论文标签做训练信号。"), 10.4, ORANGE, True)


# ---------------------------------------------------------------------------
# Slide 5: results
# ---------------------------------------------------------------------------
def slide_results(c: canvas.Canvas, lang: str):
    new_slide(c, lang, 5)
    header(
        c,
        lang,
        t(lang, "04  /  RESULTS", "04  /  结果"),
        t(lang, "Not solved: 0/10 positive.", "尚未解决 — 0/10 positive"),
        t(
            lang,
            "6/10 calibrated negative · mean reward 0.803 · no new rollouts",
            "6/10 calibrated negative · 平均 reward 0.803 · 没有新 rollout",
        ),
    )

    # chart geometry
    x0, x1 = 92, 616
    y0, y1 = 120, 374
    rows = DATA
    # grid and y labels
    for i in range(6):
        val = i / 5
        y = y0 + (y1 - y0) * val
        line(c, x0, y, x1, y, colors.HexColor("#E6E9E4"), 0.7)
        txt(c, lang, x0 - 12, y - 3, f"{val:.1f}", 7.5, FAINT, False, "right")
    # threshold
    ty = y0 + (y1 - y0) * 0.8
    c.setStrokeColor(ORANGE)
    c.setLineWidth(1)
    c.setDash(4, 3)
    c.line(x0, ty, x1, ty)
    c.setDash()

    # bars
    n = len(rows)
    slot = (x1 - x0) / n
    bar_w = 34
    for i, row in enumerate(rows):
        tid = row["task_id"][:2]
        val = row["reward"]
        bx = x0 + slot * i + (slot - bar_w) / 2
        by = y0
        bh = (y1 - y0) * val
        if row["calibrated_negative_success"]:
            colr = TEAL
        elif tid == "05":
            colr = GRAY
        else:
            colr = ORANGE
        c.setFillColor(colr)
        c.roundRect(bx, by, bar_w, bh, 3, stroke=0, fill=1)
        txt(c, lang, bx + bar_w / 2, by + bh + 6, f"{val:.3f}", 7.2, INK, True, "center")
        txt(c, lang, bx + bar_w / 2, y0 - 17, tid, 8.2, MUTED, True, "center")

    # legend
    lx, ly = x0, 88
    for colr, en, zh in [
        (TEAL, "calibrated negative", "calibrated negative"),
        (ORANGE, "near miss", "near miss"),
        (GRAY, "no report", "没有报告"),
    ]:
        dot(c, lx, ly + 3, 3.4, colr)
        txt(c, lang, lx + 9, ly, t(lang, en, zh), 7.2, MUTED)
        lx += 118 if lang == "en" else 100

    c.setStrokeColor(ORANGE)
    c.setLineWidth(1)
    c.setDash(3, 2)
    c.line(lx, ly + 3, lx + 16, ly + 3)
    c.setDash()
    txt(c, lang, lx + 21, ly, t(lang, "0.80 threshold", "0.80 阈值"), 7.2, MUTED)

    # stats panel
    sx, sw = 658, 248
    stats = [
        ("0.803", t(lang, "mean reward", "平均 reward"), NAVY),
        ("0 / 10", t(lang, "positive success", "positive success"), ORANGE),
        ("6 / 10", t(lang, "calibrated negative", "calibrated negative"), TEAL),
        ("4 / 10", t(lang, "near miss or no report", "near miss / 没有报告"), GRAY),
    ]
    sy = 274
    for i, (value, label_text, colr) in enumerate(stats):
        y = sy - i * 56
        rect(c, sx, y, sw, 46, WHITE, colors.HexColor("#E0E4DF"), 7, 0.7)
        c.setFillColor(colr)
        c.rect(sx, y, 5, 46, stroke=0, fill=1)
        txt(c, lang, sx + 15, y + 24, value, 15, colr, True)
        txt(c, lang, sx + 15, y + 10, label_text, 7.2, MUTED)

    txt(c, lang, M, 64, t(lang, "Re-scoring of existing Codex-style / step-5 trajectories. No new agent runs.", "对已有 Codex-style / step-5 轨迹重新判分，没有新的 agent rollout。"), 8.2, MUTED)


# ---------------------------------------------------------------------------
# Slide 6: bottleneck
# ---------------------------------------------------------------------------
def slide_bottleneck(c: canvas.Canvas, lang: str):
    new_slide(c, lang, 6)
    header(
        c,
        lang,
        t(lang, "05  /  DIAGNOSIS", "05  /  诊断"),
        t(lang, "The second link is the bottleneck.", "瓶颈在第二条链"),
        t(
            lang,
            "Disease-side signal is easier to find than direct target-drug engagement.",
            "疾病侧信号更容易找到，药物—靶点直接结合更难闭合。",
        ),
    )

    # dumbbell chart
    x0, x1 = 178, 604
    top, bottom = 360, 144
    rows = DATA
    n = len(rows)
    rh = (top - bottom) / n
    for tval in range(1, 6):
        x = x0 + (x1 - x0) * (tval - 1) / 4
        line(c, x, bottom - 2, x, top + 2, colors.HexColor("#E6E9E4"), 0.7)
        txt(c, lang, x, bottom - 15, str(tval), 7.2, FAINT, False, "center")

    for i, row in enumerate(rows):
        tid = row["task_id"][:2]
        y = top - (i + 0.52) * rh
        if tid == "07":
            c.setFillColor(SOFT_ORANGE)
            c.rect(M, y - 8, 570, 17, stroke=0, fill=1)
        short = SHORT_EN[tid] if lang == "en" else SHORT_ZH[tid]
        txt(c, lang, M, y - 3, f"{tid}  {short}", 7.7, INK, tid == "07")
        disease = row["dimensions"]["disease_target_evidence"]
        drug = row["dimensions"]["drug_target_evidence"]
        xd = x0 + (x1 - x0) * (disease - 1) / 4
        xg = x0 + (x1 - x0) * (drug - 1) / 4
        line(c, xd, y, xg, y, colors.HexColor("#B6BDB6"), 1.3)
        dot(c, xd, y, 4.1, NAVY)
        dot(c, xg, y, 4.1, ORANGE)

    # legend
    lx = x0
    ly = 118
    dot(c, lx, ly + 3, 4.1, NAVY)
    txt(c, lang, lx + 10, ly, t(lang, "disease-target", "疾病—靶点"), 7.5, MUTED)
    lx += 124
    dot(c, lx, ly + 3, 4.1, ORANGE)
    txt(c, lang, lx + 10, ly, t(lang, "target-drug", "靶点—药物"), 7.5, MUTED)
    txt(c, lang, x1, 87, t(lang, "Judge score (1-5), not a probability.", "Judge 分数（1–5），不是概率。"), 7.2, FAINT, False, "right")

    # right callouts
    x = 650
    w = 256
    callouts = [
        (
            t(lang, "Disease signal", "疾病侧信号"),
            t(lang, "Usually present, often with specificity gaps.", "通常能找到，但特异性证据仍不足。"),
            TEAL,
        ),
        (
            t(lang, "Drug link", "药物链"),
            t(lang, "02, 04, 09 are near misses on engagement.", "02、04、09 都停在 engagement near miss。"),
            ORANGE,
        ),
        (
            t(lang, "Docking-only", "只做 docking"),
            t(lang, "07: verdict right, evidence over-credited.", "07：结论对，证据被高估。"),
            RED,
        ),
        (
            t(lang, "Delivery", "交付"),
            t(lang, "05: strong evidence, no report, 0.669.", "05：证据不弱，没有报告，0.669。"),
            GRAY,
        ),
    ]
    yy = 330
    for name, body, colr in callouts:
        rect(c, x, yy - 50, w, 62, WHITE, colors.HexColor("#E0E4DF"), 7, 0.7)
        c.setFillColor(colr)
        c.rect(x, yy - 50, 4, 62, stroke=0, fill=1)
        txt(c, lang, x + 14, yy - 8, name, 9.2, colr, True)
        para(c, lang, x + 14, yy - 16, w - 24, body, 7.8, 10, MUTED)
        yy -= 72


# ---------------------------------------------------------------------------
# Slide 7: limitations / roadmap
# ---------------------------------------------------------------------------
def slide_roadmap(c: canvas.Canvas, lang: str):
    new_slide(c, lang, 7)
    header(
        c,
        lang,
        t(lang, "06  /  STATUS & ROADMAP", "06  /  版本定位与路线图"),
        t(lang, "A seed release, not a leaderboard.", "这是 Seed 版本，不是排行榜"),
        t(
            lang,
            "What this version is — and what the formal version must add.",
            "这一版是什么，以及正式版必须补什么。",
        ),
    )

    # two columns
    colw = 400
    y, h = 112, 250
    # now
    rect(c, M, y, colw, h, WHITE, colors.HexColor("#E0E4DF"), 9, 0.8, True)
    txt(c, lang, M + 20, y + h - 30, t(lang, "NOW  /  SEED 1.0", "现在  /  SEED 1.0"), 8.5, ORANGE, True)
    now_items = [
        t(lang, "10 tasks, 8 diseases", "10 道题，8 个疾病"),
        t(lang, "one re-scoring of 10 existing trajectories", "对 10 条已有轨迹做一次重新判分"),
        t(lang, "single-expert labels; one LLM judge", "单专家标签；单一 LLM judge"),
        t(lang, "no oracle / nop / mutation probes", "没有 oracle / nop / mutation 探针"),
        t(lang, "no fresh rollouts; contamination not ruled out", "没有新 rollout；未排除数据污染"),
    ]
    yy = y + h - 58
    for item in now_items:
        dot(c, M + 22, yy + 3, 2.8, ORANGE)
        para(c, lang, M + 32, yy + 10, colw - 50, item, 8.8, 11.5, INK)
        yy -= 34

    # next
    nx = M + colw + 42
    rect(c, nx, y, colw, h, SOFT_TEAL, colors.HexColor("#C9E2DB"), 9, 0.8, True)
    txt(c, lang, nx + 20, y + h - 30, t(lang, "NEXT  /  FORMAL VERSION", "下一步  /  正式版"), 8.5, TEAL, True)
    next_items = [
        t(lang, "larger suite + multi-annotator adjudication", "更大任务集 + 多标注者仲裁"),
        t(lang, "deterministic evidence audits + calibrated judge ensemble", "确定性证据审计 + 校准 judge 集成"),
        t(lang, "oracle / nop / mutation validation", "oracle / nop / mutation 验证"),
        t(lang, "fresh rollouts across harnesses and models", "跨 harness 与模型的新 rollout"),
        t(lang, "held-out + contamination checks", "held-out + 污染检查"),
    ]
    yy = y + h - 58
    for item in next_items:
        dot(c, nx + 22, yy + 3, 2.8, TEAL)
        para(c, lang, nx + 32, yy + 10, colw - 50, item, 8.8, 11.5, INK)
        yy -= 34

    # arrow between
    arrow(c, M + colw + 6, y + h / 2, nx - 8, y + h / 2, TEAL, 1.4, 7)

    txt(c, lang, M, 76, t(lang, "Read current numbers as a diagnostic case study, not a capability score.", "当前数字应作为诊断性案例研究来读，而不是能力分数。"), 9.4, NAVY, True)


# ---------------------------------------------------------------------------
# Slide 8: contribute
# ---------------------------------------------------------------------------
def slide_contribute(c: canvas.Canvas, lang: str):
    new_slide(c, lang, 8)
    header(
        c,
        lang,
        t(lang, "07  /  CONTRIBUTE", "07  /  贡献"),
        t(lang, "Add a task. Break the benchmark.", "加一道题，来击穿这个 benchmark"),
        t(
            lang,
            "We want new scientific tasks, not more prompt variants.",
            "我们需要新的科学任务，而不是更多 prompt 变体。",
        ),
    )

    steps = [
        (
            "01",
            t(lang, "Pick a real disease-target-drug triplet.", "选一个真实的疾病—靶点—药物三元组。"),
            t(lang, "With a published evidence chain, not a bare association.", "要有已发表的证据链，不只是裸关联。"),
        ),
        (
            "02",
            t(lang, "Scaffold a task folder.", "新建一个 task 目录。"),
            t(
                lang,
                "Start from the closest task; strip solutions and ground truth.",
                "从最接近的 task 起步；删掉 solution 和 ground truth。",
            ),
        ),
        (
            "03",
            t(lang, "Write instruction, rubric, policy, profile.", "写 instruction、rubric、policy、profile。"),
            t(lang, "Two links; allowed data; blocked sources; task labels.", "两条链；允许数据；禁止来源；任务标签。"),
        ),
        (
            "04",
            t(lang, "Validate with a run, nop, and positive control.", "用真实 run、nop 和阳性对照验证。"),
            t(lang, "If nop scores above zero, the verifier is too loose.", "如果 nop 不是 0，verifier 就太松。"),
        ),
    ]
    y = 326
    for num, title, sub in steps:
        dot(c, M + 13, y + 7, 13, SOFT_TEAL)
        txt(c, lang, M + 13, y + 2, num, 8, TEAL, True, "center")
        txt(c, lang, M + 40, y + 8, title, 11.2, INK, True)
        para(c, lang, M + 40, y - 6, 470, sub, 8.3, 11, MUTED)
        y -= 64

    # right card
    x = 590
    w = 316
    rect(c, x, 118, w, 262, NAVY, None, 10, 1)
    txt(c, lang, x + 22, 350, t(lang, "OPEN SOURCE", "开源"), 8, colors.HexColor("#A8C4DD"), True)
    txt(c, lang, x + 22, 320, t(lang, "Read it. Run it.", "读它，跑它。"), 18, WHITE, True)
    txt(c, lang, x + 22, 297, t(lang, "Break it. Send a task.", "打破它，提交一道题。"), 18, WHITE, True)
    line(c, x + 22, 278, x + w - 22, 278, colors.HexColor("#46627E"), 0.8)
    txt(c, lang, x + 22, 252, "GitHub", 7.5, colors.HexColor("#A8C4DD"), True)
    para(c, lang, x + 22, 244, w - 44, "github.com/scalingx666-ai/frontier-life-science-1.0", 7.8, 10, WHITE)
    txt(c, lang, x + 22, 205, "Hugging Face", 7.5, colors.HexColor("#A8C4DD"), True)
    para(c, lang, x + 22, 197, w - 44, "huggingface.co/datasets/scalingX/frontier-life-science-1.0", 7.8, 10, WHITE)
    txt(c, lang, x + 22, 158, "CONTRIBUTING.md", 7.5, colors.HexColor("#A8C4DD"), True)
    txt(c, lang, x + 22, 140, t(lang, "Full task-author checklist", "完整 task 作者清单"), 7.8, WHITE)

    txt(c, lang, M, 76, t(lang, "Negative and inconclusive tasks are first-class contributions.", "阴性和不确定的 task 同样是一等贡献。"), 8.6, TEAL, True)


# ---------------------------------------------------------------------------
# Build
# ---------------------------------------------------------------------------
def build(lang: str):
    lang_dir = OUT / ("en" if lang == "en" else "zh")
    lang_dir.mkdir(parents=True, exist_ok=True)
    pdf_path = OUT / f"frontier-life-science-1.0-{lang}.pdf"
    c = canvas.Canvas(str(pdf_path), pagesize=(PAGE_W, PAGE_H), pageCompression=1)
    c.setTitle(t(lang, "Frontier Life Science Bench 1.0 Seed - Conference slides", "前沿生命科学基准 1.0 Seed - 学术演讲 slides"))
    c.setAuthor("Scaling")
    c.setSubject(t(lang, "Disease-target-drug evidence construction benchmark", "疾病—靶点—药物证据构建 benchmark"))

    for fn in [
        slide_title,
        slide_problem,
        slide_design,
        slide_reward,
        slide_results,
        slide_bottleneck,
        slide_roadmap,
        slide_contribute,
    ]:
        fn(c, lang)
        c.showPage()
    c.save()

    doc = fitz.open(str(pdf_path))
    scale = 3.0
    for i, page in enumerate(doc):
        pix = page.get_pixmap(matrix=fitz.Matrix(scale, scale), alpha=False)
        png = lang_dir / f"slide-{i + 1:02d}.png"
        pix.save(str(png))
        print("wrote", png, pix.width, "x", pix.height)
    doc.close()
    print("wrote", pdf_path)


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    build("en")
    build("zh")
