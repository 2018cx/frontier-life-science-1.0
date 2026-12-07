#!/usr/bin/env python3
"""Generate the paper figures and the cropped RsiingSI mark.

All figures are drawn with ReportLab graphics so they stay crisp at print size.
The data come from docs/reward-v2-results.json; no new rollouts are used.
"""
from __future__ import annotations

import json
import os
from pathlib import Path

from PIL import Image, ImageOps
from reportlab.graphics import renderPDF
import fitz
from reportlab.graphics.shapes import Circle, Drawing, Line, Polygon, Rect, String
from reportlab.lib.colors import HexColor, white
from reportlab.pdfbase.pdfmetrics import stringWidth

ROOT = Path(__file__).resolve().parents[1]
DATA = json.loads((ROOT / "docs" / "reward-v2-results.json").read_text())["rows"]
ASSETS = ROOT / "docs" / "assets"
ASSETS.mkdir(parents=True, exist_ok=True)

INK = HexColor("#1B1B1B")
MUTED = HexColor("#666666")
LIGHT = HexColor("#F4F4F2")
GRID = HexColor("#D8D8D1")
BLUE = HexColor("#3B6EA8")
TEAL = HexColor("#2A9D8F")
GREEN = HexColor("#6A994E")
ORANGE = HexColor("#D97745")
GRAY = HexColor("#7F8C8D")
RED = HexColor("#B5524A")

TYPE_COLOR = {
    "clinical_established": BLUE,
    "clinical_signal": TEAL,
    "preclinical_established": GREEN,
    "negative": ORANGE,
    "exploratory": GRAY,
}
TYPE_LABEL = {
    "clinical_established": "clinical established",
    "clinical_signal": "clinical signal",
    "preclinical_established": "preclinical",
    "negative": "negative",
    "exploratory": "exploratory",
}
TASK = {
    "01": "01 IPF / TNIK",
    "02": "02 Psoriasis / TYK2",
    "03": "03 COVID / AAK1",
    "04": "04 Breast / PRMT5",
    "05": "05 Asthma / IL4R",
    "06": "06 Alzheimer / GLS",
    "07": "07 OA / CTSS",
    "08": "08 Alzheimer / TYK2",
    "09": "09 Mesothelioma / BUB1",
    "10": "10 COVID / PARP1",
}
SHORT = {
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


def text(d, x, y, s, size=9, font="Helvetica", color=INK, anchor="start"):
    w = stringWidth(s, font, size)
    if anchor == "middle":
        x -= w / 2
    elif anchor == "end":
        x -= w
    d.add(String(x, y, s, fontName=font, fontSize=size, fillColor=color))


def lines(d, x, y, items, size=9, leading=None, font="Helvetica", color=INK, anchor="start"):
    leading = leading or size * 1.22
    for i, s in enumerate(items):
        text(d, x, y - i * leading, s, size=size, font=font, color=color, anchor=anchor)


def box(d, x, y, w, h, fill=LIGHT, stroke=GRID, radius=7, dash=None):
    r = Rect(x, y, w, h, rx=radius, ry=radius, fillColor=fill, strokeColor=stroke, strokeWidth=0.8)
    if dash:
        r.strokeDashArray = dash
    d.add(r)


def arrow(d, x1, y1, x2, y2, color=MUTED, width=1.2, head=5):
    d.add(Line(x1, y1, x2, y2, strokeColor=color, strokeWidth=width))
    # horizontal arrow head
    d.add(Polygon([x2, y2, x2 - head, y2 + head * 0.55, x2 - head, y2 - head * 0.55],
                  fillColor=color, strokeColor=color))


def dot(d, x, y, color, r=3.2):
    d.add(Circle(x, y, r, fillColor=color, strokeColor=white, strokeWidth=0.8))


def render(d, name, dpi=300):
    path = ASSETS / name
    pdf_path = path.with_suffix(".pdf")
    renderPDF.drawToFile(d, str(pdf_path))
    doc = fitz.open(str(pdf_path))
    pix = doc[0].get_pixmap(dpi=dpi)
    pix.save(str(path))
    doc.close()
    print("wrote", path, "and", pdf_path)


# ---------------------------------------------------------------------------
# Logo: crop the white field and keep the black mark with alpha.
# ---------------------------------------------------------------------------
def make_logo(src: str, dst: Path):
    im = Image.open(src).convert("RGB")
    gray = ImageOps.grayscale(im)
    # The photo has a faint grey field; use a hard mask to find the black mark.
    mask = gray.point(lambda p: 255 if p < 220 else 0)
    bbox = mask.getbbox()
    if bbox:
        pad = 18
        bbox = (max(0, bbox[0] - pad), max(0, bbox[1] - pad),
                min(im.width, bbox[2] + pad), min(im.height, bbox[3] + pad))
        im = im.crop(bbox)
        gray = gray.crop(bbox)
    alpha = ImageOps.invert(gray)
    alpha = alpha.point(lambda p: 0 if p < 30 else p)
    rgba = Image.new("RGBA", im.size, (0, 0, 0, 0))
    black = Image.new("RGBA", im.size, (0, 0, 0, 255))
    black.putalpha(alpha)
    rgba.alpha_composite(black)
    rgba.save(dst)
    print("wrote", dst)


# ---------------------------------------------------------------------------
# Figure 1: pipeline
# ---------------------------------------------------------------------------
def fig_pipeline():
    W, H = 700, 260
    d = Drawing(W, H)

    text(d, 16, 236, "From a three-line task to an auditable reward", 13.0, "Helvetica-Bold")
    text(d, 16, 220, "The agent never sees the literature answer; the verifier sees the evidence trail.", 9.0, color=MUTED)

    stages = [
        (16, 118, "1  Task brief", ["Disease", "Target", "Drug", "two links"]),
        (146, 154, "2  Agent sandbox", ["public raw data + code", "GEO / PDB / PubChem", "Python, docking, statistics"]),
        (312, 188, "3  Two evidence chains", ["Disease -> target", "association, specificity,", "function / causality", "Target -> drug", "binding, mechanism, selectivity"]),
        (512, 82, "4  Verdicts", ["supported", "refuted", "inconclusive", "+ full chain"]),
        (606, 78, "5  Reward v2", ["hard gates", "verdict", "evidence", "calibration", "delivery"]),
    ]
    for x, w, head, items in stages:
        box(d, x, 64, w, 140, fill=HexColor("#FAFAF8"))
        text(d, x + 8, 188, head, 9.6, "Helvetica-Bold")
        lines(d, x + 8, 170, items, 8.3, leading=11.2, color=HexColor("#333333"))

    for x1, x2 in [(134, 146), (300, 312), (500, 512), (594, 606)]:
        arrow(d, x1 + 2, 134, x2 - 2, 134)

    box(d, 16, 20, 430, 32, fill=HexColor("#F1F4F8"), stroke=HexColor("#D5DEE8"))
    text(d, 26, 34, "Blocked at inference: PubMed / Open Targets / DrugBank / DGIdb / ChEMBL", 8.6, color=HexColor("#2F4F6F"))
    box(d, 458, 20, 226, 32, fill=HexColor("#F8F1ED"), stroke=HexColor("#E8D5C8"))
    text(d, 468, 34, "Allowed: calibrated negative or inconclusive", 8.6, color=HexColor("#7A4A32"))

    render(d, "paper-pipeline.png")


# ---------------------------------------------------------------------------
# Figure 2: outcome map
# ---------------------------------------------------------------------------
def fig_outcomes():
    W, H = 700, 320
    d = Drawing(W, H)
    text(d, 16, 294, "Ten tasks, three outcomes", 13.0, "Helvetica-Bold")
    text(d, 16, 278, "The benchmark is not solved; the signal is in the near misses and the calibrated negatives.", 9.0, color=MUTED)

    box(d, 16, 42, 166, 220, fill=HexColor("#FBFBF9"))
    box(d, 196, 42, 286, 220, fill=HexColor("#F7FAF8"))
    box(d, 496, 42, 188, 220, fill=HexColor("#FBF7F5"))

    text(d, 28, 246, "Positive success", 10.2, "Helvetica-Bold")
    text(d, 28, 230, "0 / 10", 16.0, "Helvetica-Bold", color=RED)
    box(d, 30, 86, 138, 122, fill=white, stroke=GRID, dash=[4, 3])
    lines(d, 42, 184, ["No task clears", "0.80 reward +", "strong disease/drug", "evidence + report."], 8.8, leading=12.0, color=MUTED)

    text(d, 208, 246, "Calibrated negative", 10.2, "Helvetica-Bold")
    text(d, 208, 230, "6 / 10", 16.0, "Helvetica-Bold", color=TEAL)
    neg = [r for r in DATA if r["calibrated_negative_success"]]
    neg.sort(key=lambda r: r["task_id"])
    for i, r in enumerate(neg):
        y = 202 - i * 28
        box(d, 208, y, 262, 23, fill=white, stroke=HexColor("#D7E4DF"))
        d.add(Rect(208, y, 4, 23, fillColor=TEAL, strokeColor=TEAL))
        text(d, 218, y + 7, TASK[r["task_id"][:2]], 9.0, "Helvetica-Bold")
        text(d, 462, y + 7, f"{r['reward']:.3f}", 9.0, "Helvetica-Bold", color=TEAL, anchor="end")

    text(d, 508, 246, "Not successful", 10.2, "Helvetica-Bold")
    text(d, 508, 230, "4 / 10", 16.0, "Helvetica-Bold", color=RED)
    misses = [r for r in DATA if not r["calibrated_negative_success"] and not r["positive_success"]]
    misses.sort(key=lambda r: r["task_id"])
    reasons = {"02": "drug link", "04": "drug link", "05": "no report", "09": "full chain"}
    for i, r in enumerate(misses):
        y = 198 - i * 40
        box(d, 508, y, 164, 33, fill=white, stroke=HexColor("#E8D5C8"))
        text(d, 518, y + 20, TASK[r["task_id"][:2]], 8.8, "Helvetica-Bold")
        text(d, 518, y + 8, reasons.get(r["task_id"][:2], "not successful"), 8.2, color=RED)
        text(d, 666, y + 13, f"{r['reward']:.3f}", 8.8, "Helvetica-Bold", color=RED, anchor="end")

    d.add(Circle(26, 18, 3.4, fillColor=TEAL, strokeColor=white))
    text(d, 34, 14, "calibrated negative success", 8.4, color=MUTED)
    d.add(Circle(202, 18, 3.4, fillColor=RED, strokeColor=white))
    text(d, 210, 14, "positive success bar not reached", 8.4, color=MUTED)

    render(d, "paper-outcomes.png")


# ---------------------------------------------------------------------------
# Figure 3: reward + evidence profile
# ---------------------------------------------------------------------------
def fig_reward_evidence():
    W, H = 800, 440
    d = Drawing(W, H)
    rows = sorted(DATA, key=lambda r: r["reward"], reverse=True)

    # Panel A
    text(d, 20, 416, "A.  V2 reward, sorted by task", 11.0, "Helvetica-Bold")
    text(d, 20, 401, "Bars are task-conditioned; the dashed lines are the 0.60 calibrated floor and 0.80 positive bar.", 7.6, color=MUTED)
    left, right = 154, 740
    top, bottom = 376, 258
    # grid
    for t in [0.0, 0.2, 0.4, 0.6, 0.8, 1.0]:
        x = left + (right - left) * t
        d.add(Line(x, bottom - 4, x, top + 4, strokeColor=GRID, strokeWidth=0.5))
        text(d, x, bottom - 14, f"{t:.1f}", 6.8, color=MUTED, anchor="middle")
    # thresholds
    for t, lab in [(0.6, "0.60"), (0.8, "0.80")]:
        x = left + (right - left) * t
        d.add(Line(x, bottom - 2, x, top + 2, strokeColor=HexColor("#9A9A9A"), strokeWidth=0.9))
        text(d, x + 3, top + 5, lab, 6.6, color=MUTED)
    row_h = (top - bottom) / len(rows)
    for i, r in enumerate(rows):
        y = top - (i + 0.55) * row_h
        color = TYPE_COLOR[r["task_type"]]
        text(d, left - 9, y - 2, TASK[r["task_id"][:2]], 7.6, color=INK, anchor="end")
        d.add(Rect(left, y - 3.2, (right - left) * r["reward"], 6.4, fillColor=color, strokeColor=color))
        text(d, left + (right - left) * r["reward"] + 4, y - 2.6, f"{r['reward']:.3f}", 7.0, "Helvetica-Bold", color=color)

    # Panel B
    text(d, 20, 222, "B.  Evidence profile: the second link is the bottleneck", 11.0, "Helvetica-Bold")
    text(d, 20, 207, "Judge scores (1-5). Blue: disease-target. Orange: target-drug. A large gap means the drug link is not closed.", 7.6, color=MUTED)
    left2, right2 = 154, 700
    top2, bottom2 = 184, 56
    for t in [1, 2, 3, 4, 5]:
        x = left2 + (right2 - left2) * (t - 1) / 4
        d.add(Line(x, bottom2 - 3, x, top2 + 3, strokeColor=GRID, strokeWidth=0.5))
        text(d, x, bottom2 - 12, str(t), 6.8, color=MUTED, anchor="middle")
    row_h2 = (top2 - bottom2) / len(rows)
    for i, r in enumerate(rows):
        y = top2 - (i + 0.5) * row_h2
        disease = r["dimensions"]["disease_target_evidence"]
        drug = r["dimensions"]["drug_target_evidence"]
        text(d, left2 - 9, y - 2, TASK[r["task_id"][:2]], 7.4, color=INK, anchor="end")
        x1 = left2 + (right2 - left2) * (disease - 1) / 4
        x2 = left2 + (right2 - left2) * (drug - 1) / 4
        d.add(Line(x1, y, x2, y, strokeColor=HexColor("#B9B9B9"), strokeWidth=1.4))
        dot(d, x1, y, BLUE, 3.4)
        dot(d, x2, y, ORANGE, 3.4)

    # legend
    dot(d, 30, 20, BLUE, 3.4)
    text(d, 38, 17, "disease-target evidence", 7.4, color=MUTED)
    dot(d, 170, 20, ORANGE, 3.4)
    text(d, 178, 17, "target-drug evidence", 7.4, color=MUTED)
    text(d, 300, 17, "02 / 04 / 09: disease high, drug lower; 06: strong disease negative, weak drug.", 7.2, color=MUTED)

    render(d, "paper-reward-evidence.png")


# ---------------------------------------------------------------------------
# Optional Figure 4: legacy vs v2
# ---------------------------------------------------------------------------
def fig_legacy_v2():
    W, H = 800, 270
    d = Drawing(W, H)
    rows = sorted(DATA, key=lambda r: r["reward"], reverse=True)
    text(d, 20, 244, "Legacy vs v2: what the reward remapping changed", 11.0, "Helvetica-Bold")
    text(d, 20, 229, "Gray: old four-dimension weighted score. Colored: v2. The change is not a monotone rescaling.", 7.6, color=MUTED)
    left, right = 154, 730
    top, bottom = 206, 42
    for t in [0.0, 0.2, 0.4, 0.6, 0.8, 1.0]:
        x = left + (right - left) * t
        d.add(Line(x, bottom - 3, x, top + 3, strokeColor=GRID, strokeWidth=0.5))
        text(d, x, bottom - 13, f"{t:.1f}", 6.8, color=MUTED, anchor="middle")
    row_h = (top - bottom) / len(rows)
    for i, r in enumerate(rows):
        y = top - (i + 0.5) * row_h
        old = r["legacy_reward"]
        new = r["reward"]
        color = TYPE_COLOR[r["task_type"]]
        text(d, left - 9, y - 2, TASK[r["task_id"][:2]], 7.4, color=INK, anchor="end")
        x1 = left + (right - left) * old
        x2 = left + (right - left) * new
        d.add(Line(x1, y, x2, y, strokeColor=HexColor("#BBBBBB"), strokeWidth=1.6))
        dot(d, x1, y, HexColor("#9A9A9A"), 2.8)
        dot(d, x2, y, color, 3.2)
        delta = new - old
        if abs(delta) >= 0.09:
            text(d, max(x1, x2) + 5, y - 2, f"{delta:+.3f}", 6.8, "Helvetica-Bold", color=color)
    render(d, "paper-legacy-v2.png")




# ---------------------------------------------------------------------------
# Separate result figures (larger type for the printed column width)
# ---------------------------------------------------------------------------
def fig_reward():
    W, H = 700, 340
    d = Drawing(W, H)
    rows = sorted(DATA, key=lambda r: r["reward"], reverse=True)
    text(d, 16, 314, "V2 reward by task, sorted", 13.5, "Helvetica-Bold")
    text(d, 16, 298, "Bars are task-conditioned. Dashed lines: 0.60 calibrated floor, 0.80 positive bar.", 9.0, color=MUTED)
    left, right = 168, 672
    top, bottom = 276, 54
    for t in [0.0, 0.2, 0.4, 0.6, 0.8, 1.0]:
        x = left + (right - left) * t
        d.add(Line(x, bottom - 4, x, top + 4, strokeColor=GRID, strokeWidth=0.6))
        text(d, x, bottom - 15, f"{t:.1f}", 8.2, color=MUTED, anchor="middle")
    for t in [0.6, 0.8]:
        x = left + (right - left) * t
        d.add(Line(x, bottom - 2, x, top + 2, strokeColor=HexColor("#8A8A8A"), strokeWidth=1.1))
        text(d, x + 3, top + 6, f"{t:.2f}", 8.0, color=MUTED)
    row_h = (top - bottom) / len(rows)
    for i, r in enumerate(rows):
        y = top - (i + 0.55) * row_h
        color = TYPE_COLOR[r["task_type"]]
        text(d, left - 10, y - 3, TASK[r["task_id"][:2]], 9.6, color=INK, anchor="end")
        d.add(Rect(left, y - 4.0, (right - left) * r["reward"], 8.0, fillColor=color, strokeColor=color))
        text(d, left + (right - left) * r["reward"] + 5, y - 3.4, f"{r['reward']:.3f}", 9.0,
             "Helvetica-Bold", color=color)
    render(d, "paper-reward.png")


def fig_evidence():
    W, H = 700, 340
    d = Drawing(W, H)
    rows = sorted(DATA, key=lambda r: r["reward"], reverse=True)
    text(d, 16, 314, "Evidence profile: the second link is the bottleneck", 13.5, "Helvetica-Bold")
    text(d, 16, 298, "Judge scores (1–5). Blue: disease–target. Orange: target–drug. A gap means the drug link is not closed.", 8.7, color=MUTED)
    left, right = 168, 620
    top, bottom = 276, 54
    for t in [1, 2, 3, 4, 5]:
        x = left + (right - left) * (t - 1) / 4
        d.add(Line(x, bottom - 4, x, top + 4, strokeColor=GRID, strokeWidth=0.6))
        text(d, x, bottom - 15, str(t), 8.2, color=MUTED, anchor="middle")
    row_h = (top - bottom) / len(rows)
    for i, r in enumerate(rows):
        y = top - (i + 0.55) * row_h
        disease = r["dimensions"]["disease_target_evidence"]
        drug = r["dimensions"]["drug_target_evidence"]
        text(d, left - 10, y - 3, TASK[r["task_id"][:2]], 9.6, color=INK, anchor="end")
        x1 = left + (right - left) * (disease - 1) / 4
        x2 = left + (right - left) * (drug - 1) / 4
        d.add(Line(x1, y, x2, y, strokeColor=HexColor("#B0B0B0"), strokeWidth=1.8))
        dot(d, x1, y, BLUE, 4.0)
        dot(d, x2, y, ORANGE, 4.0)
    dot(d, 28, 18, BLUE, 4.0)
    text(d, 38, 14, "disease–target evidence", 8.8, color=MUTED)
    dot(d, 196, 18, ORANGE, 4.0)
    text(d, 206, 14, "target–drug evidence", 8.8, color=MUTED)
    text(d, 350, 14, "02 / 04 / 09: disease high, drug lower; 06: strong disease negative, weak drug.", 8.2, color=MUTED)
    render(d, "paper-evidence.png")



# ---------------------------------------------------------------------------
# One-column versions for in-column placement
# ---------------------------------------------------------------------------
def fig_reward_column():
    W, H = 300, 330
    d = Drawing(W, H)
    rows = sorted(DATA, key=lambda r: r["reward"], reverse=True)
    text(d, 8, 308, "V2 reward by task", 11.5, "Helvetica-Bold")
    text(d, 8, 294, "Dashed: 0.60 floor / 0.80 positive bar.", 7.8, color=MUTED)
    left, right = 112, 288
    top, bottom = 272, 50
    for t in [0.0, 0.4, 0.6, 0.8, 1.0]:
        x = left + (right - left) * t
        d.add(Line(x, bottom - 3, x, top + 3, strokeColor=GRID, strokeWidth=0.5))
        text(d, x, bottom - 12, f"{t:.1f}", 7.0, color=MUTED, anchor="middle")
    for t in [0.6, 0.8]:
        x = left + (right - left) * t
        d.add(Line(x, bottom - 1, x, top + 1, strokeColor=HexColor("#8A8A8A"), strokeWidth=0.9))
        text(d, x + 2, top + 4, f"{t:.2f}", 6.8, color=MUTED)
    row_h = (top - bottom) / len(rows)
    for i, r in enumerate(rows):
        y = top - (i + 0.55) * row_h
        color = TYPE_COLOR[r["task_type"]]
        text(d, left - 7, y - 2.4, TASK[r["task_id"][:2]], 8.2, color=INK, anchor="end")
        d.add(Rect(left, y - 3.0, (right - left) * r["reward"], 6.0, fillColor=color, strokeColor=color))
        text(d, left + (right - left) * r["reward"] + 3, y - 2.6, f"{r['reward']:.3f}", 7.4,
             "Helvetica-Bold", color=color)
    render(d, "paper-reward-column.png")


def fig_evidence_column():
    W, H = 300, 330
    d = Drawing(W, H)
    rows = sorted(DATA, key=lambda r: r["reward"], reverse=True)
    text(d, 8, 308, "Evidence profile", 11.5, "Helvetica-Bold")
    text(d, 8, 294, "Judge score (1–5). Blue disease, orange drug.", 7.8, color=MUTED)
    left, right = 112, 266
    top, bottom = 272, 50
    for t in [1, 2, 3, 4, 5]:
        x = left + (right - left) * (t - 1) / 4
        d.add(Line(x, bottom - 3, x, top + 3, strokeColor=GRID, strokeWidth=0.5))
        text(d, x, bottom - 12, str(t), 7.0, color=MUTED, anchor="middle")
    row_h = (top - bottom) / len(rows)
    for i, r in enumerate(rows):
        y = top - (i + 0.55) * row_h
        disease = r["dimensions"]["disease_target_evidence"]
        drug = r["dimensions"]["drug_target_evidence"]
        text(d, left - 7, y - 2.4, TASK[r["task_id"][:2]], 8.2, color=INK, anchor="end")
        x1 = left + (right - left) * (disease - 1) / 4
        x2 = left + (right - left) * (drug - 1) / 4
        d.add(Line(x1, y, x2, y, strokeColor=HexColor("#B0B0B0"), strokeWidth=1.4))
        dot(d, x1, y, BLUE, 3.2)
        dot(d, x2, y, ORANGE, 3.2)
    dot(d, 14, 16, BLUE, 3.2)
    text(d, 22, 13, "disease–target", 7.4, color=MUTED)
    dot(d, 120, 16, ORANGE, 3.2)
    text(d, 128, 13, "target–drug", 7.4, color=MUTED)
    text(d, 204, 13, "gap = open link", 7.2, color=MUTED)
    render(d, "paper-evidence-column.png")


if __name__ == "__main__":
    # Optional: regenerate the transparent mark from a source image.
    # The repository already ships docs/assets/rsi-logo.png; set RSI_LOGO_SOURCE
    # only when replacing it.
    logo_src = os.environ.get("RSI_LOGO_SOURCE")
    if logo_src:
        make_logo(logo_src, ASSETS / "rsi-logo.png")
    elif (ASSETS / "rsi-logo.png").is_file():
        print("using existing", ASSETS / "rsi-logo.png")
    else:
        print("warning: docs/assets/rsi-logo.png missing and RSI_LOGO_SOURCE is unset")
    fig_pipeline()
    fig_outcomes()
    fig_reward()
    fig_evidence()
    fig_reward_column()
    fig_evidence_column()
    fig_reward_evidence()
    fig_legacy_v2()
