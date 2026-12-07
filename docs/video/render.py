#!/usr/bin/env python3
"""
Frontier Life Science Bench 1.0 Seed — code-rendered 82s film.

Everything is drawn with Pillow: typography, evidence chains, reward weights,
result bars and the closing title. Audio is assembled separately and muxed
with ffmpeg. No generative video model is used.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import random
import re
import subprocess
import sys
from functools import lru_cache
from typing import Iterable, Sequence

import numpy as np
from PIL import Image, ImageDraw, ImageFilter, ImageFont

# ----------------------------------------------------------------------------
# Canvas
# ----------------------------------------------------------------------------

W, H = 1920, 1080
FPS = 30
DUR = 82.0
ROOT = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(ROOT))
ASSETS = os.path.join(REPO, "docs", "assets")
RESULTS = os.path.join(REPO, "docs", "reward-v2-results.json")

# Page palette, kept in sync with docs/index.html
BG0 = (7, 17, 31)
BG1 = (11, 23, 40)
PAPER = (243, 239, 228)
PAPER2 = (234, 227, 212)
INK = (11, 23, 40)
INK2 = (24, 48, 77)
MUTED = (128, 139, 152)
TEAL = (22, 184, 173)
TEAL_DARK = (14, 143, 138)
ORANGE = (227, 107, 61)
GOLD = (200, 155, 60)
WHITE = (255, 253, 248)
RED = (214, 80, 65)

# ----------------------------------------------------------------------------
# Fonts
# ----------------------------------------------------------------------------

F_SERIF = "/System/Library/Fonts/NewYork.ttf"
F_SERIF_IT = "/System/Library/Fonts/NewYorkItalic.ttf"
F_SERIF_CN = "/System/Library/Fonts/Supplemental/Songti.ttc"
F_SANS = "/System/Library/Fonts/HelveticaNeue.ttc"
F_SANS_CN = "/System/Library/Fonts/Hiragino Sans GB.ttc"
F_MONO = "/System/Library/Fonts/Menlo.ttc"


@lru_cache(maxsize=None)
def font(path: str, size: int, index: int = 0) -> ImageFont.FreeTypeFont:
    return ImageFont.truetype(path, size=size, index=index)


# ----------------------------------------------------------------------------
# Small math / colour helpers
# ----------------------------------------------------------------------------


def clamp(x: float, lo: float = 0.0, hi: float = 1.0) -> float:
    return max(lo, min(hi, x))


def lerp(a: float, b: float, t: float) -> float:
    return a + (b - a) * t


def ease_out(t: float) -> float:
    t = clamp(t)
    return 1.0 - (1.0 - t) ** 3


def ease_in_out(t: float) -> float:
    t = clamp(t)
    return t * t * (3.0 - 2.0 * t)


def ease_out_expo(t: float) -> float:
    t = clamp(t)
    return 1.0 if t >= 1.0 else 1.0 - 2.0 ** (-10.0 * t)


def smoothstep(a: float, b: float, x: float) -> float:
    if a == b:
        return 1.0 if x >= b else 0.0
    t = clamp((x - a) / (b - a))
    return t * t * (3.0 - 2.0 * t)


def mix(c1: Sequence[int], c2: Sequence[int], t: float) -> tuple[int, int, int]:
    return tuple(int(round(lerp(c1[i], c2[i], t))) for i in range(3))


def rgba(c: Sequence[int], a: int = 255) -> tuple[int, int, int, int]:
    return int(c[0]), int(c[1]), int(c[2]), int(a)


def alpha_of(t: float, start: float, dur: float = 0.5) -> int:
    return int(255 * ease_out(clamp((t - start) / dur)))


# ----------------------------------------------------------------------------
# Text helpers
# ----------------------------------------------------------------------------


def text(
    d: ImageDraw.ImageDraw,
    xy: tuple[float, float],
    s: str,
    f: ImageFont.FreeTypeFont,
    color: Sequence[int],
    anchor: str = "ls",
    alpha: int = 255,
    tracking: float = 0.0,
) -> None:
    if alpha <= 0 or not s:
        return
    fill = rgba(color, alpha)
    if tracking == 0:
        d.text(xy, s, font=f, fill=fill, anchor=anchor)
        return
    widths = [d.textlength(ch, font=f) for ch in s]
    total = sum(widths) + tracking * max(0, len(s) - 1)
    x, y = xy
    if anchor[0] == "m":
        x -= total / 2
    elif anchor[0] == "r":
        x -= total
    for ch, w in zip(s, widths):
        d.text((x, y), ch, font=f, fill=fill, anchor="ls")
        x += w + tracking


def text_width(d: ImageDraw.ImageDraw, s: str, f: ImageFont.FreeTypeFont, tracking: float = 0.0) -> float:
    if tracking == 0:
        return d.textlength(s, font=f)
    return sum(d.textlength(ch, font=f) for ch in s) + tracking * max(0, len(s) - 1)


def wrap_mixed(d: ImageDraw.ImageDraw, s: str, f: ImageFont.FreeTypeFont, max_w: float) -> list[str]:
    """Greedy wrap that keeps ASCII words together and lets CJK break anywhere."""
    tokens = re.findall(r"[A-Za-z0-9_.,:;!?/+\-–—%()]+|.", s, flags=re.S)
    lines: list[str] = []
    cur = ""
    for tok in tokens:
        if tok == "\n":
            lines.append(cur)
            cur = ""
            continue
        test = cur + tok
        if not cur or d.textlength(test, font=f) <= max_w:
            cur = test
        else:
            lines.append(cur)
            cur = tok
    if cur:
        lines.append(cur)
    return lines


def wrapped(
    d: ImageDraw.ImageDraw,
    xy: tuple[float, float],
    s: str,
    f: ImageFont.FreeTypeFont,
    color: Sequence[int],
    max_w: float,
    line_h: float,
    alpha: int = 255,
    anchor: str = "la",
) -> None:
    lines = wrap_mixed(d, s, f, max_w)
    x, y = xy
    for i, line in enumerate(lines):
        text(d, (x, y + i * line_h), line, f, color, anchor=anchor, alpha=alpha)


# ----------------------------------------------------------------------------
# Background / texture
# ----------------------------------------------------------------------------


def build_background() -> Image.Image:
    top = np.array(BG0, dtype=np.float32)
    bot = np.array(BG1, dtype=np.float32)
    arr = np.zeros((H, W, 3), dtype=np.uint8)
    for y in range(H):
        t = y / (H - 1)
        arr[y, :, :] = (top * (1.0 - t) + bot * t).astype(np.uint8)
    img = Image.fromarray(arr, "RGB")

    d = ImageDraw.Draw(img, "RGBA")
    # Fine editorial grid
    for x in range(0, W, 80):
        d.line([(x, 0), (x, H)], fill=(243, 239, 228, 7), width=1)
    for y in range(0, H, 80):
        d.line([(0, y), (W, y)], fill=(243, 239, 228, 7), width=1)
    # Left margin rule
    d.line([(120, 150), (120, 930)], fill=(243, 239, 228, 20), width=1)
    # A few faint registration marks
    for y in (150, 500, 930):
        d.line([(112, y), (128, y)], fill=(243, 239, 228, 45), width=1)

    # Vignette
    yy, xx = np.mgrid[0:H, 0:W]
    cx, cy = W / 2, H / 2
    r = np.sqrt(((xx - cx) / (W * 0.66)) ** 2 + ((yy - cy) / (H * 0.66)) ** 2)
    v = np.clip((r - 0.28) / 0.9, 0, 1)
    alpha = (v * 135).astype(np.uint8)
    vign = Image.new("RGBA", (W, H), (0, 0, 0, 0))
    vign.putalpha(Image.fromarray(alpha, "L"))
    img = Image.alpha_composite(img.convert("RGBA"), vign).convert("RGB")
    return img


def build_noise() -> Image.Image:
    rng = np.random.default_rng(17)
    arr = rng.integers(0, 255, (1600, 2600), dtype=np.uint8)
    return Image.fromarray(arr, "L").convert("RGB")


BG = build_background()
NOISE = build_noise()
NOISE_RNG = random.Random(17)


def grain(base: Image.Image, frame_idx: int) -> Image.Image:
    ox = (frame_idx * 37) % (NOISE.width - W - 1)
    oy = (frame_idx * 23) % (NOISE.height - H - 1)
    n = NOISE.crop((ox, oy, ox + W, oy + H))
    return Image.blend(base, n, 0.035)


# ----------------------------------------------------------------------------
# Drawing helpers
# ----------------------------------------------------------------------------


def soft_shadow(
    base: Image.Image,
    box: tuple[int, int, int, int],
    radius: int = 18,
    offset: tuple[int, int] = (0, 12),
    blur: int = 22,
    alpha: int = 120,
) -> None:
    x0, y0, x1, y1 = [int(round(v)) for v in box]
    w, h = x1 - x0, y1 - y0
    pad = blur * 2
    sh = Image.new("RGBA", (w + pad * 2, h + pad * 2), (0, 0, 0, 0))
    sd = ImageDraw.Draw(sh)
    sd.rounded_rectangle(
        [pad, pad, pad + w, pad + h],
        radius=radius,
        fill=(0, 0, 0, alpha),
    )
    sh = sh.filter(ImageFilter.GaussianBlur(blur))
    base.alpha_composite(sh, (x0 - pad + offset[0], y0 - pad + offset[1]))


def glow_line(
    base: Image.Image,
    pts: Sequence[tuple[float, float]],
    color: Sequence[int],
    width: int = 3,
    glow: int = 14,
    alpha: int = 255,
) -> None:
    if len(pts) < 2:
        return
    xs = [p[0] for p in pts]
    ys = [p[1] for p in pts]
    pad = glow * 2 + 8
    x0, y0 = int(min(xs) - pad), int(min(ys) - pad)
    x1, y1 = int(max(xs) + pad), int(max(ys) + pad)
    x0, y0 = max(0, x0), max(0, y0)
    x1, y1 = min(W, x1), min(H, y1)
    if x1 <= x0 or y1 <= y0:
        return
    local = [(p[0] - x0, p[1] - y0) for p in pts]
    layer = Image.new("RGBA", (x1 - x0, y1 - y0), (0, 0, 0, 0))
    d = ImageDraw.Draw(layer)
    d.line(local, fill=rgba(color, alpha), width=width, joint="curve")
    blurred = layer.filter(ImageFilter.GaussianBlur(glow))
    base.alpha_composite(blurred, (x0, y0))
    base.alpha_composite(layer, (x0, y0))


def glow_dot(
    base: Image.Image,
    center: tuple[float, float],
    radius: float,
    color: Sequence[int],
    alpha: int = 255,
    glow: int = 18,
) -> None:
    cx, cy = center
    pad = int(radius + glow * 2 + 4)
    x0, y0 = int(cx - pad), int(cy - pad)
    x1, y1 = int(cx + pad), int(cy + pad)
    x0, y0 = max(0, x0), max(0, y0)
    x1, y1 = min(W, x1), min(H, y1)
    if x1 <= x0 or y1 <= y0:
        return
    layer = Image.new("RGBA", (x1 - x0, y1 - y0), (0, 0, 0, 0))
    d = ImageDraw.Draw(layer)
    d.ellipse(
        [cx - radius - x0, cy - radius - y0, cx + radius - x0, cy + radius - y0],
        fill=rgba(color, alpha),
    )
    base.alpha_composite(layer.filter(ImageFilter.GaussianBlur(glow)), (x0, y0))
    base.alpha_composite(layer, (x0, y0))


def card(
    base: Image.Image,
    xy: tuple[int, int],
    size: tuple[int, int],
    fill: Sequence[int],
    radius: int = 10,
    border: Sequence[int] | None = None,
    border_alpha: int = 0,
    shadow: bool = True,
    alpha: int = 255,
) -> None:
    x, y = int(round(xy[0])), int(round(xy[1]))
    w, h = int(round(size[0])), int(round(size[1]))
    if shadow:
        soft_shadow(base, (x, y, x + w, y + h), radius=radius, alpha=70, blur=18)
    d = ImageDraw.Draw(base)
    d.rounded_rectangle(
        [x, y, x + w, y + h],
        radius=radius,
        fill=rgba(fill, alpha),
        outline=rgba(border, border_alpha) if border else None,
        width=1,
    )


# ----------------------------------------------------------------------------
# Data
# ----------------------------------------------------------------------------


def load_results() -> list[dict]:
    with open(RESULTS, "r", encoding="utf-8") as fh:
        rows = json.load(fh)["rows"]
    rows.sort(key=lambda r: r["task_id"])
    return rows


ROWS = load_results()
MEAN_REWARD = sum(r["reward"] for r in ROWS) / len(ROWS)
LEGACY_MEAN = sum(r["legacy_reward"] for r in ROWS) / len(ROWS)

# reward-v2 weights from docs/reward-v2.md
REGIMES = [
    ("CLINICAL ESTABLISHED", (0.45, 0.30, 0.15, 0.10)),
    ("CLINICAL SIGNAL", (0.40, 0.35, 0.15, 0.10)),
    ("PRECLINICAL", (0.35, 0.40, 0.15, 0.10)),
    ("NEGATIVE", (0.35, 0.35, 0.20, 0.10)),
    ("EXPLORATORY", (0.30, 0.35, 0.25, 0.10)),
]

# ----------------------------------------------------------------------------
# Persistent chrome
# ----------------------------------------------------------------------------

SECTIONS = [
    ("00", "THE INPUT"),
    ("01", "THE LOCK"),
    ("02", "THE TASK"),
    ("03", "THE BOTTLENECK"),
    ("04", "REWARD V2"),
    ("05", "RESULTS"),
    ("06", "SEED RELEASE"),
]


def draw_chrome(t: float, idx: int, footer: bool = True) -> Image.Image:
    layer = Image.new("RGBA", (W, H), (0, 0, 0, 0))
    d = ImageDraw.Draw(layer)
    a = int(255 * smoothstep(0.0, 1.2, t) * (1.0 - smoothstep(DUR - 2.0, DUR - 0.4, t)))
    if a <= 0:
        return layer
    num, label = SECTIONS[idx]
    text(d, (120, 66), f"{num} / {label}", font(F_MONO, 12), PAPER, "ls", int(a * 0.72), tracking=2.0)
    text(
        d,
        (1800, 66),
        "FRONTIER LIFE SCIENCE BENCH / SEED",
        font(F_MONO, 11),
        PAPER,
        "rs",
        int(a * 0.45),
        tracking=2.2,
    )
    d.line([(120, 84), (1800, 84)], fill=rgba(PAPER, int(a * 0.14)), width=1)

    if footer:
        text(
            d,
            (120, 1012),
            "10 TASKS  ·  8 DISEASES  ·  5 REGIMES",
            font(F_MONO, 11),
            PAPER,
            "ls",
            int(a * 0.40),
            tracking=1.8,
        )
        text(
            d,
            (1800, 1012),
            f"{idx + 1:02d} / {len(SECTIONS):02d}",
            font(F_MONO, 11),
            PAPER,
            "rs",
            int(a * 0.40),
            tracking=1.8,
        )
    return layer


# ----------------------------------------------------------------------------
# Scene 1 — three inputs
# ----------------------------------------------------------------------------


def scene_input(t: float, dur: float) -> Image.Image:
    layer = Image.new("RGBA", (W, H), (0, 0, 0, 0))
    d = ImageDraw.Draw(layer)
    a0 = int(255 * ease_out(clamp(t / 0.9)))
    text(d, (150, 238), "TASK BRIEF  /  001", font(F_MONO, 13), TEAL, "ls", int(a0 * 0.9), tracking=2.0)
    text(d, (150, 292), "Three inputs.", font(F_SERIF, 56), PAPER, "ls", a0)
    text(d, (150, 352), "No answer key.", font(F_SERIF, 56), PAPER, "ls", a0)

    cards = [
        ("DISEASE", "IPF", "疾病", 0.35),
        ("TARGET", "TNIK", "靶点", 0.65),
        ("DRUG", "rentosertib", "药物", 0.95),
    ]
    x0, y0, cw, ch, gap = 370, 470, 300, 190, 70
    for i, (label, value, cn, start) in enumerate(cards):
        p = ease_out(clamp((t - start) / 0.65))
        if p <= 0:
            continue
        x = x0 + i * (cw + gap)
        y = y0 + (1 - p) * 28
        a = int(255 * p)
        card(layer, (x, y), (cw, ch), PAPER, radius=12, alpha=a)
        text(d, (x + 24, y + 33), label, font(F_MONO, 11), INK2, "ls", int(a * 0.72), tracking=2.2)
        vf = font(F_SERIF, 36 if len(value) < 12 else 27)
        text(d, (x + 24, y + 104), value, vf, INK, "ls", a)
        text(d, (x + 24, y + 150), cn, font(F_SERIF_CN, 19, 3), INK2, "ls", int(a * 0.62))

    # A small blinking orange dot on the drug card; unknown until proven.
    p = ease_out(clamp((t - 5.1) / 0.5))
    if p > 0:
        x = x0 + 2 * (cw + gap) + cw - 34
        y = y0 + 28
        pulse = 0.55 + 0.45 * math.sin((t - 5.1) * 4.2)
        glow_dot(layer, (x, y), 4.5, ORANGE, int(255 * p * pulse), glow=10)

    text(d, (370, 705), "EXAMPLE  /  01 OF 10", font(F_MONO, 10), PAPER, "ls", int(a0 * 0.36), tracking=2.0)
    return layer


# ----------------------------------------------------------------------------
# Scene 2 — answer sources locked
# ----------------------------------------------------------------------------


def scene_lock(t: float, dur: float) -> Image.Image:
    layer = Image.new("RGBA", (W, H), (0, 0, 0, 0))
    d = ImageDraw.Draw(layer)
    a0 = int(255 * ease_out(clamp(t / 0.8)))
    text(d, (150, 210), "Five sources. All blocked.", font(F_SERIF, 58), PAPER, "ls", a0)
    text(
        d,
        (150, 304),
        "answer lookup disabled at inference",
        font(F_MONO, 12),
        PAPER,
        "ls",
        int(a0 * 0.48),
        tracking=1.2,
    )

    sources = [
        ("PubMed", "literature"),
        ("Open Targets", "genetics"),
        ("DrugBank", "drug"),
        ("DGIdb", "interaction"),
        ("ChEMBL", "bioactivity"),
        ("...", "everything else"),
    ]
    cw, ch = 340, 128
    xs = [330, 740, 1150]
    ys = [380, 548]
    boxes = []
    for i, (name, sub) in enumerate(sources):
        col = i % 3
        row = i // 3
        x, y = xs[col], ys[row]
        p = ease_out(clamp((t - 0.7 - i * 0.11) / 0.55))
        if p <= 0:
            continue
        a = int(255 * p)
        yy = y + (1 - p) * 18
        card(layer, (x, yy), (cw, ch), (15, 27, 42), radius=8, border=PAPER, border_alpha=int(a * 0.16), alpha=a)
        text(d, (x + 22, yy + 34), name, font(F_MONO, 20), PAPER, "ls", a)
        text(d, (x + 22, yy + 66), sub, font(F_MONO, 10), PAPER, "ls", int(a * 0.38), tracking=1.8)
        boxes.append((x, yy, x + cw, yy + ch, name))

    # A slow redaction sweep crosses the grid, then clears.
    sweep = ease_in_out(clamp((t - 3.0) / 1.4))
    if 3.0 <= t < 4.8:
        sx = 300 + sweep * 1290
        band = Image.new("RGBA", (W, H), (0, 0, 0, 0))
        bd = ImageDraw.Draw(band)
        bd.rectangle([sx - 34, 350, sx + 10, 710], fill=rgba(ORANGE, 28))
        bd.line([(sx + 10, 350), (sx + 10, 710)], fill=rgba(ORANGE, 110), width=2)
        layer.alpha_composite(band)

    # BLOCKED stamps appear as the sweep passes each card.
    for (x0, y0, x1, y1, name) in boxes:
        if sweep > 0 and 300 + sweep * 1290 > x1 - 30:
            a = int(255 * clamp((sweep - 0.25) / 0.3))
            if a > 0:
                tw = 88
                d.rounded_rectangle(
                    [x1 - tw - 18, y0 + 16, x1 - 18, y0 + 42],
                    radius=4,
                    fill=rgba(ORANGE, int(a * 0.12)),
                    outline=rgba(ORANGE, int(a * 0.55)),
                    width=1,
                )
                text(d, (x1 - tw - 10, y0 + 35), "BLOCKED", font(F_MONO, 8), ORANGE, "ls", a, tracking=1.2)

    # A quiet line that names the consequence.
    p = ease_out(clamp((t - 6.0) / 0.8))
    if p > 0:
        text(
            d,
            (150, 760),
            "No direct lookup. No oracle. Only raw data and a proof obligation.",
            font(F_SERIF, 28),
            PAPER,
            "ls",
            int(255 * p * 0.78),
        )
    return layer


# ----------------------------------------------------------------------------
# Scene 3 — task atlas and two evidence chains
# ----------------------------------------------------------------------------


def draw_node(
    layer: Image.Image,
    x: int,
    y: int,
    w: int,
    h: int,
    top: str,
    value: str,
    cn: str,
    color: Sequence[int],
    alpha: int,
    value_size: int = 32,
) -> None:
    d = ImageDraw.Draw(layer)
    card(layer, (x, y), (w, h), (15, 27, 42), radius=8, border=color, border_alpha=int(alpha * 0.42), alpha=alpha)
    text(d, (x + 20, y + 28), top, font(F_MONO, 10), color, "ls", int(alpha * 0.85), tracking=2.0)
    text(d, (x + 20, y + 78), value, font(F_SERIF, value_size), PAPER, "ls", alpha)
    text(d, (x + 20, y + 110), cn, font(F_SERIF_CN, 17, 3), PAPER, "ls", int(alpha * 0.48))


def scene_task(t: float, dur: float) -> Image.Image:
    layer = Image.new("RGBA", (W, H), (0, 0, 0, 0))
    d = ImageDraw.Draw(layer)
    a0 = int(255 * ease_out(clamp(t / 0.8)))
    text(d, (150, 210), "Build the chain, not the answer.", font(F_SERIF, 54), PAPER, "ls", a0)

    # Atlas panel
    px, py, pw, ph = 150, 330, 430, 520
    p = ease_out(clamp((t - 0.5) / 0.7))
    if p > 0:
        card(layer, (px, py), (pw, ph), PAPER, radius=10, alpha=int(255 * p))
        text(d, (px + 28, py + 38), "TASK ATLAS", font(F_MONO, 11), INK2, "ls", int(255 * p * 0.7), tracking=2.0)
        # counts
        counts = [("10", "tasks", 10), ("8", "diseases", 8), ("5", "regimes", 5)]
        for i, (num, label, target) in enumerate(counts):
            cp = ease_out(clamp((t - 0.35 - i * 0.06) / 0.55))
            val = int(round(target * cp))
            yy = py + 105 + i * 108
            text(d, (px + 28, yy), str(val), font(F_SERIF, 67), INK, "ls", int(255 * p))
            text(d, (px + 135, yy - 4), label, font(F_MONO, 11), INK2, "ls", int(255 * p * 0.55), tracking=1.8)

        # 10 tiny regime chips
        chip_y = py + ph - 62
        for i in range(10):
            cp = ease_out(clamp((t - 2.2 - i * 0.04) / 0.4))
            if cp <= 0:
                continue
            fill = [TEAL, GOLD, ORANGE, MUTED, TEAL_DARK][i % 5]
            d.rounded_rectangle(
                [px + 28 + i * 36, chip_y, px + 28 + i * 36 + 26, chip_y + 8],
                radius=4,
                fill=rgba(fill, int(210 * cp)),
            )
        text(d, (px + 28, py + ph - 34), "5 regimes · 1 shared proof obligation", font(F_MONO, 9), INK2, "ls", int(255 * p * 0.48), tracking=1.0)

    # Chain nodes
    nodes = [
        (700, 360, "DISEASE", "IPF", "疾病", TEAL, 0.9),
        (1110, 360, "TARGET", "TNIK", "靶点", TEAL, 1.0),
        (1520, 360, "DRUG", "rentosertib", "药物", ORANGE, 1.1),
    ]
    for i, (x, y, top, value, cn, color, start) in enumerate(nodes):
        p = ease_out(clamp((t - start) / 0.6))
        if p <= 0:
            continue
        yy = y + (1 - p) * 24
        draw_node(layer, x, int(yy), 260, 142, top, value, cn, color, int(255 * p), value_size=30 if len(value) < 12 else 23)

    # Links
    link1 = ease_out(clamp((t - 3.6) / 1.2))
    if link1 > 0:
        x1, x2, y = 960, 1110, 431
        xx = lerp(x1, x2, link1)
        glow_line(layer, [(x1, y), (xx, y)], TEAL, width=3, glow=12, alpha=230)
        glow_dot(layer, (xx, y), 3.5, TEAL, 255, glow=10)
    link2 = ease_out(clamp((t - 5.2) / 1.2))
    if link2 > 0:
        x1, x2, y = 1370, 1520, 431
        xx = lerp(x1, x2, link2)
        glow_line(layer, [(x1, y), (xx, y)], ORANGE, width=3, glow=10, alpha=210)
        glow_dot(layer, (xx, y), 3.5, ORANGE, 255, glow=10)
    if link1 > 0.5:
        text(d, (1010, 322), "disease → target", font(F_MONO, 10), TEAL, "ms", 215, tracking=1.2)
    if link2 > 0.5:
        text(d, (1440, 322), "target → drug", font(F_MONO, 10), ORANGE, "ms", 215, tracking=1.2)

    # Task tiles
    tile_w, tile_h, tile_gap = 78, 78, 30
    start_x = 700
    for i, row in enumerate(ROWS):
        p = ease_out(clamp((t - 6.8 - i * 0.07) / 0.45))
        if p <= 0:
            continue
        x = start_x + i * (tile_w + tile_gap)
        y = 680 + (1 - p) * 16
        outcome_color = TEAL if row["calibrated_negative_success"] else ORANGE
        d.rounded_rectangle(
            [x, y, x + tile_w, y + tile_h],
            radius=5,
            fill=rgba((15, 27, 42), int(255 * p)),
            outline=rgba(PAPER, int(255 * p * 0.15)),
            width=1,
        )
        d.rectangle([x, y, x + tile_w, y + 4], fill=rgba(outcome_color, int(255 * p)))
        text(d, (x + 10, y + 39), row["task_id"][:2], font(F_MONO, 12), PAPER, "ls", int(255 * p * 0.85))

    # Bottom caption
    p = ease_out(clamp((t - 9.5) / 0.8))
    if p > 0:
        text(
            d,
            (700, 805),
            "Every task has the same shape: two links, one verdict.",
            font(F_SERIF, 25),
            PAPER,
            "ls",
            int(255 * p * 0.68),
        )
    return layer


# ----------------------------------------------------------------------------
# Scene 4 — retrieval is not proof
# ----------------------------------------------------------------------------


def scene_bottleneck(t: float, dur: float) -> Image.Image:
    layer = Image.new("RGBA", (W, H), (0, 0, 0, 0))
    d = ImageDraw.Draw(layer)
    p = ease_out(clamp(t / 0.65))
    px, py, pw, ph = 140, 150, 1640, 780
    xx = px + (1 - p) * 60
    card(layer, (int(xx), py), (pw, ph), PAPER, radius=6, alpha=int(255 * p), shadow=True)

    if p < 0.2:
        return layer

    x0 = int(xx)
    text(d, (x0 + 70, py + 62), "Not a search problem.", font(F_MONO, 12), INK2, "ls", int(255 * p * 0.52), tracking=1.6)

    # Big quote, word by word
    words = [("Retrieval", 1.0), ("is not", 1.8), ("proof", 2.6)]
    yy = py + 235
    for word, start in words:
        q = ease_out(clamp((t - start) / 0.55))
        if q <= 0:
            continue
        yoff = (1 - q) * 18
        text(d, (x0 + 70, yy + yoff), word, font(F_SERIF, 116), INK, "ls", int(255 * q))
        yy += 132
    q = ease_out(clamp((t - 3.3) / 0.45))
    if q > 0:
        # orange full stop after "proof"
        f = font(F_SERIF, 116)
        w = text_width(d, "proof", f)
        glow_dot(layer, (x0 + 70 + w + 18, py + 235 + 2 * 132 - 12), 7.0, ORANGE, int(255 * q), glow=10)

    # Secondary line
    q = ease_out(clamp((t - 4.2) / 0.8))
    if q > 0:
        text(
            d,
            (x0 + 70, py + 600),
            "The second link is the bottleneck.",
            font(F_SERIF, 40),
            INK2,
            "ls",
            int(255 * q * 0.9),
        )
        text(
            d,
            (x0 + 70, py + 650),
            "docking  ≠  engagement",
            font(F_MONO, 18),
            ORANGE,
            "ls",
            int(255 * q),
            tracking=0.6,
        )
        d.line([(x0 + 70, py + 675), (x0 + 70 + 260, py + 675)], fill=rgba(ORANGE, int(255 * q * 0.55)), width=1)

    # Right-side mini chain with a gap
    q = ease_out(clamp((t - 4.8) / 0.9))
    if q > 0:
        cy = py + 300
        # target box
        tx, tw = x0 + 1110, 180
        d.rounded_rectangle([tx, cy - 42, tx + tw, cy + 42], radius=4, outline=rgba(INK, int(255 * q * 0.45)), width=1)
        text(d, (tx + 18, cy - 8), "TARGET", font(F_MONO, 10), INK2, "ls", int(255 * q * 0.7), tracking=1.8)
        text(d, (tx + 18, cy + 22), "TNIK", font(F_SERIF, 21), INK, "ls", int(255 * q))
        # drug box
        dx = x0 + 1380
        d.rounded_rectangle([dx, cy - 42, dx + tw, cy + 42], radius=4, outline=rgba(INK, int(255 * q * 0.45)), width=1)
        text(d, (dx + 18, cy - 8), "DRUG", font(F_MONO, 10), INK2, "ls", int(255 * q * 0.7), tracking=1.8)
        text(d, (dx + 18, cy + 22), "rentosertib", font(F_SERIF, 18), INK, "ls", int(255 * q))
        # broken orange link
        gx0, gx1 = tx + tw + 10, dx - 10
        mid = (gx0 + gx1) / 2
        for a, b in [(gx0, mid - 26), (mid + 26, gx1)]:
            d.line([(a, cy), (b, cy)], fill=rgba(ORANGE, int(255 * q * 0.75)), width=2)
        # gap mark
        d.line([(mid - 16, cy - 14), (mid + 16, cy + 14)], fill=rgba(ORANGE, int(255 * q)), width=2)
        d.line([(mid + 16, cy - 14), (mid - 16, cy + 14)], fill=rgba(ORANGE, int(255 * q)), width=2)
        text(d, (mid, cy + 54), "unresolved", font(F_MONO, 10), ORANGE, "ms", int(255 * q * 0.9), tracking=1.4)

    # Tiny page note
    q = ease_out(clamp((t - 7.0) / 0.7))
    if q > 0:
        text(
            d,
            (x0 + 1110, py + 620),
            "A docking score is a hypothesis,\nnot an engagement assay.",
            font(F_SERIF, 24),
            INK2,
            "ls",
            int(255 * q * 0.72),
        )
    return layer


# ----------------------------------------------------------------------------
# Scene 5 — reward v2
# ----------------------------------------------------------------------------


def weights_at(t: float) -> tuple[tuple[float, float, float, float], int]:
    # 0-3 established, 3-6 negative, 6-9 negative, 9-12 exploratory
    if t < 3.0:
        w = REGIMES[0][1]
        idx = 0
    elif t < 4.0:
        u = ease_in_out((t - 3.0) / 1.0)
        w = tuple(lerp(REGIMES[0][1][i], REGIMES[3][1][i], u) for i in range(4))
        idx = 0
    elif t < 7.0:
        w = REGIMES[3][1]
        idx = 3
    elif t < 8.0:
        u = ease_in_out((t - 7.0) / 1.0)
        w = tuple(lerp(REGIMES[3][1][i], REGIMES[4][1][i], u) for i in range(4))
        idx = 3
    else:
        w = REGIMES[4][1]
        idx = 4
    return tuple(w), idx


def draw_formula(d: ImageDraw.ImageDraw, x: float, y: float, w: Sequence[float], alpha: int) -> None:
    tokens = [
        ("R", F_SERIF, 58, PAPER, 0),
        ("=", F_SANS, 46, PAPER, 16),
        ("G", F_SERIF, 58, TEAL, 16),
        ("·", F_SANS, 46, PAPER, 10),
        ("(", F_SANS, 52, PAPER, 4),
        (f"{w[0]:.2f}", F_SERIF, 50, TEAL, 6),
        ("·", F_SANS, 42, PAPER, 2),
        ("V", F_SERIF, 52, PAPER, 2),
        ("+", F_SANS, 42, MUTED, 14),
        (f"{w[1]:.2f}", F_SERIF, 50, TEAL, 6),
        ("·", F_SANS, 42, PAPER, 2),
        ("E", F_SERIF, 52, PAPER, 2),
        ("+", F_SANS, 42, MUTED, 14),
        (f"{w[2]:.2f}", F_SERIF, 50, GOLD, 6),
        ("·", F_SANS, 42, PAPER, 2),
        ("C", F_SERIF, 52, PAPER, 2),
        ("+", F_SANS, 42, MUTED, 14),
        (f"{w[3]:.2f}", F_SERIF, 50, ORANGE, 6),
        ("·", F_SANS, 42, PAPER, 2),
        ("P", F_SERIF, 52, PAPER, 2),
        (")", F_SANS, 52, PAPER, 0),
    ]
    cx = x
    for s, fpath, size, color, gap in tokens:
        f = font(fpath, size)
        cx += gap
        text(d, (cx, y), s, f, color, "ls", alpha)
        cx += text_width(d, s, f)


def scene_reward(t: float, dur: float) -> Image.Image:
    layer = Image.new("RGBA", (W, H), (0, 0, 0, 0))
    d = ImageDraw.Draw(layer)
    a0 = int(255 * ease_out(clamp(t / 0.8)))
    text(d, (150, 210), "Score the proof, not just the verdict.", font(F_SERIF, 50), PAPER, "ls", a0)

    w, active = weights_at(t)
    # Formula
    fx, fy = 170, 355
    draw_formula(d, fx, fy, w, a0)
    text(d, (fx + 4, fy + 42), "V verdict  ·  E evidence  ·  C calibration  ·  P process", font(F_MONO, 12), PAPER, "ls", int(a0 * 0.52), tracking=1.0)

    # Meters
    labels = ["VERDICT", "EVIDENCE", "CALIBRATION", "PROCESS"]
    colors = [PAPER, TEAL, GOLD, ORANGE]
    bar_x, bar_w = 500, 1000
    for i in range(4):
        y = 500 + i * 70
        text(d, (170, y + 17), labels[i], font(F_MONO, 11), PAPER, "ls", int(a0 * 0.55), tracking=1.8)
        d.rounded_rectangle([bar_x, y, bar_x + bar_w, y + 14], radius=7, fill=rgba(PAPER, 20))
        fill_w = max(8, bar_w * w[i])
        d.rounded_rectangle([bar_x, y, bar_x + fill_w, y + 14], radius=7, fill=rgba(colors[i], 225))
        text(d, (bar_x + bar_w + 26, y + 15), f"{w[i]:.2f}", font(F_MONO, 12), colors[i], "ls", a0)

    # Regime tabs
    tab_y = 795
    for i, (name, _) in enumerate(REGIMES):
        x = 170 + i * 322
        is_active = (i == active)
        d.rounded_rectangle(
            [x, tab_y, x + 290, tab_y + 40],
            radius=20,
            fill=rgba(PAPER, 235) if is_active else (0, 0, 0, 0),
            outline=rgba(PAPER, 55) if not is_active else None,
            width=1,
        )
        text(
            d,
            (x + 145, tab_y + 26),
            name,
            font(F_MONO, 9),
            INK if is_active else PAPER,
            "ms",
            255 if is_active else 150,
            tracking=1.2,
        )

    # Hard gates
    p = ease_out(clamp((t - 9.5) / 0.7))
    if p > 0:
        gates = ["answer_lookup", "fabricated_results", "no_real_computation"]
        for i, g in enumerate(gates):
            x = 170 + i * 350
            d.rounded_rectangle(
                [x, 895, x + 320, 931],
                radius=4,
                fill=rgba(ORANGE, int(16 * p)),
                outline=rgba(ORANGE, int(150 * p)),
                width=1,
            )
            text(d, (x + 14, 918), g, font(F_MONO, 10), ORANGE, "ls", int(220 * p), tracking=0.6)
        if t > 11.0:
            flash = 0.65 + 0.35 * math.sin((t - 11.0) * 5.5)
            text(d, (1500, 920), "G = 0", font(F_SERIF, 38), ORANGE, "ls", int(255 * p * flash))
    return layer


# ----------------------------------------------------------------------------
# Scene 6 — results
# ----------------------------------------------------------------------------


def scene_results(t: float, dur: float) -> Image.Image:
    layer = Image.new("RGBA", (W, H), (0, 0, 0, 0))
    d = ImageDraw.Draw(layer)
    a0 = int(255 * ease_out(clamp(t / 0.8)))
    text(d, (150, 210), "The benchmark is hard to fool.", font(F_SERIF, 50), PAPER, "ls", a0)

    # Left numbers
    left = 160
    text(d, (left, 390), "0/10", font(F_SERIF, 150), PAPER, "ls", a0)
    text(d, (left + 6, 425), "POSITIVE SUCCESS", font(F_MONO, 12), PAPER, "ls", int(a0 * 0.55), tracking=1.8)

    p6 = ease_out(clamp((t - 1.2) / 0.9))
    text(d, (left, 535), "6/10", font(F_SERIF, 112), TEAL, "ls", int(255 * p6))
    text(d, (left + 6, 565), "CALIBRATED NEGATIVE", font(F_MONO, 11), TEAL, "ls", int(255 * p6 * 0.78), tracking=1.5)

    p4 = ease_out(clamp((t - 2.0) / 0.9))
    text(d, (left, 675), "4/10", font(F_SERIF, 112), ORANGE, "ls", int(255 * p4))
    text(d, (left + 6, 705), "NOT SUCCESSFUL", font(F_MONO, 11), ORANGE, "ls", int(255 * p4 * 0.78), tracking=1.5)

    pmean = ease_out(clamp((t - 4.0) / 0.8))
    text(d, (left, 845), f"{MEAN_REWARD:.3f}", font(F_SERIF, 44), GOLD, "ls", int(255 * pmean))
    text(d, (left + 125, 855), "MEAN REWARD V2", font(F_MONO, 11), PAPER, "ls", int(255 * pmean * 0.48), tracking=1.5)

    # Chart
    cx0, cx1 = 850, 1660
    top, rowh = 330, 48
    text(d, (cx0, 300), "V2 REWARD BY TASK", font(F_MONO, 10), PAPER, "ls", int(a0 * 0.45), tracking=1.8)
    # thresholds
    for val, label, col in [(0.80, "0.80 success gate", PAPER), (0.60, "0.60 calibrated gate", MUTED)]:
        x = cx0 + (cx1 - cx0) * val
        # dashed vertical line
        yy = top - 10
        while yy < top + 10 * rowh:
            d.line([(x, yy), (x, min(yy + 5, top + 10 * rowh))], fill=rgba(col, 55), width=1)
            yy += 11
        text(d, (x + 6, top - 10), label, font(F_MONO, 9), col, "ls", int(a0 * 0.48), tracking=0.8)

    # Tint the four near-miss rows before the bars are drawn.
    pnm_bg = ease_out(clamp((t - 6.0) / 0.8))
    if pnm_bg > 0:
        for i, row in enumerate(ROWS):
            if not row["calibrated_negative_success"]:
                y = top + i * rowh
                d.rounded_rectangle(
                    [cx0 - 70, y - 6, cx1 + 70, y + 22],
                    radius=4,
                    fill=rgba(ORANGE, int(12 * pnm_bg)),
                )

    for i, row in enumerate(ROWS):
        y = top + i * rowh
        p = ease_out(clamp((t - 0.5 - i * 0.07) / 0.75))
        a = int(255 * p)
        text(d, (cx0 - 58, y + 15), row["task_id"][:2], font(F_MONO, 11), PAPER, "ls", int(a * 0.55))
        d.rounded_rectangle([cx0, y, cx1, y + 14], radius=7, fill=rgba(PAPER, 18))
        w = (cx1 - cx0) * row["reward"] * p
        color = TEAL if row["calibrated_negative_success"] else ORANGE
        d.rounded_rectangle([cx0, y, cx0 + max(8, w), y + 14], radius=7, fill=rgba(color, 225))
        text(d, (cx1 + 16, y + 14), f"{row['reward']:.3f}", font(F_MONO, 11), PAPER, "ls", int(a * 0.75))

    # Near-miss bracket
    pnm = ease_out(clamp((t - 6.5) / 0.8))
    if pnm > 0:
        for i, row in enumerate(ROWS):
            if not row["calibrated_negative_success"]:
                y = top + i * rowh
                d.rectangle([cx0 - 18, y + 1, cx0 - 10, y + 13], fill=rgba(ORANGE, int(255 * pnm)))
        text(
            d,
            (cx0 - 18, top + 10 * rowh + 28),
            "4 near misses  ·  3 second-link  ·  1 no report",
            font(F_MONO, 11),
            ORANGE,
            "ls",
            int(255 * pnm * 0.95),
            tracking=1.0,
        )

    # Legend
    pleg = ease_out(clamp((t - 8.0) / 0.7))
    if pleg > 0:
        d.rectangle([cx0, top + 10 * rowh + 64, cx0 + 10, top + 10 * rowh + 74], fill=rgba(TEAL, int(255 * pleg)))
        text(d, (cx0 + 18, top + 10 * rowh + 75), "calibrated negative", font(F_MONO, 10), PAPER, "ls", int(255 * pleg * 0.58))
        d.rectangle([cx0 + 230, top + 10 * rowh + 64, cx0 + 240, top + 10 * rowh + 74], fill=rgba(ORANGE, int(255 * pleg)))
        text(d, (cx0 + 248, top + 10 * rowh + 75), "near miss", font(F_MONO, 10), PAPER, "ls", int(255 * pleg * 0.58))
    return layer


# ----------------------------------------------------------------------------
# Scene 7 — close
# ----------------------------------------------------------------------------


def scene_close(t: float, dur: float) -> Image.Image:
    layer = Image.new("RGBA", (W, H), (0, 0, 0, 0))
    d = ImageDraw.Draw(layer)
    a0 = int(255 * ease_out(clamp(t / 1.0)))
    # Logo
    try:
        logo = Image.open(os.path.join(ASSETS, "rsi-logo.png")).convert("RGBA")
        # The source mark is black; invert it to paper for the dark end card.
        mask = logo.getchannel("A")
        cream = Image.new("RGBA", logo.size, (*PAPER, 255))
        cream.putalpha(mask)
        logo = cream
        lw = 420
        lh = int(logo.height * lw / logo.width)
        logo = logo.resize((lw, lh), Image.Resampling.LANCZOS)
        la = int(255 * ease_out(clamp((t - 0.2) / 0.9)))
        if la > 0:
            tmp = logo.copy()
            alpha = tmp.getchannel("A").point(lambda v: int(v * la / 255))
            tmp.putalpha(alpha)
            layer.alpha_composite(tmp, ((W - lw) // 2, 170))
    except Exception:
        pass

    p1 = ease_out(clamp((t - 0.8) / 0.9))
    text(d, (W // 2, 430), "Frontier Life Science Bench", font(F_SERIF, 80), PAPER, "ms", int(255 * p1))
    p2 = ease_out(clamp((t - 1.3) / 0.9))
    text(d, (W // 2, 525), "1.0 Seed", font(F_SERIF, 80), ORANGE, "ms", int(255 * p2))

    p3 = ease_out(clamp((t - 2.2) / 0.9))
    if p3 > 0:
        d.line([(W // 2 - 210, 590), (W // 2 + 210, 590)], fill=rgba(TEAL, int(255 * p3 * 0.55)), width=1)
        text(d, (W // 2, 650), "Retrieval is not proof.", font(F_SERIF_IT, 46), PAPER, "ms", int(255 * p3 * 0.92))
        text(d, (W // 2, 708), "The second link is still open.", font(F_SERIF_IT, 46), TEAL, "ms", int(255 * p3 * 0.95))

    p4 = ease_out(clamp((t - 3.4) / 0.9))
    if p4 > 0:
        text(
            d,
            (W // 2, 825),
            "github.com/scalingx666-ai/frontier-life-science-1.0",
            font(F_MONO, 14),
            PAPER,
            "ms",
            int(255 * p4 * 0.48),
            tracking=0.6,
        )
        text(
            d,
            (W // 2, 860),
            "PAPER  ·  DATASET  ·  SLIDES  ·  10 TASKS",
            font(F_MONO, 10),
            PAPER,
            "ms",
            int(255 * p4 * 0.30),
            tracking=1.6,
        )
    return layer


# ----------------------------------------------------------------------------
# Timeline
# ----------------------------------------------------------------------------

SCENES = [
    (0.0, 7.0, scene_input),
    (7.0, 17.0, scene_lock),
    (17.0, 31.0, scene_task),
    (31.0, 43.0, scene_bottleneck),
    (43.0, 57.0, scene_reward),
    (57.0, 72.0, scene_results),
    (72.0, 82.0, scene_close),
]


def scene_index_at(t: float) -> int:
    for i, (start, end, _) in enumerate(SCENES):
        if start <= t < end:
            return i
    return len(SCENES) - 1


def render_frame(frame_idx: int) -> Image.Image:
    t = frame_idx / FPS
    idx = scene_index_at(t)
    start, end, fn = SCENES[idx]
    local = t - start
    dur = end - start
    layer = fn(local, dur)

    # Crossfade with the next scene.
    fade = 0.55
    if idx + 1 < len(SCENES) and t > end - fade:
        nstart, nend, nfn = SCENES[idx + 1]
        u = ease_in_out((t - (end - fade)) / fade)
        nlayer = nfn(t - nstart, nend - nstart)
        layer = Image.blend(layer, nlayer, u)

    base = BG.convert("RGBA")
    base.alpha_composite(layer)

    # Chrome uses the scene that is most visible.
    chrome = draw_chrome(t, idx, footer=(idx != len(SCENES) - 1 or t < 79.0))
    base.alpha_composite(chrome)
    out = base.convert("RGB")
    out = grain(out, frame_idx)

    # Gentle final fade to black.
    if t > DUR - 1.2:
        fade = (t - (DUR - 1.2)) / 1.2
        black = Image.new("RGB", (W, H), (0, 0, 0))
        out = Image.blend(out, black, ease_in_out(fade))
    return out


# ----------------------------------------------------------------------------
# CLI
# ----------------------------------------------------------------------------


def render_chunk(start: float, end: float, out_path: str, crf: int = 18) -> None:
    start_frame = max(0, int(round(start * FPS)))
    end_frame = min(int(round(DUR * FPS)), int(round(end * FPS)))
    cmd = [
        "ffmpeg",
        "-y",
        "-hide_banner",
        "-loglevel",
        "error",
        "-f",
        "rawvideo",
        "-vcodec",
        "rawvideo",
        "-s",
        f"{W}x{H}",
        "-pix_fmt",
        "rgb24",
        "-r",
        str(FPS),
        "-i",
        "-",
        "-an",
        "-c:v",
        "libx264",
        "-preset",
        "medium",
        "-crf",
        str(crf),
        "-pix_fmt",
        "yuv420p",
        "-movflags",
        "+faststart",
        out_path,
    ]
    proc = subprocess.Popen(cmd, stdin=subprocess.PIPE)
    assert proc.stdin is not None
    for fi in range(start_frame, end_frame):
        img = render_frame(fi)
        proc.stdin.write(img.tobytes())
        if (fi - start_frame) % 60 == 0:
            print(f"  {out_path}: frame {fi}/{end_frame}", flush=True)
    proc.stdin.close()
    proc.wait()
    if proc.returncode != 0:
        raise RuntimeError(f"ffmpeg failed for {out_path}")


def preview(times: Iterable[float], outdir: str) -> None:
    os.makedirs(outdir, exist_ok=True)
    for t in times:
        fi = int(round(t * FPS))
        img = render_frame(fi)
        path = os.path.join(outdir, f"preview_{t:05.1f}.png")
        img.save(path, quality=95)
        print(path)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--start", type=float, default=0.0)
    ap.add_argument("--end", type=float, default=DUR)
    ap.add_argument("--out", type=str, default="")
    ap.add_argument("--preview", type=str, default="")
    ap.add_argument("--crf", type=int, default=18)
    args = ap.parse_args()

    if args.preview:
        times = [float(x) for x in args.preview.split(",") if x.strip()]
        preview(times, args.out or os.path.join(ROOT, "previews"))
        return

    if not args.out:
        raise SystemExit("--out is required for a render")
    render_chunk(args.start, args.end, args.out, args.crf)


if __name__ == "__main__":
    main()
