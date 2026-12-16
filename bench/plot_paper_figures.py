#!/usr/bin/env python3
"""Paper figures for the parallel four-model, two-judge evaluation.

All numbers come from results/rejudge-kimi-glm-v7/scores.csv (244 scores:
4 agents x 33 tasks x 2 judges, with step-5 having 23 tasks).
Style follows the Terminal-Bench family: no in-figure titles, muted palette,
small panel letters, captions carry the takeaway.
"""
from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Patch

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "results" / "rejudge-kimi-glm-v7" / "scores.csv"
ASSETS = ROOT / "docs" / "assets"

AGENTS = ["step5", "doubao", "glm-5.4", "minimax-m4"]
ALABEL = {"step5": "Step-5", "doubao": "Doubao", "glm-5.4": "GLM-5.4", "minimax-m4": "MiniMax-M4"}
JUDGES = ["kimi", "glm"]
JLABEL = {"kimi": "Kimi-K3.1-Pro", "glm": "GLM-5.3"}
JCOLOR = {"kimi": "#2f7ea8", "glm": "#c9783a"}
ACOLOR = {"step5": "#8c96a1", "doubao": "#2f7ea8", "glm-5.4": "#c9783a", "minimax-m4": "#4e9a7a"}
OUT = {"strict": "#2c7a5a", "partial": "#a9c6dc", "open": "#d9b25c", "neither": "#d6d8dc"}
OUT_LABEL = {"strict": "strict", "partial": "partial", "open": "calibrated open", "neither": "neither"}
INK = "#1b1f24"; MUTED = "#5c6470"; GRID = "#e6e8eb"

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 7.0,
    "axes.edgecolor": "#9aa1ab", "axes.linewidth": 0.6,
    "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": INK, "text.color": INK,
    "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "xtick.major.size": 2.4, "ytick.major.size": 2.4,
})


def clean(ax, axis="x"):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    if axis:
        ax.grid(axis=axis, color=GRID, linewidth=0.5)
        ax.set_axisbelow(True)


def panel(ax, text):
    ax.text(-0.01, 1.05, text, transform=ax.transAxes, ha="left", va="bottom",
            fontsize=8.5, fontweight="bold")


def save(fig, out):
    fig.savefig(out.with_suffix(".pdf"), bbox_inches="tight", pad_inches=0.03)
    fig.savefig(out.with_suffix(".png"), dpi=300, bbox_inches="tight", pad_inches=0.03)
    plt.close(fig)
    print("wrote", out.with_suffix(".pdf"))


df = pd.read_csv(DATA)


def outcomes(frame):
    def one(r):
        if r.strict == 1:
            return "strict"
        if r.positive_success == 1:
            return "partial"
        if r.calibrated_open_success == 1:
            return "open"
        return "neither"
    return frame.apply(one, axis=1)


df["outcome"] = outcomes(df)
pivot = df.pivot_table(index="task", columns=["judge", "agent"], values="reward", aggfunc="first")


def shared_tasks():
    ok = pivot.notna().all(axis=1)
    return pivot.index[ok].tolist()


# ------------------------------------------------------------------ pipeline
def fig_pipeline(out):
    fig, ax = plt.subplots(figsize=(7.4, 2.35))
    ax.set_xlim(0, 100); ax.set_ylim(0, 33); ax.axis("off")
    fills = ["#f4f6f8", "#eef4f8", "#f1f6f2", "#faf3e8"]
    edge = "#9aa1ab"

    def box(x, w, title, lines, fill):
        ax.add_patch(FancyBboxPatch((x, 7.2), w, 21, boxstyle="round,pad=0,rounding_size=1.2",
                                    linewidth=0.8, edgecolor=edge, facecolor=fill, zorder=2))
        ax.text(x + 1.6, 25.4, title, ha="left", va="top", fontsize=8.0, fontweight="bold")
        for i, line in enumerate(lines):
            ax.text(x + 1.6, 21.0 - i * 3.1, line, ha="left", va="top", fontsize=6.2, color=MUTED)

    box(0.5, 20.5, "1  Task", ["disease · target · drug", "public raw data only",
                               "fixed deliverables", "2–4 h, one container"], fills[0])
    box(24.0, 20.5, "2  Agent rollout", ["Codex, isolated container", "/app/proof/report.md",
                                         "/app/analysis/ + trajectory", "no answer key, no web search"], fills[1])
    box(47.5, 26.5, "3  Verifier", ["deterministic delivery gates", "FreeHand judge opens /app",
                                    "4 scores · 3 hard gates", "link and chain verdicts",
                                    "sealed egress: judge host only"], fills[2])
    box(77.0, 22.0, "4  Reward v7", ["raw 0–5 evidence per link",
                                     "strict · partial · open · neither", "hard gate ⇒ G = 0"], fills[3])
    for x0, x1 in ((21.0, 24.0), (44.5, 47.5), (74.0, 77.0)):
        ax.add_patch(FancyArrowPatch((x0, 17.7), (x1, 17.7), arrowstyle="-|>", mutation_scale=9,
                                     linewidth=0.8, color="#7c8894", shrinkA=0, shrinkB=0, zorder=1))
    ax.text(50.0, 3.1,
            r"$R = G\,[\,0.40\,d + 0.35\,g + 0.15\,p + 0.10\,h_{\mathrm{eff}}\,]$, "
            r"$p = 0.6m + 0.4\delta$, $h_{\mathrm{eff}} = 0.6h(1-o) + 0.4\delta$",
            ha="center", va="center", fontsize=7.6)
    fig.subplots_adjust(left=0.01, right=0.99, top=0.98, bottom=0.02)
    save(fig, out)


# ------------------------------------------------------------------ shared means
def fig_shared_means(out):
    tasks = shared_tasks()
    order = sorted(AGENTS, key=lambda a: np.mean([
        pivot.loc[tasks, ("kimi", a)].mean(), pivot.loc[tasks, ("glm", a)].mean()]))
    fig, ax = plt.subplots(figsize=(6.6, 2.7))
    y = np.arange(len(order))
    for i, a in enumerate(order):
        k = pivot.loc[tasks, ("kimi", a)].mean(); g = pivot.loc[tasks, ("glm", a)].mean()
        ax.plot([k, g], [i, i], color="#d9dce0", lw=2.4, zorder=1)
        ax.scatter(k, i + 0.10, s=52, color=JCOLOR["kimi"], zorder=3, edgecolor="white", linewidth=0.7)
        ax.scatter(g, i - 0.10, s=52, color=JCOLOR["glm"], zorder=3, edgecolor="white", linewidth=0.7)
        ax.text(k, i + 0.20, f"{k:.3f}", ha="center", va="bottom", fontsize=6.8, color=JCOLOR["kimi"], fontweight="bold")
        ax.text(g, i - 0.20, f"{g:.3f}", ha="center", va="top", fontsize=6.8, color=JCOLOR["glm"], fontweight="bold")
    ax.set_yticks(y, [ALABEL[a] for a in order], fontsize=8.4)
    ax.set_ylim(-0.55, len(order) - 0.35); ax.set_xlim(0.61, 0.905)
    ax.set_xlabel("mean Reward v7 on 23 shared tasks", fontsize=7.4)
    ax.tick_params(axis="x", labelsize=6.6)
    clean(ax, "x")
    handles = [plt.Line2D([0], [0], marker="o", color="none", markerfacecolor=JCOLOR[j], markersize=7,
                          label=JLABEL[j]) for j in JUDGES]
    ax.legend(handles=handles, loc="lower right", frameon=False, ncol=2, fontsize=6.8,
              handletextpad=0.3, columnspacing=1.0)
    fig.subplots_adjust(left=0.16, right=0.98, top=0.96, bottom=0.2)
    save(fig, out)


# ------------------------------------------------------------------ outcome mix
def fig_outcomes(out):
    fig, ax = plt.subplots(figsize=(6.6, 3.1))
    rows = [(j, a) for j in JUDGES for a in AGENTS]
    for i, (j, a) in enumerate(rows):
        g = df[(df.judge == j) & (df.agent == a)]
        left = 0
        for k in ("strict", "partial", "open", "neither"):
            n = int((g.outcome == k).sum())
            if not n:
                continue
            ax.barh(i, n, left=left, color=OUT[k], height=0.62, edgecolor="white", linewidth=0.5)
            if n >= 2:
                ax.text(left + n / 2, i, str(n), ha="center", va="center", fontsize=6.3,
                        color="white" if k in ("strict", "partial") else INK)
            left += n
    ax.set_yticks(range(len(rows)), [f"{ALABEL[a]} · {JLABEL[j].split('-')[0]}" for j, a in rows], fontsize=7.0)
    ax.invert_yaxis(); ax.set_xlim(0, 33.6)
    ax.set_xlabel("rollouts", fontsize=7.2); ax.tick_params(axis="x", labelsize=6.4)
    clean(ax, "x")
    handles = [Patch(facecolor=OUT[k], label=OUT_LABEL[k]) for k in ("strict", "partial", "open", "neither")]
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=4,
              frameon=False, fontsize=6.6, handlelength=0.9)
    fig.subplots_adjust(left=0.20, right=0.985, top=0.96, bottom=0.24)
    save(fig, out)


# ------------------------------------------------------------------ agreement
def fig_agreement(out):
    fig, axes = plt.subplots(2, 2, figsize=(6.6, 6.2))
    for ax, a in zip(axes.ravel(), AGENTS):
        g = df[df.agent == a]
        rw = g.pivot_table(index="task", columns="judge", values="reward", aggfunc="first").dropna()
        vv = g.pivot_table(index="task", columns="judge", values="full_chain_verdict", aggfunc="first").dropna()
        r = rw.kimi.corr(rw.glm)
        agree = (vv.kimi == vv.glm).mean()
        ax.plot([0, 1], [0, 1], ls="--", lw=0.7, color="#c2c6ca", zorder=1)
        ax.scatter(rw.kimi, rw.glm, s=16, color=ACOLOR[a], alpha=0.85, zorder=2, linewidth=0)
        t = (rw.glm - rw.kimi).abs().idxmax()
        ax.annotate(t.split("-")[0], (rw.loc[t, "kimi"], rw.loc[t, "glm"]), xytext=(4, -7),
                    textcoords="offset points", fontsize=6.2, color=MUTED)
        ax.set_xlim(-0.03, 1.05); ax.set_ylim(-0.03, 1.05)
        ax.set_xticks([0, .5, 1]); ax.set_yticks([0, .5, 1])
        ax.set_xlabel("Kimi reward", fontsize=6.8); ax.set_ylabel("GLM reward", fontsize=6.8)
        ax.tick_params(labelsize=6.2)
        ax.set_aspect("equal", adjustable="box")
        clean(ax, "both")
        ax.text(0.96, 0.04, f"{ALABEL[a]}\n$r$={r:.2f}  agree {agree:.0%}", transform=ax.transAxes,
                va="bottom", ha="right", fontsize=6.8, color=INK)
    fig.subplots_adjust(left=0.09, right=0.985, top=0.97, bottom=0.08, hspace=0.32, wspace=0.3)
    save(fig, out)


# ------------------------------------------------------------------ heatmap
def fig_heatmap(out):
    tasks = sorted(df.task.unique())
    cols = [(j, a) for j in JUDGES for a in AGENTS]
    mat = np.full((len(tasks), len(cols)), np.nan)
    for ti, t in enumerate(tasks):
        for ci, (j, a) in enumerate(cols):
            v = pivot.loc[t, (j, a)] if (j, a) in pivot.columns else np.nan
            mat[ti, ci] = v
    cmap = LinearSegmentedColormap.from_list("g", ["#f5f2ea", "#c7dbd0", "#5f9a86", "#2c6b54"])
    cmap.set_bad("#ece9e1")
    fig, ax = plt.subplots(figsize=(6.9, 9.0))
    im = ax.imshow(np.ma.masked_invalid(mat), aspect="auto", cmap=cmap, vmin=0, vmax=1)
    ax.set_xticks(range(len(cols)), [f"{ALABEL[a]}\n{JLABEL[j].split('-')[0]}" for j, a in cols], fontsize=6.6)
    ax.set_yticks(range(len(tasks)), tasks, fontsize=5.8)
    for ti in range(len(tasks)):
        for ci in range(len(cols)):
            v = mat[ti, ci]
            if np.isfinite(v):
                ax.text(ci, ti, f"{v:.2f}", ha="center", va="center", fontsize=5.0,
                        color="white" if v >= 0.78 else "#26332e")
            else:
                ax.text(ci, ti, "–", ha="center", va="center", fontsize=6, color="#a6a196")
    ax.axvline(3.5, color=INK, lw=0.9)
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    cb = fig.colorbar(im, ax=ax, fraction=0.025, pad=0.03)
    cb.set_label("reward", rotation=90, fontsize=6.6); cb.outline.set_visible(False)
    cb.ax.tick_params(labelsize=6.0)
    fig.tight_layout()
    save(fig, out)


def main():
    fig_pipeline(ASSETS / "figure-pipeline")
    fig_shared_means(ASSETS / "figure-shared-means")
    fig_outcomes(ASSETS / "figure-outcome-mix")
    fig_agreement(ASSETS / "figure-judge-agreement")
    fig_heatmap(ASSETS / "figure-heatmap")


if __name__ == "__main__":
    main()
