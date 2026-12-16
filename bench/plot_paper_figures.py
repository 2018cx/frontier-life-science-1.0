#!/usr/bin/env python3
"""Paper figures for the parallel three-model, two-judge evaluation.

All numbers come from results/model-comparison/scores.csv. The evaluated
three models are doubao-seed-evolving, GLM-5.4 and MiniMax-M4, each on all
33 tasks under both judges (99 rollouts, 198 scores).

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
DATA = ROOT / "results" / "model-comparison" / "scores.csv"
ASSETS = ROOT / "docs" / "assets"

AGENTS = ["doubao", "glm-5.4", "minimax-m4"]
ALABEL = {"doubao": "doubao-seed-evolving", "glm-5.4": "GLM-5.4", "minimax-m4": "MiniMax-M4"}
JUDGES = ["kimi", "glm"]
JLABEL = {"kimi": "Kimi-K3.1-Pro", "glm": "GLM-5.3"}
JCOLOR = {"kimi": "#2f7ea8", "glm": "#c9783a"}
ACOLOR = {"doubao": "#2f7ea8", "glm-5.4": "#c9783a", "minimax-m4": "#4e9a7a"}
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
    ax.text(-0.01, 1.04, text, transform=ax.transAxes, ha="left", va="bottom",
            fontsize=8.5, fontweight="bold")


def save(fig, out):
    fig.savefig(out.with_suffix(".pdf"), bbox_inches="tight", pad_inches=0.03)
    fig.savefig(out.with_suffix(".png"), dpi=300, bbox_inches="tight", pad_inches=0.03)
    plt.close(fig)
    print("wrote", out.with_suffix(".pdf"))


df = pd.read_csv(DATA)
df = df[df.agent.isin(AGENTS)].copy()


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
TASKS = sorted(df.task.unique())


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
    box(77.0, 22.0, "4  Reward", ["raw 0–5 evidence per link",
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


# ------------------------------------------------------------------ leaderboard
def fig_leaderboard(out):
    fig, axes = plt.subplots(1, 2, figsize=(6.8, 1.95), sharex=True)
    for ax, j, letter in zip(axes, JUDGES, ("a", "b")):
        vals = {a: pivot.loc[TASKS, (j, a)].mean() for a in AGENTS}
        order = sorted(AGENTS, key=lambda a: -vals[a])
        y = np.arange(len(order))
        ax.barh(y, [vals[a] for a in order], height=0.62, color=JCOLOR[j],
                edgecolor="white", linewidth=0.6, zorder=2)
        for i, a in enumerate(order):
            ax.text(vals[a] + 0.014, i, f"{vals[a]:.3f}", va="center", ha="left",
                    fontsize=7.0, color=INK, fontweight="bold")
        ax.set_yticks(y, [f"#{i + 1}  {ALABEL[a]}" for i, a in enumerate(order)], fontsize=7.4)
        ax.set_ylim(len(order) - 0.45, -0.55)
        ax.set_xlim(0, 1.08)
        ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
        ax.set_xticklabels(["0", "0.25", "0.50", "0.75", "1.00"], fontsize=6.3)
        ax.set_xlabel("mean Reward on 33 tasks", fontsize=7.0)
        ax.tick_params(axis="y", length=0)
        clean(ax, "x")
        panel(ax, letter)
        ax.text(0.5, 1.045, JLABEL[j], transform=ax.transAxes, ha="center", va="bottom",
                fontsize=7.8, fontweight="bold")
    fig.subplots_adjust(left=0.20, right=0.985, top=0.85, bottom=0.24, wspace=0.68)
    save(fig, out)


# ------------------------------------------------------------------ outcome mix
def fig_outcomes(out):
    fig, ax = plt.subplots(figsize=(6.6, 2.55))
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
                        color="white" if k == "strict" else INK)
            else:
                ax.text(left + n / 2, i - 0.36, str(n), ha="center", va="bottom", fontsize=5.8,
                        color=INK)
            left += n
    ax.set_yticks(range(len(rows)),
                  [f"{ALABEL[a]} · {JLABEL[j].split('-')[0]}" for j, a in rows], fontsize=6.8)
    ax.invert_yaxis(); ax.set_xlim(0, 33.6)
    ax.set_xlabel("rollouts", fontsize=7.2); ax.tick_params(axis="x", labelsize=6.4)
    clean(ax, "x")
    handles = [Patch(facecolor=OUT[k], label=OUT_LABEL[k]) for k in ("strict", "partial", "open", "neither")]
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=4,
              frameon=False, fontsize=6.6, handlelength=0.9)
    fig.subplots_adjust(left=0.245, right=0.985, top=0.96, bottom=0.26)
    save(fig, out)


# ------------------------------------------------------------------ agreement
def fig_agreement(out):
    fig, axes = plt.subplots(1, 3, figsize=(6.9, 2.35))
    for ax, a, letter in zip(axes, AGENTS, ("a", "b", "c")):
        g = df[df.agent == a]
        rw = g.pivot_table(index="task", columns="judge", values="reward", aggfunc="first").dropna()
        vv = g.pivot_table(index="task", columns="judge", values="full_chain_verdict", aggfunc="first").dropna()
        r = rw.kimi.corr(rw.glm)
        agree = (vv.kimi == vv.glm).mean()
        ax.plot([0, 1], [0, 1], ls="--", lw=0.7, color="#c2c6ca", zorder=1)
        ax.scatter(rw.kimi, rw.glm, s=14, color=ACOLOR[a], alpha=0.85, zorder=2, linewidth=0)
        t = (rw.glm - rw.kimi).abs().idxmax()
        ax.annotate(t.split("-")[0], (rw.loc[t, "kimi"], rw.loc[t, "glm"]), xytext=(4, -7),
                    textcoords="offset points", fontsize=6.0, color=MUTED)
        ax.set_xlim(-0.03, 1.05); ax.set_ylim(-0.03, 1.05)
        ax.set_xticks([0, .5, 1]); ax.set_yticks([0, .5, 1])
        ax.set_xlabel("Kimi reward", fontsize=6.6); ax.set_ylabel("GLM reward", fontsize=6.6)
        ax.tick_params(labelsize=6.0)
        ax.set_aspect("equal", adjustable="box")
        clean(ax, "both")
        panel(ax, letter)
        ax.text(0.5, 1.04, ALABEL[a], transform=ax.transAxes, ha="center", va="bottom",
                fontsize=7.2, fontweight="bold")
        ax.text(0.96, 0.04, f"$r$={r:.2f}  agree {agree:.0%}", transform=ax.transAxes,
                va="bottom", ha="right", fontsize=6.4, color=INK)
    fig.subplots_adjust(left=0.075, right=0.99, top=0.85, bottom=0.20, wspace=0.42)
    save(fig, out)


# ------------------------------------------------------------------ heatmap
def fig_heatmap(out):
    tasks = TASKS
    cols = [(j, a) for j in JUDGES for a in AGENTS]
    mat = np.full((len(tasks), len(cols)), np.nan)
    for ti, t in enumerate(tasks):
        for ci, (j, a) in enumerate(cols):
            v = pivot.loc[t, (j, a)] if (j, a) in pivot.columns else np.nan
            mat[ti, ci] = v
    cmap = LinearSegmentedColormap.from_list("g", ["#f5f2ea", "#c7dbd0", "#5f9a86", "#2c6b54"])
    cmap.set_bad("#ece9e1")
    fig, ax = plt.subplots(figsize=(6.9, 7.6))
    im = ax.imshow(np.ma.masked_invalid(mat), aspect="auto", cmap=cmap, vmin=0, vmax=1)
    def col_label(a):
        return "doubao-seed-\nevolving" if a == "doubao" else ALABEL[a]
    ax.set_xticks(range(len(cols)),
                  [f"{col_label(a)}\n{JLABEL[j].split('-')[0]}" for j, a in cols], fontsize=6.0)
    ax.set_yticks(range(len(tasks)), tasks, fontsize=5.8)
    for ti in range(len(tasks)):
        for ci in range(len(cols)):
            v = mat[ti, ci]
            if np.isfinite(v):
                ax.text(ci, ti, f"{v:.2f}", ha="center", va="center", fontsize=5.2,
                        color="white" if v >= 0.78 else "#26332e")
            else:
                ax.text(ci, ti, "–", ha="center", va="center", fontsize=6, color="#a6a196")
    ax.axvline(2.5, color=INK, lw=0.9)
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    cb = fig.colorbar(im, ax=ax, fraction=0.03, pad=0.03)
    cb.set_label("reward", rotation=90, fontsize=6.6); cb.outline.set_visible(False)
    cb.ax.tick_params(labelsize=6.0)
    fig.tight_layout()
    save(fig, out)


# ------------------------------------------------------------------ insights
def fig_insights(out):
    fig, axes = plt.subplots(2, 2, figsize=(6.9, 4.6))

    # a: judge leniency is dimension-specific
    ax = axes[0, 0]
    dims = [("dim_method_validity", "method validity"),
            ("dim_disease_target_evidence", "disease→target"),
            ("dim_scientific_honesty", "honesty"),
            ("dim_drug_target_evidence", "target→drug")]
    gaps = []
    for key, _ in dims:
        p = df.pivot_table(index=["task", "agent"], columns="judge", values=key)
        gaps.append((p["glm"] - p["kimi"]).mean())
    order = np.argsort(gaps)[::-1]
    y = np.arange(len(dims))
    ax.barh(y, [gaps[i] for i in order], height=0.58, color="#6c8fab")
    for i, oi in enumerate(order):
        ax.text(gaps[oi] + 0.012, i, f"+{gaps[oi]:.2f}", va="center", fontsize=6.3)
    ax.set_yticks(y, [dims[i][1] for i in order], fontsize=6.5)
    ax.invert_yaxis(); ax.set_xlim(0, 0.72)
    ax.set_xlabel("GLM-5.3 minus Kimi-K3.1-Pro (0–5 scale)", fontsize=6.4)
    ax.tick_params(axis="x", labelsize=5.9)
    clean(ax, "x"); panel(ax, "a")

    # b: dimension profile by model
    ax = axes[0, 1]
    keys = ["dim_disease_target_evidence", "dim_drug_target_evidence",
            "dim_method_validity", "dim_scientific_honesty"]
    labels = ["disease→\ntarget", "target→\ndrug", "method", "honesty"]
    x = np.arange(len(keys)); w = 0.24
    for i, a in enumerate(AGENTS):
        vals = [df[df.agent == a][k].mean() for k in keys]
        ax.bar(x + (i - 1) * w, vals, w, color=ACOLOR[a], label=ALABEL[a],
               edgecolor="white", linewidth=0.4)
        for xi, v in zip(x + (i - 1) * w, vals):
            ax.text(xi, v + 0.07, f"{v:.1f}", ha="center", va="bottom", fontsize=4.9, color=INK)
    ax.set_xticks(x, labels, fontsize=6.1)
    ax.set_ylim(0, 6.5); ax.set_yticks([0, 1, 2, 3, 4, 5])
    ax.tick_params(axis="y", labelsize=5.9)
    ax.set_ylabel("rubric score (0–5)", fontsize=6.4)
    ax.legend(fontsize=5.0, frameon=False, loc="upper right", handlelength=0.8,
              borderaxespad=0.1, labelspacing=0.2)
    clean(ax, "y"); panel(ax, "b")

    # c: mean gain when hard-gated runs are excluded
    ax = axes[1, 0]
    rows = [(ALABEL[a] + " · " + JLABEL[j].split("-")[0],
             (lambda s: s[(s.gate_answer_lookup == 0) & (s.gate_no_real_computation == 0)].reward.mean()
              - s.reward.mean())(df[(df.agent == a) & (df.judge == j)]),
             JCOLOR[j]) for a in AGENTS for j in JUDGES]
    rows = sorted(rows, key=lambda r: -r[1])
    y = np.arange(len(rows))
    ax.barh(y, [r[1] for r in rows], height=0.58, color=[r[2] for r in rows])
    for i, r in enumerate(rows):
        ax.text(r[1] + 0.004, i, f"+{r[1]:.3f}", va="center", fontsize=5.8)
    ax.set_yticks(y, [r[0] for r in rows], fontsize=5.9)
    ax.invert_yaxis(); ax.set_xlim(0, 0.21)
    ax.set_xlabel("reward gain after excluding gated runs", fontsize=6.4)
    ax.tick_params(axis="x", labelsize=5.9)
    clean(ax, "x"); panel(ax, "c")

    # d: task-group means
    ax = axes[1, 1]
    grp = np.where(df.task.str[:2].astype(int) <= 24, "01–24", "25–33")
    x = np.arange(len(AGENTS)); w = 0.34
    for k, (g, color) in enumerate((("01–24", "#7f8fa0"), ("25–33", "#c98f5a"))):
        vals = [df[(df.agent == a) & (grp == g)].reward.mean() for a in AGENTS]
        ax.bar(x + (k - 0.5) * w, vals, w, color=color, label="tasks " + g,
               edgecolor="white", linewidth=0.4)
        for xi, v in zip(x + (k - 0.5) * w, vals):
            ax.text(xi, v + 0.02, f"{v:.2f}", ha="center", va="bottom", fontsize=5.4, color=INK)
    ax.set_xticks(x, ["doubao-\nseed-evolving", "GLM-5.4", "MiniMax-M4"], fontsize=5.8)
    ax.set_ylim(0, 1.25); ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.tick_params(axis="y", labelsize=5.9)
    ax.set_ylabel("mean reward", fontsize=6.4)
    ax.legend(fontsize=5.4, frameon=False, loc="upper right", handlelength=0.8)
    clean(ax, "y"); panel(ax, "d")

    fig.subplots_adjust(left=0.135, right=0.99, top=0.955, bottom=0.13, wspace=0.48, hspace=0.52)
    save(fig, out)


def main():
    fig_pipeline(ASSETS / "figure-pipeline")
    fig_leaderboard(ASSETS / "figure-leaderboard")
    fig_outcomes(ASSETS / "figure-outcome-mix")
    fig_agreement(ASSETS / "figure-judge-agreement")
    fig_insights(ASSETS / "figure-insights")
    fig_heatmap(ASSETS / "figure-heatmap")


if __name__ == "__main__":
    main()
