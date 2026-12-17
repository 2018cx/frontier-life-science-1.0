#!/usr/bin/env python3
"""Final paper figures for the unified seven-configuration, DeepSeek-judge evaluation.

Main data: results/deepseek-judge/scores.csv (7 configurations x 33 tasks = 231 scores,
one FreeHand judge: DeepSeek-V4.1-Flash-1214 under the official verify.run path).
The three-model two-judge Kimi/GLM subset in results/model-comparison/ is used
only for the judge-dependence agreement figure.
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
DATA = ROOT / "results" / "deepseek-judge" / "scores.csv"
DATA_OLD = ROOT / "results" / "model-comparison" / "scores.csv"
ASSETS = ROOT / "docs" / "assets"

AGENTS = ["gpt-6.2-sol", "minimax-m4", "doubao", "gpt-6.3-astra",
          "gpt-6.3-astra-xhigh", "deepseek-v4.1-flash-1214", "glm-5.4"]
ALABEL = {
    "minimax-m4": "MiniMax-M4",
    "doubao": "doubao-seed-evolving",
    "gpt-6.2-sol": "gpt-6.2-sol",
    "gpt-6.3-astra-xhigh": "gpt-6.3-astra-xhigh",
    "deepseek-v4.1-flash-1214": "DeepSeek-V4.1-Flash-1214",
    "gpt-6.3-astra": "gpt-6.3-astra",
    "glm-5.4": "GLM-5.4",
}
HEAT_LABEL = {
    "minimax-m4": "MiniMax-M4",
    "doubao": "doubao-seed-\nevolving",
    "gpt-6.2-sol": "gpt-6.2-sol",
    "gpt-6.3-astra-xhigh": "gpt-6.3-astra-\nxhigh",
    "deepseek-v4.1-flash-1214": "DeepSeek-V4.1-\nFlash-1214",
    "gpt-6.3-astra": "gpt-6.3-astra",
    "glm-5.4": "GLM-5.4",
}
ACOLOR = {
    "minimax-m4": "#4e9a7a",
    "doubao": "#2f7ea8",
    "gpt-6.2-sol": "#7d6aa8",
    "gpt-6.3-astra-xhigh": "#a85b7f",
    "deepseek-v4.1-flash-1214": "#c9783a",
    "gpt-6.3-astra": "#b08b4f",
    "glm-5.4": "#8a8f98",
}
OLD_AGENTS = ["doubao", "glm-5.4", "minimax-m4"]
JUDGES = ["kimi", "glm"]
JLABEL = {"kimi": "Kimi-K3.1-Pro", "glm": "GLM-5.3"}
JCOLOR = {"kimi": "#2f7ea8", "glm": "#c9783a"}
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
df_old = pd.read_csv(DATA_OLD)
df_old = df_old[df_old.agent.isin(OLD_AGENTS)].copy()


def add_outcome(frame):
    def one(r):
        if r.strict == 1:
            return "strict"
        if r.positive_success == 1:
            return "partial"
        if r.calibrated_open_success == 1:
            return "open"
        return "neither"
    frame = frame.copy()
    frame["outcome"] = frame.apply(one, axis=1)
    return frame


df = add_outcome(df)
df_old = add_outcome(df_old)
pivot = df.pivot_table(index="task", columns="agent", values="reward", aggfunc="first")
TASKS = sorted(df.task.unique())
ORDER = sorted(AGENTS, key=lambda a: (-int(df[df.agent == a].strict.sum()), -pivot[a].mean()))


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


# ------------------------------------------------------------------ final leaderboard
def fig_leaderboard(out):
    fig, ax = plt.subplots(figsize=(6.9, 3.05))
    y = np.arange(len(ORDER))
    strict = [int(df[df.agent == a].strict.sum()) for a in ORDER]
    vals = [pivot[a].mean() for a in ORDER]
    ax.barh(y, strict, height=0.62, color=[ACOLOR[a] for a in ORDER],
            edgecolor="white", linewidth=0.6, zorder=2)
    for i, (a, v, s) in enumerate(zip(ORDER, vals, strict)):
        ax.text(s + 0.18, i, f"{s}/33", va="center", ha="left",
                fontsize=7.0, color=INK, fontweight="bold")
        ax.text(11.3, i, f"mean {v:.3f}", va="center", ha="left",
                fontsize=6.4, color=MUTED)
    ax.set_yticks(y, [f"#{i + 1}  {ALABEL[a]}" for i, a in enumerate(ORDER)], fontsize=7.4)
    ax.set_ylim(len(ORDER) - 0.45, -0.55)
    ax.set_xlim(0, 14.0)
    ax.set_xticks([0, 2, 4, 6, 8, 10])
    ax.set_xticklabels(["0", "2", "4", "6", "8", "10"], fontsize=6.3)
    ax.set_xlabel("strict full-chain closures (/33) on all 33 tasks (DeepSeek-V4.1-Flash-1214 judge)", fontsize=6.7)
    ax.tick_params(axis="y", length=0)
    clean(ax, "x")
    fig.subplots_adjust(left=0.305, right=0.985, top=0.96, bottom=0.22)
    save(fig, out)


# ------------------------------------------------------------------ outcome mix
def fig_outcomes(out):
    fig, ax = plt.subplots(figsize=(6.8, 2.95))
    for i, a in enumerate(ORDER):
        g = df[df.agent == a]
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
    ax.set_yticks(range(len(ORDER)), [ALABEL[a] for a in ORDER], fontsize=6.8)
    ax.invert_yaxis(); ax.set_xlim(0, 33.6)
    ax.set_xlabel("rollouts", fontsize=7.2); ax.tick_params(axis="x", labelsize=6.4)
    clean(ax, "x")
    handles = [Patch(facecolor=OUT[k], label=OUT_LABEL[k]) for k in ("strict", "partial", "open", "neither")]
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=4,
              frameon=False, fontsize=6.6, handlelength=0.9)
    fig.subplots_adjust(left=0.235, right=0.985, top=0.96, bottom=0.26)
    save(fig, out)


# ------------------------------------------------------------------ agreement (3-model judge subset)
def fig_agreement(out):
    fig, axes = plt.subplots(1, 3, figsize=(6.9, 2.35))
    for ax, a, letter in zip(axes, OLD_AGENTS, ("a", "b", "c")):
        g = df_old[df_old.agent == a]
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


# ------------------------------------------------------------------ insights (7-configuration DeepSeek)
def fig_insights(out):
    fig, axes = plt.subplots(2, 2, figsize=(7.2, 4.8))

    # a: overall rubric profile
    ax = axes[0, 0]
    dims = [("dim_disease_target_evidence", "disease→target", df.dim_disease_target_evidence.mean()),
            ("dim_drug_target_evidence", "target→drug", df.dim_drug_target_evidence.mean()),
            ("dim_method_validity", "method", df.dim_method_validity.mean()),
            ("dim_scientific_honesty", "honesty", df.dim_scientific_honesty.mean())]
    vals = [d[2] for d in dims]
    ax.bar(range(4), vals, color=["#6c8fab", "#8fb0c4", "#a9c6dc", "#2c7a5a"], width=0.62)
    for i, v in enumerate(vals):
        ax.text(i, v + 0.06, f"{v:.2f}", ha="center", va="bottom", fontsize=6.2)
    ax.set_xticks(range(4), [d[1] for d in dims], fontsize=6.3)
    ax.set_ylim(0, 5.8); ax.set_yticks([0, 1, 2, 3, 4, 5])
    ax.set_ylabel("mean rubric score (0–5)", fontsize=6.4)
    ax.text(3, 5.35, f"{int((df.dim_scientific_honesty == 5).sum())}/{len(df)} = 5",
            ha="center", va="bottom", fontsize=5.8, color=INK)
    clean(ax, "y"); panel(ax, "a")

    # b: mean reward vs strict closures
    ax = axes[0, 1]
    short = {"minimax-m4": "MiniMax", "doubao": "doubao", "gpt-6.2-sol": "gpt-6.2-sol",
             "gpt-6.3-astra-xhigh": "astra-xhigh",
             "deepseek-v4.1-flash-1214": "DeepSeek", "gpt-6.3-astra": "gpt-6.3-astra",
             "glm-5.4": "GLM-5.4"}
    offsets = {"minimax-m4": (5, 2), "doubao": (-30, -11), "gpt-6.2-sol": (4, 3),
               "gpt-6.3-astra-xhigh": (5, -4),
               "deepseek-v4.1-flash-1214": (-44, -1), "gpt-6.3-astra": (4, 3), "glm-5.4": (4, 3)}
    for a in AGENTS:
        m = pivot[a].mean(); s = int(df[df.agent == a].strict.sum())
        ax.scatter(m, s, s=38, color=ACOLOR[a], zorder=3, edgecolor="white", linewidth=0.6)
        ax.annotate(short[a], (m, s), xytext=offsets[a], textcoords="offset points",
                    fontsize=5.6, color=INK)
    ax.set_xlim(0.50, 0.88); ax.set_ylim(-0.4, 10.2)
    ax.set_xlabel("mean Reward", fontsize=6.4); ax.set_ylabel("strict closures (/33)", fontsize=6.4)
    ax.tick_params(labelsize=5.8)
    clean(ax, "both"); panel(ax, "b")

    # c: gain after excluding gated runs
    ax = axes[1, 0]
    gains = []
    for a in AGENTS:
        s = df[df.agent == a]
        ng = s[(s.gate_answer_lookup == 0) & (s.gate_no_real_computation == 0)]
        gains.append((ALABEL[a], ng.reward.mean() - s.reward.mean(), ACOLOR[a]))
    gains = sorted(gains, key=lambda x: -x[1])
    y = np.arange(len(gains))
    ax.barh(y, [g[1] for g in gains], height=0.58, color=[g[2] for g in gains])
    for i, g in enumerate(gains):
        ax.text(g[1] + 0.0015, i, f"+{g[1]:.3f}", va="center", fontsize=5.8)
    ax.set_yticks(y, [g[0] for g in gains], fontsize=5.8)
    ax.invert_yaxis(); ax.set_xlim(0, 0.095)
    ax.set_xlabel("reward gain after excluding gated runs", fontsize=6.2)
    ax.tick_params(axis="x", labelsize=5.8)
    clean(ax, "x"); panel(ax, "c")

    # d: task-group means
    ax = axes[1, 1]
    grp = np.where(df.task.str[:2].astype(int) <= 24, "01–24", "25–33")
    x = np.arange(len(AGENTS)); w = 0.34
    labels = ["gpt-6.2", "MiniMax", "doubao", "gpt-6.3", "xhigh", "DeepSeek", "GLM-5.4"]
    for k, (g, color) in enumerate((("01–24", "#7f8fa0"), ("25–33", "#c98f5a"))):
        vals = [df[(df.agent == a) & (grp == g)].reward.mean() for a in AGENTS]
        ax.bar(x + (k - 0.5) * w, vals, w, color=color, label="tasks " + g,
               edgecolor="white", linewidth=0.4)
    ax.set_xticks(x); ax.set_xticklabels(labels, fontsize=5.0, rotation=22, ha="right")
    ax.set_ylim(0, 1.18); ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.tick_params(axis="y", labelsize=5.8)
    ax.set_ylabel("mean reward", fontsize=6.2)
    ax.legend(fontsize=5.2, frameon=False, loc="upper right", handlelength=0.8)
    clean(ax, "y"); panel(ax, "d")

    fig.subplots_adjust(left=0.12, right=0.99, top=0.955, bottom=0.17, wspace=0.46, hspace=0.52)
    save(fig, out)


# ------------------------------------------------------------------ heatmap (7 configurations)
def fig_heatmap(out):
    tasks = TASKS
    cols = ORDER
    mat = np.full((len(tasks), len(cols)), np.nan)
    for ti, t in enumerate(tasks):
        for ci, a in enumerate(cols):
            mat[ti, ci] = pivot.loc[t, a] if a in pivot.columns else np.nan
    cmap = LinearSegmentedColormap.from_list("g", ["#f5f2ea", "#c7dbd0", "#5f9a86", "#2c6b54"])
    cmap.set_bad("#ece9e1")
    fig, ax = plt.subplots(figsize=(7.3, 7.6))
    im = ax.imshow(np.ma.masked_invalid(mat), aspect="auto", cmap=cmap, vmin=0, vmax=1)
    ax.set_xticks(range(len(cols)), [HEAT_LABEL[a] for a in cols], fontsize=6.0)
    ax.set_yticks(range(len(tasks)), tasks, fontsize=5.8)
    for ti in range(len(tasks)):
        for ci in range(len(cols)):
            v = mat[ti, ci]
            if np.isfinite(v):
                ax.text(ci, ti, f"{v:.2f}", ha="center", va="center", fontsize=5.2,
                        color="white" if v >= 0.78 else "#26332e")
            else:
                ax.text(ci, ti, "–", ha="center", va="center", fontsize=6, color="#a6a196")
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    cb = fig.colorbar(im, ax=ax, fraction=0.03, pad=0.03)
    cb.set_label("reward", rotation=90, fontsize=6.6); cb.outline.set_visible(False)
    cb.ax.tick_params(labelsize=6.0)
    fig.tight_layout()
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
