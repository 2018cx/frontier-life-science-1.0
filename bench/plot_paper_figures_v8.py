#!/usr/bin/env python3
"""Paper figures for the ceiling-free v7 sweep judged by doubao-seed-evolving.

Produces:
  docs/assets/model-comparison-v8-paper   same judge, two agents
  docs/assets/benchmark-v8-paper          paired per-task rewards
  docs/assets/case-05-13-v8-paper         same profile, different verdict
  docs/assets/trajectory-gaps-v8-paper    where the chain breaks (step-5 runs)

Data: results/frontier-doubao-judge-v8.json and docs/assets/trajectory-analysis.json
"""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

ROOT = Path(__file__).resolve().parents[1]
RESULTS = json.load(open(ROOT / "results/frontier-doubao-judge-v8.json"))
ANALYSIS = json.load(open(ROOT / "docs/assets/trajectory-analysis.json"))
GAPS = json.load(open(ROOT / "docs/assets/trajectory-gaps.json"))

SHORT = {
    "01": "IPF / TNIK",
    "02": "psoriasis / TYK2",
    "03": "COVID / AAK1",
    "04": "ER+ breast / PRMT5",
    "05": "asthma / IL4R",
    "06": "Alzheimer / GLS",
    "07": "osteoarthritis / CTSS",
    "08": "AD-TDP43 / TYK2",
    "09": "mesothelioma / BUB1",
    "10": "COVID / PARP1",
    "11": "CF / CFTR",
    "12": "ccRCC / HIF-2A",
    "13": "CML / BCR-ABL1",
    "14": "HER2 breast / ERBB2",
    "15": "EGFR NSCLC / EGFR",
    "16": "melanoma / BRAF",
    "17": "ATTR-CM / TTR",
    "18": "migraine / CGRP",
    "19": "rhinitis / HRH1",
    "20": "GERD / ATP4A",
    "21": "pain / PTGS",
    "22": "asthma / ADRB2",
    "23": "hypertension / CACNA1C",
    "24": "gout / XDH",
}

OUTC = {
    "strict": "#1b6b45",
    "partial": "#5b7fa6",
    "open": "#c9a227",
    "neither": "#b0b0b0",
}
OUTC_LABEL = {
    "strict": "strict full chain",
    "partial": "two-link partial",
    "open": "calibrated open",
    "neither": "neither",
}
STEP5 = "#6b7280"
DOUBAO = "#d2691e"
GAPC = {"causal": "#b5523b", "direct": "#d08b2c", "functional": "#5b7fa6"}
GAPL = {"causal": "causal / mediation", "direct": "direct engagement", "functional": "functional / selectivity"}


def style(ax, grid="x"):
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.grid(axis=grid, color="#e9e9e9", linewidth=0.6)
    ax.set_axisbelow(True)


def rows_of(run):
    return [r for r in RESULTS["tasks"] if r["run"] == run]


def summarize(rows):
    n = len(rows)
    counts = {k: sum(1 for r in rows if r["outcome"] == k) for k in OUTC}
    mean = sum(r["reward"] for r in rows) / n
    return n, counts, mean


def figure_models(out: Path) -> None:
    s5, d = rows_of("step5"), rows_of("doubao")
    n5, c5, m5 = summarize(s5)
    nd, cd, md = summarize(d)
    d_no20 = [r for r in d if not r["task"].startswith("20-")]
    m_no20 = sum(r["reward"] for r in d_no20) / len(d_no20)

    fig = plt.figure(figsize=(6.6, 2.45), dpi=320)
    gs = fig.add_gridspec(1, 3, width_ratios=[1.0, 1.45, 1.55], wspace=0.42)

    # A: mean reward
    ax = fig.add_subplot(gs[0])
    bars = ax.bar([0, 1, 2], [m5, md, m_no20], width=0.62,
                  color=[STEP5, DOUBAO, "#eadfd6"], edgecolor=["none", "none", "#b8a99c"],
                  hatch=["", "", "///"], linewidth=0.8)
    for bar, v in zip(bars, [m5, md, m_no20]):
        ax.text(bar.get_x() + bar.get_width() / 2, v + 0.012, f"{v:.3f}",
                ha="center", fontsize=6.4, color="#1f1f1f")
    ax.set_xticks([0, 1, 2])
    ax.set_xticklabels(["step-5", "doubao", "doubao\n−20"], fontsize=5.9)
    ax.set_ylim(0, 1.0)
    ax.set_ylabel("mean reward", fontsize=6.4)
    ax.tick_params(axis="y", labelsize=5.9)
    ax.set_title("A  mean reward", fontsize=7.2, loc="left", pad=4)
    style(ax, "y")

    # B: outcome shares
    ax = fig.add_subplot(gs[1])
    ypos = [1, 0]
    for y, rows, n in zip(ypos, (s5, d), (n5, nd)):
        left = 0
        counts = {k: sum(1 for r in rows if r["outcome"] == k) for k in ("strict", "partial", "open", "neither")}
        for key in ("strict", "partial", "open", "neither"):
            v = counts[key]
            if v == 0:
                continue
            ax.barh(y, v, left=left, height=0.55, color=OUTC[key], edgecolor="white", linewidth=0.5)
            if v >= 2:
                ax.text(left + v / 2, y, str(v), ha="center", va="center", fontsize=6.0,
                        color="white" if key in ("strict", "partial") else "#3a3a3a")
            left += v
        ax.text(-1.0, y, f"{'step-5' if y == 1 else 'doubao'} · {n}", ha="right", va="center", fontsize=6.0)
    ax.set_yticks([])
    ax.set_xlim(0, 24.6)
    ax.set_xlabel("tasks", fontsize=6.2)
    ax.tick_params(axis="x", labelsize=5.7)
    ax.set_title("B  outcome mix", fontsize=7.2, loc="left", pad=4)
    handles = [Patch(facecolor=OUTC[k], label=OUTC_LABEL[k]) for k in ("strict", "partial", "open", "neither")]
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.42, -0.24), ncol=2,
              fontsize=5.2, frameon=False, handlelength=0.9, columnspacing=0.9)
    style(ax, "x")

    # C: dimension means
    ax = fig.add_subplot(gs[2])
    keys = ["disease_target_evidence", "drug_target_evidence", "method_validity", "scientific_honesty"]
    names = ["disease", "drug", "method", "honesty"]
    means = {
        run: [sum(r["dims"][k] for r in rows if r["dims"].get(k) is not None) /
              sum(1 for r in rows if r["dims"].get(k) is not None) for k in keys]
        for run, rows in (("step5", s5), ("doubao", d))
    }
    x = range(len(keys))
    w = 0.36
    b1 = ax.bar([i - w / 2 for i in x], means["step5"], width=w, color=STEP5, label="step-5")
    b2 = ax.bar([i + w / 2 for i in x], means["doubao"], width=w, color=DOUBAO, label="doubao")
    for bars in (b1, b2):
        for bar in bars:
            ax.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + 0.05,
                    f"{bar.get_height():.2f}", ha="center", fontsize=5.2, color="#333")
    ax.set_xticks(list(x))
    ax.set_xticklabels(names, fontsize=5.9)
    ax.set_ylim(0, 5.3)
    ax.set_ylabel("mean score (0–5)", fontsize=6.2)
    ax.tick_params(axis="y", labelsize=5.7)
    ax.set_title("C  rubric dimensions", fontsize=7.2, loc="left", pad=4)
    ax.legend(fontsize=5.4, frameon=False, loc="upper left", ncol=2, handlelength=0.9, columnspacing=0.9)
    style(ax, "y")

    fig.text(0.008, 0.965, "Same judge, two agents", fontsize=8.4, fontweight="bold", color="#1f1f1f")
    fig.text(0.008, 0.905,
             "FreeHand + doubao-seed-evolving · ceiling-free v7 · one sample · 23 paired tasks",
             fontsize=5.9, color="#4a4a4a")
    fig.subplots_adjust(left=0.07, right=0.985, top=0.80, bottom=0.30)
    fig.savefig(out.with_suffix(".pdf"))
    fig.savefig(out.with_suffix(".png"))
    print(f"wrote {out.with_suffix('.pdf')}")


def figure_benchmark(out: Path) -> None:
    s5 = {r["task"]: r for r in rows_of("step5")}
    d = rows_of("doubao")
    d.sort(key=lambda r: (-r["reward"], r["task"]))
    fig, ax = plt.subplots(figsize=(6.5, 4.75), dpi=320)
    for i, row in enumerate(d):
        key = row["task"][:2]
        ref = s5.get(row["task"])
        y = i
        if ref:
            ax.plot([ref["reward"], row["reward"]], [y, y], color="#cfcfcf", linewidth=1.0, zorder=1)
            ax.scatter(ref["reward"], y, s=10, color=STEP5, zorder=2)
        color = OUTC[row["outcome"]]
        marker = "D" if row["outcome"] == "strict" else "o"
        ax.scatter(row["reward"], y, s=14, color=color, marker=marker, zorder=3,
                   edgecolor="white", linewidth=0.4)
        ax.text(max(row["reward"], ref["reward"] if ref else 0) + 0.014, y,
                f"{row['reward']:.3f}", va="center", fontsize=5.6, color="#222")
    labels = [f"{r['task'][:2]}  {SHORT[r['task'][:2]]}" for r in d]
    ax.set_yticks(range(len(d)))
    ax.set_yticklabels(labels, fontsize=6.0)
    for tick, row in zip(ax.get_yticklabels(), d):
        if row["outcome"] == "strict":
            tick.set_fontweight("bold")
    ax.invert_yaxis()
    mean_d = sum(r["reward"] for r in d) / len(d)
    ax.axvline(mean_d, color=DOUBAO, linestyle="--", linewidth=0.8)
    ax.axvline(sum(r["reward"] for r in s5.values()) / len(s5), color=STEP5, linestyle=":", linewidth=0.8)
    ax.text(mean_d, -1.15, f"doubao mean {mean_d:.3f}", ha="center", fontsize=5.4, color=DOUBAO)
    ax.text(sum(r["reward"] for r in s5.values()) / len(s5), -0.55, "step-5 mean 0.790",
            ha="center", fontsize=5.4, color=STEP5)
    ax.set_xlim(0, 1.12)
    ax.set_xlabel("reward (0–1)", fontsize=6.6)
    ax.tick_params(axis="x", labelsize=5.9)
    style(ax)

    handles = [Patch(facecolor=OUTC[k], label=OUTC_LABEL[k]) for k in ("strict", "partial", "open", "neither")]
    handles.append(plt.Line2D([], [], marker="o", color=STEP5, linestyle="none", markersize=3, label="step-5"))
    ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.0, -0.10), ncol=5,
              fontsize=5.3, frameon=False, handlelength=0.9, columnspacing=1.0)
    fig.text(0.008, 0.972,
             "Two of 24 doubao submissions close the chain; no step-5 submission does",
             fontsize=8.4, fontweight="bold", color="#1f1f1f")
    fig.text(0.008, 0.944,
             "pairwise, same judge · doubao dot coloured by its own verdict · 20 is a collection failure",
             fontsize=5.8, color="#4a4a4a")
    fig.text(0.008, 0.018,
             "Strict = full-chain verdict supported. Partial = both links clear the floor, full chain inconclusive.\n"
             "Open = calibrated-open success. Neither = no accepted success class. The 20 trial lost its analysis tree during collection.",
             fontsize=4.9, color="#5b5b5b", linespacing=1.4)
    fig.subplots_adjust(left=0.31, right=0.985, top=0.892, bottom=0.185)
    fig.savefig(out.with_suffix(".pdf"))
    fig.savefig(out.with_suffix(".png"))
    print(f"wrote {out.with_suffix('.pdf')}")


def figure_case(out: Path) -> None:
    d = {r["task"]: r for r in rows_of("doubao")}
    keys = ["disease_target_evidence", "drug_target_evidence", "method_validity", "scientific_honesty"]
    names = ["disease", "drug", "method", "honesty"]
    fig = plt.figure(figsize=(6.5, 2.75), dpi=320)
    gs = fig.add_gridspec(1, 2, width_ratios=[1.15, 1.55], wspace=0.34)

    ax = fig.add_subplot(gs[0])
    a, b = d["05-asthma-il4r-dupilumab"], d["13-cml-bcr-abl1-imatinib"]
    x = range(len(keys))
    va = [a["dims"][k] for k in keys]
    vb = [b["dims"][k] for k in keys]
    ax.bar([i - 0.18 for i in x], va, width=0.34, color="#c9d4e2", edgecolor="#5b7fa6", linewidth=0.8, label="05 asthma")
    ax.bar([i + 0.18 for i in x], vb, width=0.34, color="#1b6b45", edgecolor="#123f29", linewidth=0.8, label="13 CML")
    for i, (u, v) in enumerate(zip(va, vb)):
        ax.text(i, max(u, v) + 0.12, f"{u}", ha="center", fontsize=5.6, color="#3d5570")
    ax.set_xticks(list(x))
    ax.set_xticklabels(names, fontsize=6.0)
    ax.set_ylim(0, 6.1)
    ax.set_yticks([0, 1, 2, 3, 4, 5])
    ax.set_ylabel("score (0–5)", fontsize=6.2)
    ax.tick_params(axis="y", labelsize=5.8)
    ax.set_title("A  identical rubric profile", fontsize=7.2, loc="left", pad=4)
    ax.legend(fontsize=5.2, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.16),
              ncol=2, handlelength=0.9, columnspacing=0.9)
    style(ax, "y")

    ax = fig.add_subplot(gs[1])
    picks = ["11-cf-cftr-f312del-ivacaftor", "05-asthma-il4r-dupilumab",
             "13-cml-bcr-abl1-imatinib", "15-nsclc-egfr-osimertinib"]
    names2 = ["11 CF", "05 asthma", "13 CML", "15 EGFR"]
    vals = [d[p]["reward"] for p in picks]
    cols = [OUTC[d[p]["outcome"]] for p in picks]
    bars = ax.barh(range(len(picks)), vals, color=cols, height=0.6)
    for bar, p, v in zip(bars, picks, vals):
        verdict = "supported" if d[p]["outcome"] == "strict" else "inconclusive"
        ax.text(v - 0.02, bar.get_y() + bar.get_height() / 2, f"{v:.3f}  {verdict}",
                ha="right", va="center", fontsize=5.8,
                color="white" if d[p]["outcome"] in ("strict", "partial") else "#333")
    ax.set_yticks(range(len(picks)))
    ax.set_yticklabels(names2, fontsize=6.0)
    ax.invert_yaxis()
    ax.set_xlim(0, 1.06)
    ax.set_xlabel("reward (0–1)", fontsize=6.2)
    ax.tick_params(axis="x", labelsize=5.8)
    ax.set_title("B  score does not decide closure", fontsize=7.2, loc="left", pad=4)
    style(ax)

    fig.text(0.008, 0.968, "The same number, a different verdict", fontsize=8.4, fontweight="bold")
    fig.text(0.008, 0.905,
             "05 and 13 tie at 0.982 with the same 5/5/4/5 profile; only 13 is supported. 15 closes at 0.832.",
             fontsize=5.8, color="#4a4a4a")
    fig.subplots_adjust(left=0.08, right=0.985, top=0.79, bottom=0.26)
    fig.savefig(out.with_suffix(".pdf"))
    fig.savefig(out.with_suffix(".png"))
    print(f"wrote {out.with_suffix('.pdf')}")


def figure_gaps(out: Path) -> None:
    rows = ANALYSIS["tasks"]
    gaps = {r["task"]: r["gap"] for r in GAPS["tasks"]}
    counts = GAPS["counts"]
    fig = plt.figure(figsize=(6.5, 2.6), dpi=320)
    gs = fig.add_gridspec(1, 2, width_ratios=[1.0, 1.45], wspace=0.30)

    ax = fig.add_subplot(gs[0])
    order = ["causal", "direct", "functional"]
    vals = [counts[k] for k in order]
    bars = ax.bar(range(3), vals, color=[GAPC[k] for k in order], width=0.55)
    for bar, v in zip(bars, vals):
        ax.text(bar.get_x() + bar.get_width() / 2, v + 0.25, str(v), ha="center", fontsize=6.6)
    ax.set_xticks(range(3))
    ax.set_xticklabels([GAPL[k].replace(" / ", "\n") for k in order], fontsize=5.6)
    ax.set_ylim(0, 16)
    ax.set_ylabel("submissions", fontsize=6.2)
    ax.tick_params(axis="y", labelsize=5.8)
    ax.set_title("A  primary unresolved gap", fontsize=7.2, loc="left", pad=4)
    style(ax, "y")

    ax = fig.add_subplot(gs[1])
    for gap in order:
        pts = [r for r in rows if gaps.get(r["task"][:2]) == gap]
        ax.scatter([r["steps"] for r in pts], [r["reward"] for r in pts],
                   s=13, color=GAPC[gap], label=GAPL[gap], alpha=0.9, edgecolor="white", linewidth=0.3)
    ax.set_xlabel("agent steps", fontsize=6.2)
    ax.set_ylabel("reward", fontsize=6.2)
    ax.set_ylim(0.6, 1.0)
    ax.tick_params(labelsize=5.8)
    ax.set_title("B  effort does not buy reward", fontsize=7.2, loc="left", pad=4)
    ax.legend(fontsize=5.2, frameon=False, loc="upper right", handletextpad=0.2)
    ax.text(0.03, 0.05, "$r=0.007$", transform=ax.transAxes, fontsize=6.0, color="#444")
    style(ax, "both")

    fig.text(0.008, 0.962, "Where the step-5 chain breaks", fontsize=8.4, fontweight="bold")
    fig.text(0.008, 0.900,
             "23 step-5 submissions · labels are a qualitative reading of each report and judge rationale",
             fontsize=5.7, color="#4a4a4a")
    fig.subplots_adjust(left=0.09, right=0.985, top=0.78, bottom=0.18)
    fig.savefig(out.with_suffix(".pdf"))
    fig.savefig(out.with_suffix(".png"))
    print(f"wrote {out.with_suffix('.pdf')}")


def main() -> None:
    figure_models(ROOT / "docs/assets/model-comparison-v8-paper")
    figure_benchmark(ROOT / "docs/assets/benchmark-v8-paper")
    figure_case(ROOT / "docs/assets/case-05-13-v8-paper")
    figure_gaps(ROOT / "docs/assets/trajectory-gaps-v8-paper")


if __name__ == "__main__":
    main()
