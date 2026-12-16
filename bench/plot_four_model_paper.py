#!/usr/bin/env python3
"""Create the vector version of the four-model shared-task mean figure for paper.tex."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "docs" / "assets" / "four-model-shared-means.pdf"
AGENTS = ["step5", "doubao", "glm-5.4", "minimax-m4"]
LABEL = {"step5": "Step-5", "doubao": "Doubao", "glm-5.4": "GLM-5.4", "minimax-m4": "MiniMax-M4"}
K = {"step5": .76409, "doubao": .79878, "glm-5.4": .65887, "minimax-m4": .84496}
G = {"step5": .82426, "doubao": .87670, "glm-5.4": .72887, "minimax-m4": .86774}
order = sorted(AGENTS, key=lambda a: K[a])
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "text.color": "#14171e",
                     "axes.labelcolor": "#3a4256", "xtick.color": "#5f635c", "ytick.color": "#3a4256"})
fig, ax = plt.subplots(figsize=(7.1, 3.15))
y = np.arange(len(order))
for i, a in enumerate(order):
    ax.plot([K[a], G[a]], [i, i], color="#d8d3c7", lw=2.4, zorder=1)
    ax.scatter(K[a], i + .085, s=58, color="#2f6f5e", zorder=3, edgecolor="white", linewidth=.8)
    ax.scatter(G[a], i - .085, s=58, color="#c97b3f", zorder=3, edgecolor="white", linewidth=.8)
    ax.text(K[a], i + .19, f"{K[a]:.3f}", ha="center", va="bottom", fontsize=7.6, color="#2f6f5e", fontweight="bold")
    ax.text(G[a], i - .19, f"{G[a]:.3f}", ha="center", va="top", fontsize=7.6, color="#c97b3f", fontweight="bold")
ax.set_yticks(y, [LABEL[a] for a in order], fontsize=9)
ax.set_ylim(-.55, len(order) - .35)
ax.set_xlim(.62, .90)
ax.set_xlabel("mean Reward v7, 23 shared tasks")
ax.grid(axis="x", color="#eeeae1", lw=.7)
ax.set_axisbelow(True)
for spine in ["top", "right", "left"]:
    ax.spines[spine].set_visible(False)
ax.spines["bottom"].set_color("#d9d5ca")
ax.tick_params(axis="y", length=0)
handles = [plt.Line2D([0], [0], marker="o", color="none", markerfacecolor=c, markersize=7, label=l)
           for c, l in [("#2f6f5e", "Kimi-K3.1-Pro"), ("#c97b3f", "GLM-5.3")]]
ax.legend(handles=handles, loc="lower right", frameon=False, ncol=2, fontsize=7.5)
fig.tight_layout(pad=.5)
fig.savefig(OUT, bbox_inches="tight")
print(OUT)
