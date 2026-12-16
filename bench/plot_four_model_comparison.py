#!/usr/bin/env python3
"""Plot the four-agent / two-judge Reward v7 comparison from PR #11.

Reads results/rejudge-kimi-glm-v7/scores.csv (244 validated scores) and
writes standalone figures plus a small summary. The published paper
figures are intentionally not touched.
"""
from __future__ import annotations

import base64
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "results" / "rejudge-kimi-glm-v7" / "scores.csv"
OUT = ROOT / "results" / "model-comparison-2026-12-16"
FIG = OUT / "figures"
FIG.mkdir(parents=True, exist_ok=True)

AGENTS = ["step5", "doubao", "glm-5.4", "minimax-m4"]
ALABEL = {"step5": "Step-5", "doubao": "Doubao", "glm-5.4": "GLM-5.4", "minimax-m4": "MiniMax-M4"}
JUDGES = ["kimi", "glm"]
JLABEL = {"kimi": "Kimi-K3.1-Pro", "glm": "GLM-5.3"}
JCOLOR = {"kimi": "#2f6f5e", "glm": "#c97b3f"}
ACOLOR = {"step5": "#777b74", "doubao": "#2f6f5e", "glm-5.4": "#c97b3f", "minimax-m4": "#3b82f6"}
OCATS = ["strict", "partial", "open", "neither"]
OLABEL = {"strict": "strict", "partial": "partial", "open": "calibrated open", "neither": "neither"}
OCOLOR = {"strict": "#2f6f5e", "partial": "#86b3a0", "open": "#dfb45f", "neither": "#c7c3b8"}

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "axes.titlesize": 15,
    "axes.titleweight": "semibold",
    "axes.labelcolor": "#3a4256",
    "text.color": "#14171e",
    "xtick.color": "#5f635c",
    "ytick.color": "#3a4256",
    "axes.edgecolor": "#d9d5ca",
    "figure.facecolor": "white",
    "axes.facecolor": "white",
})

df = pd.read_csv(DATA)
def outcome(r):
    if r.strict == 1:
        return "strict"
    if r.positive_success == 1:
        return "partial"
    if r.calibrated_open_success == 1:
        return "open"
    return "neither"
df["outcome"] = df.apply(outcome, axis=1)

pivot = df.pivot_table(index="task", columns=["judge", "agent"], values="reward", aggfunc="first")
shared_mask = pd.Series(True, index=pivot.index)
for j in JUDGES:
    for a in AGENTS:
        shared_mask &= pivot[(j, a)].notna()
shared_tasks = pivot.index[shared_mask].tolist()
assert len(shared_tasks) == 23, len(shared_tasks)

means = {"shared": {}, "all": {}}
for scope, tasks in [("shared", shared_tasks), ("all", pivot.index.tolist())]:
    for j in JUDGES:
        for a in AGENTS:
            vals = pivot.loc[tasks, (j, a)].dropna() if scope == "shared" else df[(df.judge == j) & (df.agent == a)].reward
            means[scope].setdefault(j, {})[a] = {"n": int(len(vals)), "mean": round(float(vals.mean()), 5)}

# ---------- Figure 1: shared-task means, dumbbell ----------
order = sorted(AGENTS, key=lambda a: means["shared"]["kimi"][a]["mean"])
fig, ax = plt.subplots(figsize=(10.5, 4.9))
y = np.arange(len(order))
for i, a in enumerate(order):
    k = means["shared"]["kimi"][a]["mean"]
    g = means["shared"]["glm"][a]["mean"]
    ax.plot([k, g], [i, i], color="#d8d3c7", lw=3, zorder=1)
    ax.scatter(k, i + 0.10, s=105, color=JCOLOR["kimi"], zorder=3, edgecolor="white", linewidth=1.2)
    ax.scatter(g, i - 0.10, s=105, color=JCOLOR["glm"], zorder=3, edgecolor="white", linewidth=1.2)
    ax.text(k, i + 0.27, f"{k:.3f}", ha="center", va="bottom", fontsize=9, color=JCOLOR["kimi"], fontweight="bold")
    ax.text(g, i - 0.27, f"{g:.3f}", ha="center", va="top", fontsize=9, color=JCOLOR["glm"], fontweight="bold")
ax.set_yticks(y, [ALABEL[a] for a in order], fontsize=11)
ax.set_ylim(-0.65, len(order) - 0.35)
ax.set_xlim(0.60, 0.92)
ax.set_xlabel("mean Reward v7 over the 23 shared tasks (axis starts at 0.60)")
ax.set_title("Doubao and MiniMax-M4 cluster at the top; GLM-5.4 trails both judges", loc="left", pad=16)
ax.grid(axis="x", color="#eeeae1", lw=0.8)
ax.set_axisbelow(True)
for spine in ["top", "right", "left"]:
    ax.spines[spine].set_visible(False)
handles = [plt.Line2D([0], [0], marker="o", color="none", markerfacecolor=JCOLOR[j], markersize=9, label=JLABEL[j]) for j in JUDGES]
ax.legend(handles=handles, loc="lower right", frameon=False, ncol=2, fontsize=9)
fig.text(0.01, 0.01, "Shared = tasks 01-24 except 07, with all eight model/judge scores. Error bars not shown: one sample per task.", fontsize=8, color="#7c7a72")
fig.tight_layout(rect=[0, 0.045, 1, 1])
fig.savefig(FIG / "01-shared-task-means.png", dpi=190, bbox_inches="tight")
plt.close(fig)

# ---------- Figure 2: task x model heatmap for both judges ----------
tasks = sorted(df.task.unique())
cols = [(j, a) for j in JUDGES for a in AGENTS]
mat = np.full((len(tasks), len(cols)), np.nan)
for ti, t in enumerate(tasks):
    for ci, (j, a) in enumerate(cols):
        sub = df[(df.task == t) & (df.judge == j) & (df.agent == a)]
        if len(sub):
            mat[ti, ci] = sub.reward.iloc[0]
cmap = LinearSegmentedColormap.from_list("paper_green", ["#f6f2e8", "#c9dcd2", "#6da18d", "#2f6f5e"])
cmap.set_bad("#ece9e2")
fig, ax = plt.subplots(figsize=(12.8, 15.8))
im = ax.imshow(np.ma.masked_invalid(mat), aspect="auto", cmap=cmap, vmin=0, vmax=1)
ax.set_xticks(np.arange(len(cols)), [f"{ALABEL[a]}\n{JLABEL[j].split('-')[0]}" for j, a in cols], fontsize=8.5)
ax.set_yticks(np.arange(len(tasks)), tasks, fontsize=7.2)
for ti in range(len(tasks)):
    for ci in range(len(cols)):
        v = mat[ti, ci]
        if np.isfinite(v):
            color = "white" if v >= 0.78 else "#26332e"
            ax.text(ci, ti, f"{v:.2f}", ha="center", va="center", fontsize=6.1, color=color)
        else:
            ax.text(ci, ti, "—", ha="center", va="center", fontsize=8, color="#a6a196")
ax.axhline(23.5, color="#14171e", lw=1.2)
ax.axvline(3.5, color="#14171e", lw=1.2)
ax.set_title("Per-task Reward v7 across agents and judges", loc="left", pad=36)
ax.text(0, 1.012, "Columns grouped by judge: Kimi-K3.1-Pro (left four), GLM-5.3 (right four). Blank = no rollout. Horizontal rule separates tasks 01-24 from extension 25-33.",
        transform=ax.transAxes, fontsize=8.5, color="#6f6d65", va="bottom")
for spine in ax.spines.values():
    spine.set_visible(False)
ax.tick_params(length=0)
cb = fig.colorbar(im, ax=ax, fraction=0.022, pad=0.025)
cb.set_label("reward", rotation=90)
cb.outline.set_visible(False)
fig.tight_layout()
fig.savefig(FIG / "02-task-reward-heatmap.png", dpi=180, bbox_inches="tight")
plt.close(fig)

# ---------- Figure 3: outcome composition ----------
fig, ax = plt.subplots(figsize=(10.8, 6.3))
ylabels, ykeys = [], []
for j in JUDGES:
    for a in AGENTS:
        ykeys.append((j, a))
        ylabels.append(f"{JLABEL[j].split('-')[0]}  ·  {ALABEL[a]}")
for i, (j, a) in enumerate(ykeys):
    g = df[(df.judge == j) & (df.agent == a)]
    left = 0
    for oc in OCATS:
        n = int((g.outcome == oc).sum())
        if n:
            ax.barh(i, n, left=left, color=OCOLOR[oc], height=0.62, edgecolor="white", linewidth=0.8)
            if n >= 2:
                ax.text(left + n / 2, i, str(n), ha="center", va="center", fontsize=8,
                        color="white" if oc in ("strict", "partial") else "#2b2e2a")
            left += n
ax.set_yticks(np.arange(len(ykeys)), ylabels, fontsize=9.5)
ax.invert_yaxis()
ax.set_xlim(0, 34)
ax.set_xlabel("number of runs (all available tasks; Step-5 n=23, others n=33)")
ax.set_title("Outcome mix: MiniMax-M4 has no neither case under GLM; GLM-5.4 has the most neither/open", loc="left", pad=16)
ax.grid(axis="x", color="#eeeae1", lw=0.8)
ax.set_axisbelow(True)
for spine in ["top", "right", "left"]:
    ax.spines[spine].set_visible(False)
handles = [plt.Rectangle((0, 0), 1, 1, color=OCOLOR[o], label=OLABEL[o]) for o in OCATS]
ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=4, frameon=False, fontsize=9)
fig.tight_layout(rect=[0, 0.04, 1, 1])
fig.savefig(FIG / "03-outcome-mix.png", dpi=190, bbox_inches="tight")
plt.close(fig)

# ---------- Figure 4: judge agreement ----------
fig, axes = plt.subplots(2, 2, figsize=(11.2, 10.2))
stats = {}
for ax, a in zip(axes.ravel(), AGENTS):
    g = df[df.agent == a]
    rw = g.pivot_table(index="task", columns="judge", values="reward", aggfunc="first").dropna()
    vv = g.pivot_table(index="task", columns="judge", values="full_chain_verdict", aggfunc="first").dropna()
    n = len(rw)
    pearson = float(rw.kimi.corr(rw.glm))
    agree = float((vv.kimi == vv.glm).mean())
    stats[a] = {"n": n, "pearson": round(pearson, 4), "verdict_agreement": round(agree, 4),
                "verdict_agree_n": int((vv.kimi == vv.glm).sum())}
    ax.plot([0, 1], [0, 1], ls="--", lw=1, color="#b8b3a7", zorder=1)
    ax.scatter(rw.kimi, rw.glm, s=48, color=ACOLOR[a], alpha=0.78, edgecolor="white", linewidth=0.6, zorder=2)
    if n:
        diff = (rw.glm - rw.kimi).abs()
        t = diff.idxmax()
        ax.annotate(t.split("-")[0], (rw.loc[t, "kimi"], rw.loc[t, "glm"]),
                    xytext=(5, 5), textcoords="offset points", fontsize=8, color="#555a52")
    ax.set_xlim(-0.03, 1.06)
    ax.set_ylim(-0.03, 1.06)
    ax.set_xticks([0, .25, .5, .75, 1])
    ax.set_yticks([0, .25, .5, .75, 1])
    ax.set_title(ALABEL[a], loc="left", fontsize=13, color=ACOLOR[a])
    ax.text(0.97, 0.04, f"r = {pearson:.3f}\nverdict agree {agree:.0%} ({int((vv.kimi == vv.glm).sum())}/{len(vv)})",
            transform=ax.transAxes, va="bottom", ha="right", fontsize=9, color="#3a4256",
            bbox=dict(boxstyle="round,pad=0.35", fc="#f7f5f0", ec="none"))
    ax.set_xlabel("Kimi reward")
    ax.set_ylabel("GLM reward")
    ax.grid(color="#f0ede5", lw=0.7)
    ax.set_aspect("equal", adjustable="box")
fig.suptitle("Judge agreement: exact rewards can diverge while full-chain labels mostly agree", x=0.06, ha="left", fontsize=16, fontweight="semibold")
fig.text(0.06, 0.935, "Each point is one task; labelled points mark the largest absolute reward gap for that agent.", fontsize=9, color="#7c7a72")
fig.tight_layout(rect=[0, 0.02, 1, 0.92], h_pad=2.2, w_pad=2.0)
fig.savefig(FIG / "04-judge-agreement.png", dpi=190, bbox_inches="tight")
plt.close(fig)

# ---------- summary JSON ----------
outcomes = {}
for j in JUDGES:
    for a in AGENTS:
        g = df[(df.judge == j) & (df.agent == a)]
        outcomes[f"{j}:{a}"] = {k: int((g.outcome == k).sum()) for k in OCATS}
summary = {
    "source": "results/rejudge-kimi-glm-v7/scores.csv",
    "n_scores": int(len(df)),
    "shared_tasks": shared_tasks,
    "means": means,
    "outcomes": outcomes,
    "agreement": stats,
    "protocol": "Independent read-only FreeHand-0.1.5 viewer re-score by Kimi-K3.1-Pro and GLM-5.3; no submitted code executed; not the sealed verifier-container protocol.",
}
(OUT / "summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=1) + "\n")

# ---------- self-contained HTML report ----------
def img64(name: str) -> str:
    return base64.b64encode((FIG / name).read_bytes()).decode("ascii")

rows_html = []
for a in AGENTS:
    cells = [f"<strong>{ALABEL[a]}</strong>"]
    for scope in ["shared", "all"]:
        for j in JUDGES:
            m = means[scope][j][a]
            cells.append(f"{m['mean']:.3f}<span class='n'>n={m['n']}</span>")
    rows_html.append("<tr>" + "".join(f"<td>{c}</td>" for c in cells) + "</tr>")

html = """<!doctype html>
<html lang="zh-CN"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>四个模型 × 两个 Judge · Reward v7 对比</title>
<link href="https://fonts.googleapis.com/css2?family=DM+Serif+Display&family=Outfit:wght@400;500;600;700&family=JetBrains+Mono:wght@400;500&display=swap" rel="stylesheet">
<style>
:root{--bg:#f7f5f0;--card:#fff;--ink:#14171e;--body:#3a4256;--muted:#7c7a72;--line:#e9e3d6;--green:#2f6f5e;--orange:#c97b3f;--soft:rgba(47,111,94,.07)}
*{box-sizing:border-box}body{margin:0;background:var(--bg);color:var(--body);font-family:'Outfit',sans-serif;font-size:15px;line-height:1.6}
.wrap{max-width:1120px;margin:0 auto;padding:44px 28px 64px}
header{margin-bottom:34px}.eyebrow{font-family:'JetBrains Mono',monospace;font-size:11px;letter-spacing:.12em;text-transform:uppercase;color:var(--green);margin-bottom:10px}
h1{font-family:'DM Serif Display',serif;font-weight:400;font-size:40px;line-height:1.12;letter-spacing:-.01em;color:var(--ink);margin:0 0 12px}
.sub{color:var(--muted);font-size:15px;margin:0}.verdict{margin:26px 0 0;padding:20px 22px;background:var(--soft);border:1px solid #d8e4dd;border-radius:16px}
.verdict strong{color:var(--ink)}.verdict p{margin:6px 0 0}.warn{margin-top:14px;padding:14px 18px;border:1px solid #eadfc9;background:#fffaf0;border-radius:12px;font-size:13.5px;color:#665b47}
nav{display:flex;gap:18px;flex-wrap:wrap;margin:26px 0 0;font-size:13px}nav a{color:var(--green);text-decoration:none}nav a:hover{text-decoration:underline}
section{margin-top:48px}h2{font-size:24px;line-height:1.25;color:var(--ink);margin:0 0 8px;letter-spacing:-.015em}h3{font-size:16px;color:var(--ink);margin:22px 0 8px}
.lede{color:var(--muted);margin:0 0 18px;max-width:850px}.card{background:var(--card);border:1px solid var(--line);border-radius:18px;padding:20px;box-shadow:0 2px 8px rgba(0,0,0,.035)}
figure{margin:0}figure img{display:block;width:100%;height:auto;border-radius:10px}figcaption{font-size:12.5px;color:var(--muted);margin-top:10px}
.tablewrap{overflow-x:auto;margin-top:16px}table{border-collapse:collapse;width:100%;font-size:13.5px;min-width:760px}th,td{padding:10px 12px;border-bottom:1px solid var(--line);text-align:right;white-space:nowrap}th:first-child,td:first-child{text-align:left}thead th{font-size:12px;color:var(--muted);font-weight:600;background:#fbfaf6}tbody tr:hover{background:#fbfaf6}.n{display:block;font-family:'JetBrains Mono',monospace;font-size:10px;color:#9a968c}
.grid2{display:grid;grid-template-columns:1fr 1fr;gap:18px}.stat{padding:18px 20px;background:var(--card);border:1px solid var(--line);border-radius:16px}.stat .k{font-size:12px;color:var(--muted);text-transform:uppercase;letter-spacing:.06em}.stat .v{font-family:'DM Serif Display',serif;font-size:30px;color:var(--ink);margin:4px 0}.stat p{margin:0;font-size:13px;color:var(--muted)}
code{font-family:'JetBrains Mono',monospace;font-size:.9em;background:#eeeae1;padding:1px 5px;border-radius:4px}a{color:var(--green)}footer{margin-top:52px;padding-top:18px;border-top:1px solid var(--line);font-size:12.5px;color:var(--muted)}
@media(max-width:760px){.wrap{padding:30px 16px 44px}h1{font-size:31px}.grid2{grid-template-columns:1fr}section{margin-top:38px}.card{padding:12px}}
</style></head><body><main class="wrap">
<header><div class="eyebrow">Frontier Life Science · Reward v7 · 2026-12-16</div>
<h1>四个模型，两种独立 Judge</h1>
<p class="sub">Step-5、Doubao Seed Evolving、GLM-5.4、MiniMax-M4 · 244 个评分 · 单次采样</p>
<div class="verdict"><strong>共同任务上，Doubao 与 MiniMax-M4 处于第一梯队；GLM-5.4 在两位 judge 下都最低。</strong>
<p>23 个共同任务：Kimi 给 MiniMax-M4 最高（0.845），GLM 给 Doubao 最高（0.877）；GLM-5.4 分别为 0.659 / 0.729。Judge 的宽严差异和个别硬门事件足以改变前两名顺序，不宜把一次均值当成稳定排名。</p></div>
<div class="warn"><strong>口径警告：</strong>这不是官方密封 verifier 容器跑分。Kimi-K3.1-Pro 与 GLM-5.3 使用只读 viewer 复评，未执行提交代码；它与官方 Doubao-seed-evolving judge 的分数不能直接混在同一张排行榜里。所有数字均为 1 sample，未测量 judge 采样方差。</div>
<nav><a href="#means">均值与分母</a><a href="#tasks">逐题热图</a><a href="#outcomes">结局构成</a><a href="#agreement">Judge 一致性</a><a href="#method">数据与复算</a></nav>
</header>
<section id="means"><h2>先统一分母，再谈排名</h2><p class="lede">Step-5 只有 23 个 run（缺任务 07）；其余三家各 33 个。shared 列只使用 23 题、八个模型/judge 组合都有分数的任务；all 列使用各自全部可用 run，包含超时、缺报告与打包异常。</p>
<div class="card"><figure><img src="data:image/png;base64,__IMG1__" alt="23 个共同任务的均值对比"><figcaption>每个点为 23 题均值；两点连线仅用于突出同一模型在两位 judge 下的差值。横轴从 0.60 开始。</figcaption></figure>
<div class="tablewrap"><table><thead><tr><th>模型</th><th>Kimi · shared</th><th>GLM · shared</th><th>Kimi · all</th><th>GLM · all</th></tr></thead><tbody>__ROWS__</tbody></table></div></div></section>
<section id="tasks"><h2>逐题看，低分并非均匀分布</h2><p class="lede">热图保留每个任务的原始 reward。25–33 是扩展题，没有 Step-5 run；灰色“—”表示缺失。任务 28 的两个 judge 分歧尤其明显：Kimi 触发 answer-lookup 给 0，GLM 给 1.0。</p>
<div class="card"><figure><img src="data:image/png;base64,__IMG2__" alt="33 题逐题 reward 热图"><figcaption>左四列为 Kimi judge，右四列为 GLM judge；横向分隔线区分已发布 24 题与扩展 25–33 题。</figcaption></figure></div></section>
<section id="outcomes"><h2>均值之外：有多少真正闭合证据链？</h2><p class="lede">strict 要求 full-chain verdict 为 supported；partial 是达到证据与方法门槛但未声称闭合；calibrated open 表示证据不足但结论诚实；neither 是其余情况。计数使用 all available，因此 Step-5 的总数为 23。</p>
<div class="grid2"><div class="stat"><div class="k">GLM-5.4 · Kimi</div><div class="v">13 neither / 7 open</div><p>33 个 run 中仅 1 个 strict；缺报告的任务 10、33 拉低了全量均值。</p></div><div class="stat"><div class="k">MiniMax-M4 · GLM</div><div class="v">27 partial + 6 strict</div><p>该 judge 下没有 open 或 neither；但这不等于 33 条完整因果链都被闭合。</p></div></div>
<div class="card" style="margin-top:18px"><figure><img src="data:image/png;base64,__IMG3__" alt="结局构成堆叠条形图"></figure></div></section>
<section id="agreement"><h2>两位 judge：标签较一致，精确分数未必</h2><p class="lede">122 个可配对 run 中，full-chain verdict 完全一致的有 104 个（85.2%）。但 reward 的线性相关在 Doubao 与 MiniMax-M4 上偏低，主要受个别硬门触发和分数档差异影响。</p>
<div class="card"><figure><img src="data:image/png;base64,__IMG4__" alt="两位 judge 的逐题分数散点与一致性"><figcaption>虚线为 y=x；r 为 Pearson 相关；verdict agree 为 full-chain 三分类标签的一致率；点旁数字是分歧最大的任务编号。</figcaption></figure></div></section>
<section id="method"><h2>数据与复算</h2><div class="card"><p>源文件：<code>results/rejudge-kimi-glm-v7/scores.csv</code>，共 244 条评分；逐任务对照：<a href="../rejudge-kimi-glm-v7/comparison.csv">comparison.csv</a>。评分使用 Reward v7 / ceiling-free，FreeHand 0.1.5、low effort、18-turn limit，每位 judge 对每个 rollout 只给一个有效样本。</p><p>离线校验已运行 <code>python results/rejudge-kimi-glm-v7/check_results.py</code>，244 个 reward 与 success flags 全部重算一致。图表脚本：<code>bench/plot_four_model_comparison.py</code>；汇总：<code>results/model-comparison-2026-12-16/summary.json</code>。</p></div></section>
<footer>已发布 24 题的论文结果表与图表未被修改。本页是独立复评结果，不应替代官方密封容器协议下的主榜。</footer>
</main></body></html>"""
html = html.replace("__IMG1__", img64("01-shared-task-means.png"))
html = html.replace("__IMG2__", img64("02-task-reward-heatmap.png"))
html = html.replace("__IMG3__", img64("03-outcome-mix.png"))
html = html.replace("__IMG4__", img64("04-judge-agreement.png"))
html = html.replace("__ROWS__", "\n".join(rows_html))
(OUT / "index.html").write_text(html, encoding="utf-8")
print(json.dumps({"out": str(OUT), "shared_n": len(shared_tasks), "means": means, "agreement": stats}, ensure_ascii=False, indent=1))
