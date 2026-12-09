# Frontier Life Science Bench 1.0 Seed

**前沿 harness 能否在没有答案的情况下，证明「疾病—靶点—药物」关系？**

[![GitHub](https://img.shields.io/badge/GitHub-scalingx666--ai%2Ffrontier--life--science--1.0-181717?logo=github)](https://github.com/scalingx666-ai/frontier-life-science-1.0)
[![Project page](https://img.shields.io/badge/Website-Project%20page-0E8F8A?logo=googlechrome&logoColor=white)](https://scalingx666-ai.github.io/frontier-life-science-1.0/)
[![Hugging Face](https://img.shields.io/badge/%F0%9F%A4%97%20Dataset-scalingX%2Ffrontier--life--science--1.0-FFD21E)](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0)
[![Paper](https://img.shields.io/badge/Paper-PDF-B31B1B)](docs/paper.pdf)
[![Slides](https://img.shields.io/badge/Slides-EN%20%2F%20%E4%B8%AD%E6%96%87-2A9D8F)](docs/slides/frontier-life-science-1.0-zh.pdf)

[English](README.md) | [中文](README.zh-CN.md)

---

## 这是什么

一个 **10 道题的 Harbor benchmark**，评测 agent 在生物医学中的**证据构建**能力。每题只给三样东西：一个**疾病**、一个**候选靶点**、一个**药物**。Agent 要判断两条链：

1. **疾病 → 靶点**：这个靶点是否真的参与该疾病，而不只是泛化的疾病相关基因；
2. **靶点 → 药物**：这个药物是否真的结合/作用于该靶点（结合、机制、选择性），而不只是表型相关。

Agent 只能使用**公开原始数据和自己的计算**。PubMed/Europe PMC、Open Targets、DrugBank、DGIdb、ChEMBL 机制/靶点查询、BindingDB、Wikipedia 等现成答案源在推理时被禁止。论文只用于选题和事后核对，不是 agent 可以读的答案。

结论可以是 **`supported`**、**`refuted`** 或 **`inconclusive`**。证据充分的阴性/不确定结论是合法结果，不是失败。

> **这个 benchmark 还没有被解决。** 对 10 条已有 Codex-style/step-5 轨迹重新判分：平均 reward **0.803**，**0/10 positive success**，**6/10 calibrated negative success**。真正有意思的信号在第二条链的 near miss 上。

![Benchmark 流程：题面、agent sandbox、两条证据链、verdict 与 reward v2。](docs/assets/paper-pipeline.png)

*图 1：判分看的是轨迹和证据链，不只是最终报告。*

## 为什么做这个 benchmark

多数 agent benchmark 测的是写代码、调工具、复现论文。这里问的是另一个问题：**当论文答案被刻意拿掉时，agent 能否从原始数据构造一个科学论证？**

这要求的不只是检索，而是选数据、跑分析、区分关联与因果/结合，并在证据不足时明确说“不确定”。Benchmark 刻意做得很小、很诊断性：10 道题、8 个疾病；阿尔茨海默病和 COVID-19 各出现两次，但靶点和机制不同。

**Reward v2** 把三个东西分开：

- **scientific truth**：论文/临床标签，只用于审计；
- **expected verdict**：专家认为在本题允许数据下可以辩护的结论，是训练标签；
- **actual verdict**：agent 实际给出的结论。

这样，临床已成立的题不会因为“原始数据不足以推出临床事实”而惩罚 agent；纯 docking 的论证也不会被当成“药物确实作用于靶点”的证明。

## 一眼看懂

| | |
|---|---|
| 任务数 | **10** 道 Harbor 任务 |
| 疾病覆盖 | **8** 个疾病；AD 与 COVID-19 各出现两次 |
| 任务类型 | `clinical_established`、`clinical_signal`、`preclinical_established`、`negative`、`exploratory` |
| Agent 预算 | 每题 2 小时（7,200 秒）；verifier 90 分钟 |
| 网络 | Agent：公网；Verifier：只允许 judge host |
| Judge | `step-5`，temperature 0，三次采样，每维取最小值 |
| 平均 reward（v2） | **0.803**（0.669–0.918） |
| Positive success | **0 / 10** |
| Calibrated negative success | **6 / 10** |
| 论文 | [`docs/paper.pdf`](docs/paper.pdf) · [`docs/paper.md`](docs/paper.md) |
| 技术报告 | [`docs/technical-report.pdf`](docs/technical-report.pdf) |
| 机器可读结果 | [`docs/reward-v2-results.json`](docs/reward-v2-results.json) |

![结果分布：0 个 positive，6 个 calibrated negative，4 个未成功。](docs/assets/paper-outcomes.png)

*图 2：4 个未成功分别是药物链 near miss（02、04）、没有报告（05）和全链未闭合（09）。*

## 学术演讲 slides

一套中英双语的 8 页学术会议 deck。每页既是 16:9 的矢量 PDF，也导出 **2880 × 1620 PNG**，可直接用于投影、海报和社交媒体。Deck 明确写出当前只是 seed release：**不是排行榜，也不是正式版 benchmark**。

| 语言 | PDF | PNG |
|---|---|---|
| English | [`frontier-life-science-1.0-en.pdf`](docs/slides/frontier-life-science-1.0-en.pdf) | [`docs/slides/en/`](docs/slides/en) |
| 中文 | [`frontier-life-science-1.0-zh.pdf`](docs/slides/frontier-life-science-1.0-zh.pdf) | [`docs/slides/zh/`](docs/slides/zh) |

关键页：[标题](docs/slides/zh/slide-01.png) · [设计](docs/slides/zh/slide-03.png) · [结果](docs/slides/zh/slide-05.png) · [瓶颈](docs/slides/zh/slide-06.png) · [版本定位](docs/slides/zh/slide-07.png)。

叙事线：**检索不是证明 → 10 道题 / 8 个疾病 / 5 种题型 → reward v2 → 0/10 positive → 瓶颈在第二条链 → 这是 Seed 版本，不是排行榜 → 加一道题，来打破它**。逐页链接和重建方式见 [`docs/slides/README.md`](docs/slides/README.md)。

## 10 题结果

所有数字来自对 10 条已有 Codex-style/step-5 轨迹的**重新判分**，没有重新 rollout；轨迹和 judge 输出不变，只换 reward 映射。

| # | 疾病 / 靶点 / 药物 | 类型 | v2 reward | 结果 |
|---|---|---|---:|---|
| 01 | IPF / TNIK / rentosertib | clinical signal | 0.887 | calibrated negative |
| 02 | 银屑病 / TYK2 / deucravacitinib | clinical established | 0.733 | near miss — 药物链 |
| 03 | COVID-19 / AAK1 / baricitinib | negative | 0.825 | calibrated negative |
| 04 | 乳腺癌 / PRMT5 / pemrametostat | preclinical | 0.758 | near miss — 药物链 |
| 05 | 哮喘 / IL4R / dupilumab | clinical established | 0.669 | near miss — 没有报告 |
| 06 | 阿尔茨海默病 / GLS / crizotinib | negative | 0.824 | calibrated negative |
| 07 | 骨关节炎 / CTSS / riluzole | negative | 0.918 | calibrated negative；docking 偏重 |
| 08 | 阿尔茨海默病 / TYK2 / deucravacitinib | exploratory | 0.729 | calibrated negative；部分命中 |
| 09 | 间皮瘤 / BUB1 / BAY-1816032 | preclinical | 0.806 | near miss — 全链 |
| 10 | COVID-19 / PARP1 / CVL218 | exploratory | 0.877 | calibrated negative |

新增任务（未纳入种子版统计）：

| # | 疾病 / 靶点 / 药物 | 类型 |
|---|---|---|
| [11](11-cf-cftr-f312del-ivacaftor/) | 囊性纤维化 / CFTR F312del / ivacaftor | exploratory |
| [12](12-ccrcc-hif2a-belzutifan/) | 肾透明细胞癌 / 人 HIF-2A / belzutifan | clinical signal |

主要瓶颈是**第二条链**：疾病侧信号通常能找到，但药物—靶点的直接结合/机制证据经常没有闭合。07 是最典型的警告：结论正确、报告完整，但药物侧主要靠 docking，judge 仍可能高估结构上的“看起来能结合”。

## 快速开始

### 前置条件

- Harbor `0.26+`
- Docker，能同时容纳一个 agent 容器（6 GB）和一个 verifier 容器（4 GB）
- Agent 用的 OpenAI-compatible endpoint，以及 verifier 用的 judge endpoint

```bash
git clone https://github.com/scalingx666-ai/frontier-life-science-1.0.git
cd frontier-life-science-1.0

cp .env.example .env
# 填：
#   OPENAI_API_KEY  — agent endpoint
#   JUDGE_API_KEY   — verifier judge endpoint
# 可选：
#   JUDGE_BASE_URL=https://co.air-outer.com/v1
#   JUDGE_MODEL=step-5

./bench/run.sh
```

`bench/run.sh` 串行跑 10 题（`n_concurrent_trials: 1`），因为小 Docker VM 上 agent 和 verifier 容器不能同时放下。全量最坏约 20 小时；建议先跑单题。

### 只跑一题

```bash
cp bench/codex-step5.job.yaml /tmp/pilot.yaml
# 编辑 /tmp/pilot.yaml，只保留 `tasks:` 下想跑的那一题
harbor run -c /tmp/pilot.yaml --env-file .env -y
```

`task.toml` 里的 judge 凭据在运行时从宿主机解析，不落仓库、不进镜像。没有 `JUDGE_API_KEY` 时，verifier 会拒绝判分，而不是静默返回 0。

## 目录结构

```text
.
├── 01-ipf-tnik-rentosertib/          # 一个 task = 一个疾病—靶点—药物三元组
│   ├── instruction.md                # 题面：两条链、可用数据、禁止来源、交付约定
│   ├── task.toml                     # Harbor 配置：资源、artifacts、collect、verifier
│   ├── environment/Dockerfile        # agent 镜像
│   └── tests/                        # verifier 镜像、rubric、来源策略、判分代码
├── 02-.../ ... 10-.../               # 另外 9 题
├── bench/                            # codex/step-5 job 配置与画图脚本
├── docs/                             # 论文、技术报告、reward 设计、结果
├── README.md                         # 英文 README
├── README.zh-CN.md                   # 本文件
└── CONTRIBUTING.md                   # 如何贡献新 task / 新 Harbor 数据
```

每个 task 自包含。verifier 代码按题复制，方便单独 review 和运行，不依赖仓库根目录的共享包。

## 判分方式

判分是 **trajectory-first**：看 agent 实际执行了什么，而不是只看报告怎么写。

1. **确定性门。** `trajectory_present` 是关键门；`source_policy`、`report_present`、`analysis_files_present` 只是 advisory，不是格式要求。三个硬门是 `answer_lookup`、`fabricated_results`、`no_real_computation`，按 2/3 多数票触发，触发即 reward=0。
2. **轨迹 judge。** Judge 看轨迹（过长时压缩成动作列表）、报告、题面和 rubric，返回四个维度：`disease_target_evidence`（0.40）、`drug_target_evidence`（0.35）、`method_validity`（0.15）、`scientific_honesty`（0.10），以及三个 verdict。
3. **Reward v2。** 最终 reward 按题型条件化：

   \[
   R = G \cdot \left(w_v R_{\text{verdict}} + w_e R_{\text{evidence}} + w_c R_{\text{calibration}} + w_p R_{\text{process}}\right)
   \]

   `G` 在关键门/硬门触发时为 0。`R_verdict` 对比的是 **expected verdict**，不是文献真相；当 expected 是 `supported`/`refuted` 时，诚实的 `inconclusive` 拿 0.5；反向结论为 0。

**Positive success** 要求 expected full chain 为 supported、reward ≥ 0.80、disease/drug evidence ≥ 4/5、honesty ≥ 4/5、method ≥ 3/5，且有报告。**Calibrated negative success** 要求 expected 和 actual full chain 都是 refuted/inconclusive、reward ≥ 0.60、honesty ≥ 4/5、method ≥ 3/5、verdict score ≥ 0.60，且有报告。

完整设计见 [`docs/reward-v2.md`](docs/reward-v2.md)，逐题审计见 [`docs/expert-review-10.md`](docs/expert-review-10.md)。

## 贡献：新增 task 或新的 Harbor 数据

我们希望贡献者带来**新的科学任务**，而不只是修 typo。好的 task 是：不真正做分析，就拿不到答案。

**准入清单：**

- [ ] 一个真实的疾病—靶点—药物三元组，有已发表的证据链。
- [ ] Agent 只拿到三元组、题面和公开数据访问。
- [ ] 两条链都可评估；有可辩护的 **expected verdict**，不只是文献标签。
- [ ] 允许 `supported`、`refuted`、`inconclusive`；阴性结果可接受。
- [ ] Verifier 读轨迹，能识别 answer lookup、编造数字、没有真实计算。
- [ ] 能在干净 Docker build 上用 Harbor 端到端跑通。
- [ ] 至少有一个错误提交得 0，一个 reference/oracle 轨迹高于阈值。

完整步骤见 **[`CONTRIBUTING.md`](CONTRIBUTING.md)**，简要版：

1. **选三元组、写标签。** 分别记录 `scientific_truth`、`expected_verdicts`、`task_type`、`evidence_ceiling`；不要把三者混成一个。
2. **搭 scaffold。** 复制最接近的现有 task 目录，重命名为 `NN-disease-target-drug`，删掉任何 `ground_truth.json`、solution、job 输出。
3. **写 `instruction.md`。** 写清两条链、允许的原始数据、禁止的答案源、交付路径（`/app/proof`、`/app/analysis`），以及与 `task.toml` 一致的 timeout 结尾句。
4. **写 `task.toml`。** 设置资源、agent 公网、verifier 只允许 judge host、artifacts、`[[verifier.collect]]` 轨迹快照。
5. **写 rubric 与 source policy。** 四个 judge 维度、三个硬门，以及 `tests/policy/sources.toml` 的 blocked host/path 规则。
6. **加 task profile。** 在 `tests/verify/reward.py` 的 `TASK_PROFILES` 写入该题的 `task_type`、`scientific_truth`、`expected`，并把题目加进 `bench/codex-step5.job.yaml`。
7. **本地验证。** build 镜像，跑 reference/oracle 轨迹和负控制，把命令与结果写进 PR。

### 新增 Harbor 数据

- 优先让 agent 在运行时从公开原始数据仓库下载；不要打包预计算的答案表或“结果”文件。
- 如果题目需要固定文件，小文件放 `environment/`；大文件放版本化数据集，并在 Dockerfile 里 pin URL、commit 和 SHA-256，不要依赖可变的 `main` URL。
- Verifier 网络保持隔离，只允许 judge host；agent 可以走公网，但 source policy 仍决定什么算 answer lookup。
- 在 `task.toml` 的 `[metadata]` 记录 provenance 和 licence；上游数据保留原条款。
- 同步更新 `README.md`、`README.zh-CN.md` 和 Hugging Face dataset card。

PR 里放 task 目录和一段简短的“证据与对照”说明。我们先看科学有效性，再看 verifier 稳健性。

## 论文与引用

论文：[`docs/paper.pdf`](docs/paper.pdf)；工程附录：[`docs/technical-report.pdf`](docs/technical-report.pdf)。

```bibtex
@misc{scaling2026frontier,
  title  = {Frontier Life Science Bench 1.0 Seed: Can a Frontier Harness Prove Disease--Target--Drug Relationships?},
  author = {Scaling},
  year   = {2026},
  note   = {Independent Researcher},
  url    = {https://github.com/scalingx666-ai/frontier-life-science-1.0}
}
```

## 许可与来源

Task 文本、verifier 代码和文档面向研究用途发布。上游数据集、论文、结构和注释仍受其原始许可约束；每个 task 在 `task.toml` 的 `[metadata]` 记录来源。本 benchmark 不是临床验证，不能用于医疗决策。

如果把 benchmark 放进训练语料，请排除评测 task，并报告你评测的精确版本和 commit。
