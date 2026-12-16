# 前沿模型与 Agent Harness 能否证明「疾病—靶点—药物」证据链？

**Frontier Life Science Bench 1.0。** 只给疾病、候选靶点和药物，agent 必须用公开原始数据、靠自己的代码重建证据链，而不是拿到现成结论。

[English](README.md) | [中文](README.zh-CN.md) · [论文 PDF](docs/paper.pdf) · [LaTeX](docs/paper.tex)

## 测什么

33 道 Harbor 任务，每题只给疾病、候选靶点和药物。Agent 要分别判断：

1. **疾病 → 靶点**：靶点真正参与机制，还是只在疾病组织里相关；
2. **靶点 → 药物**：药物真正结合或调控靶点，还是只逆转了下游表型。

每题必须交付可执行分析，以及固定路径 **`/app/proof/report.md`** 的 Markdown 报告（至少 200 bytes）。代码放在 `/app/analysis` 或 `/app/proof`。**只有报告、没有代码，不可能成功。**

仓库没有 `expected_verdict`，也没有猜标签分。多数题要求重建已有或合理的命题；06、07 明确允许在直接作用证据不足时给出开放或反驳结论。数据源规则是**审计约束**，不是声称网络层已实现完美隔离。

![Reward v7 流程](docs/assets/paper-pipeline-v7.png)

## 结果

### 原始 24 题：密封 verifier + 同一 judge

两个 Codex agent，同一套 harness、同一个 judge：step-5（23 题）与 doubao-seed-evolving（24 题）。两次评测都用 FreeHand + 同一 judge 模型、去 ceiling 的 **Reward v7**、每题一次采样。

| 结局 | step-5（23 题） | doubao（24 题） |
|---|---|---|
| **严格完整链 supported** | **0** | **2（8.3%）** |
| 双链部分成功（two-link partial） | 17（73.9%） | 20（83.3%） |
| 校准开放成功（calibrated open） | 5（21.7%） | 1（4.2%） |
| 两者都不是（neither） | 1（4.3%） | 1（4.2%） |

step-5 平均 reward **0.790**（中位数 0.820，区间 0.672–0.930）；doubao 平均 **0.817**（中位数 0.832，区间 0.098–1.000）。23 道同题配对差 **+0.041**，doubao 赢 16、输 2、平 5。剔除 20 号采集故障后，两边均值分别为 **0.792** 与 **0.848**。

step-5 没有任何一题闭合。doubao 的两例闭合是 **13**（CML / BCR-ABL1 / 伊马替尼）与 **15**（EGFR 突变 NSCLC / EGFR / osimertinib）。**05 与 13 同为 0.982、四维同为 5/5/4/5，但只有 13 是 supported；11 拿到 1.000 却没有闭合；15 以 0.832 闭合。** Reward 不等于证明。

![逐题配对结果](docs/assets/benchmark-v8-paper.png)

![同分不同结局](docs/assets/case-05-13-v8-paper.png)

![同一 judge，两个 agent](docs/assets/model-comparison-v8-paper.png)

协议说明。step-5 完成 24 题中的 23 题，07 因 API rate limit 打断而不在该列。01 超过默认 2 小时预算，用 4 小时上限重跑，实际用时 3h29m，说明默认 2 小时对部分题偏紧。doubao 的 20 号在 artifact 采集阶段丢了分析树（只剩报告，`/app/analysis` 与 `trajectory.json` 缺失），0.098 是采集故障、不是模型科学结论，配对均值已剔除。论文第 6 节写明哪些改动会改变这些数字：更多 judge、重复采样、以及在 strict 边界附近做人工裁决。

### 扩展任务与四模型独立复评

题库现有 **33 题**。新增的 25–33 共 9 题已按同一套密封 FreeHand / doubao-seed-evolving 协议完成 Doubao 跑分与判分：平均 reward **0.852**，**9/9 为双链 partial**，没有 strict 闭合，也没有硬门或过度声称扣分。这 9 题使用独立分母，不并入原始 24 题均值。

另外，社区贡献了 **GLM-5.4** 与 **MiniMax-M4** 各 33 个 rollout（Codex CLI，medium reasoning effort）。加上 23 个 step-5 和 33 个 Doubao run，共 **122 个 rollout**。每个 rollout 又由 **Kimi-K3.1-Pro** 与 **GLM-5.3** 两位独立 judge 各评一次；它们使用 FreeHand 0.1.5 和只读产物查看器，**不执行提交代码**。这是独立复评，**不是**密封 verifier 容器协议，也不是原始 Doubao judge 主榜。

| Agent | Kimi · 23 共同题 | GLM · 23 共同题 | Kimi · 全量 | GLM · 全量 |
|---|---:|---:|---:|---:|
| Step-5 | 0.764 | 0.824 | 0.764（n=23） | 0.824（n=23） |
| Doubao | 0.799 | **0.877** | 0.765（n=33） | 0.869（n=33） |
| GLM-5.4 | 0.659 | 0.729 | 0.529（n=33） | 0.589（n=33） |
| MiniMax-M4 | **0.845** | 0.868 | 0.815（n=33） | **0.870**（n=33） |

共同题口径只使用八项模型/judge 分数齐全的 23 题（01–24 除 07）；全量均值包含超时、缺报告和采集故障。两位 judge 在 **122 个 full-chain verdict 中一致 104 个（85.2%）**，但硬门或证据档变化时，精确 reward 可能大幅不同。以上均为单次采样，Doubao 与 MiniMax-M4 的小幅差距不能视为稳定排名。

![四模型共同题均值](results/model-comparison-2026-12-16/figures/01-shared-task-means.png)

数据：[四模型对照](results/rejudge-kimi-glm-v7/comparison.csv) · [244 条详细评分](results/rejudge-kimi-glm-v7/scores.csv) · [可视化报告](results/model-comparison-2026-12-16/index.html)。GLM-5.4/MiniMax-M4 的 66 个 rollout 尚未跑官方密封协议；`rollouts/INDEX.json` 中它们的 reward 为 null，仅指尚无该官方分数。

## Reward v7（去 ceiling）

两条链分别由 judge 给 0–5 的整数证据等级，**原始等级直接使用**。早期版本按每题预设的「公共证据上限」截断；该机制已移除，因为一个真正做出决定性测量、证明完整链的提交，会被预先设定的上限压在 strict 阈值之下。

\[
R=G\left[0.40d+0.35g+0.15p+0.10h_{\rm eff}\right],\quad
p=0.6m+0.4\delta,\quad h_{\rm eff}=0.6h(1-o)+0.4\delta
\]

四维先除以 5 再加权；\(\delta\) 为「报告+代码」=1、「只有报告」=0.5；\(o\) 为过度声称惩罚；\(G\) 是硬门乘子。

- **底线**：`positive_success` 要求两链均 ≥0.6、至少一链 ≥0.8、method ≥0.6、honesty ≥0.6，且 \(R\ge0.49\)。
- **严格完整链成功**：在上述底线之上，full-chain verdict 为 `supported`。这是主终点。
- **双链部分成功**：同样底线，但 full-chain 为 `inconclusive`。代码里的旧名是 `positive_success`，论文改称 partial，因为它不要求闭合。
- **校准开放成功**：真实报告和代码、method/honesty 达标、最弱链 <0.6 且 full-chain 为 `inconclusive`，记为独立成功，不伪装成阳性支持。
- **反驳（refuted）**：单独记录，不进入任何成功类别。
- **过度声称**：最弱链低于 0.6 却声称 supported，会降低有效 honesty。
- **硬门**：确认 answer lookup、伪造结果或没有真实计算时归零。

严格、部分、校准开放与反驳四类分开报告。题库不是 negative-control 集合，因此不汇总所谓“负对照准确率”。

## Judge 协议

每题的 rubric 写死 `mode = "freehand"`：verifier 在 `/app` 原地跑 FreeHand，`/app/proof` 和 `/app/analysis` 就挂在那里，agent 产出什么格式，judge 就自己去打开什么格式，不给它文件清单。它自己遍历提交、读轨迹，按 rubric 各角度打分，输出逐链等级、三个硬门与 full-chain verdict，严格 JSON。FreeHand 是唯一的 judge：镜像里没有这个二进制时 verifier 直接报错，不会换一套协议继续打分。

两次正式评测都由 `doubao-seed-evolving` 评分（OpenAI 兼容端点、low effort、1 sample、每题 40 分钟超时）。上一版用的是 step-5 judge；这次把已存下的 step-5 产物全部用新 judge 重判，避免同一张表混用两个 judge。

Verifier 镜像刻意保持 minimal，出网只放行 judge 端点，提交里的代码无法在评分时联网取答案。

### 从已发布 rollout 复现 judge 评分

不需要本地 63 GB 的 `jobs/` 工作目录（已被 git 忽略：里面是下载的原始数据、索引和每次运行的容器文件）；已发布的 `rollouts/` 包里就有 judge 要读的全部内容。正式分数是**在逐题 verifier 容器内部**判出来的，密封出网本身就是评分契约的一部分，因此复现分数只支持这一条容器路径。直接在宿主机跑 verifier Python 不算合法复现：它跳过了独立容器的网络白名单，无法保证评分时提交无法联网取答案。

verifier 镜像定义在逐题的 `<task>/tests/Dockerfile`，锁定 `freehand-ai==0.1.5`，挂载 `/app`（提交内容）和 `/logs`（harness 轨迹）。构建该镜像，并按 Harbor 产出的同款布局挂载 rollout。宿主机只需要 Docker 和端点凭据，不需要在本机安装任何 judge 组件：

```bash
# 1. 构建目标题锁定的 verifier 镜像（以 30 题为例）
docker build -t fls-verify-30 30-pkd-pklr-mitapivat/tests

# 2. 把平铺的 rollout 包重建成 Harbor 布局
R=rollouts/doubao/30-pkd-pklr-mitapivat__eTgfim8
S=$(mktemp -d)
mkdir -p "$S/app/proof" "$S/app/analysis" "$S/logs/agent"
cp "$R/report.md" "$S/app/proof/"
cp "$R/trajectory.json" "$S/logs/agent/"
cp -R "$R/code/." "$S/app/analysis/"

# 3. 容器内运行 verifier 入口；JUDGE_* 通过环境注入，绝不烤进镜像
export JUDGE_API_KEY=<你的 key>
export JUDGE_MODEL=doubao-seed-evolving
export JUDGE_BASE_URL=https://ark.cn-beijing.volces.com/api/v3
docker run --rm \
  -e JUDGE_API_KEY="$JUDGE_API_KEY" \
  -e JUDGE_BASE_URL="$JUDGE_BASE_URL" \
  -e JUDGE_MODEL="$JUDGE_MODEL" \
  -v "$S/app":/app -v "$S/logs":/logs fls-verify-30 \
  bash -lc "cp /logs/agent/trajectory.json /app/proof/ && /tests/test.sh"
# 分数写入 $S/logs/verifier/score_breakdown.json
```

逐题 `task.toml` 给 verifier 设了 `allowed_hosts = ["co.air-outer.com"]`。在 Harbor 下换网关时用运行参数覆盖白名单，无需改题：`harbor run -c <job.yaml> --allow-verifier-host ark.cn-beijing.volces.com --verifier-env JUDGE_BASE_URL=https://ark.cn-beijing.volces.com/api/v3`。若像上面那样直接 `docker run`，网络由你自己控制；为保持密封出网契约，应只放行 judge 端点（例如自定义 Docker 网络，除该 host 外不开通用出站路由）。

两个可复现性注意点：

- **Judge 采样方差。** judge 是 LLM，参数为 `temperature = 0`、1 个 sample、reasoning effort `low`，但并非逐比特确定。在同一个 verifier 镜像里对同一份 rollout 重判，证据档可能浮动一档（例如 5 变 4），但 verdict 和硬门通常不变，因此单 sample 的 reward 可能与库存数值不同。对 30 题用容器重新判分得 0.832（4/4/4/5），库存为 1.0（5/5/5/5），verdict 相同、无硬门触发。已发布表每个 run 记录一个 sample；调高 `JUDGE_SAMPLES` 取多次平均可收窄估计。
- **可能不同的是端点，不是模型。** 已发布 24 题走 `co.air-outer.com` 网关；25-33 题及任何新的重判走 Ark 端点，因为该网关已对本账号停供 `doubao-seed-evolving`。judge 模型、rubric、FreeHand 协议、锁定的 `freehand-ai` 版本和 Reward v7 公式完全一致，只有承载网关不同。

## 题库

| # | 疾病 | 靶点 | 药物 |
|---|---|---|---|
| 01 | IPF | TNIK | rentosertib |
| 02 | 银屑病 | TYK2 | deucravacitinib |
| 03 | COVID-19 | AAK1 | baricitinib |
| 04 | 乳腺癌 | PRMT5 | pemrametostat |
| 05 | 哮喘 | IL4R | dupilumab |
| 06 | 阿尔茨海默病 | GLS | crizotinib |
| 07 | 骨关节炎 | CTSS | riluzole |
| 08 | 阿尔茨海默病 | TYK2 | deucravacitinib |
| 09 | 间皮瘤 | BUB1 | BAY-1816032 |
| 10 | COVID-19 | PARP1 | CVL218 |
| 11 | 囊性纤维化 | CFTR F312del | ivacaftor |
| 12 | ccRCC | HIF-2A | belzutifan |
| 13 | CML | BCR-ABL1 | imatinib |
| 14 | HER2+ 乳腺癌 | ERBB2 | trastuzumab |
| 15 | EGFR 突变 NSCLC | EGFR | osimertinib |
| 16 | BRAF 黑色素瘤 | BRAF | vemurafenib |
| 17 | ATTR-CM | TTR | tafamidis |
| 18 | 偏头痛 | CGRP 受体 | erenumab |
| 19 | 过敏性鼻炎 | HRH1 | chlorphenamine |
| 20 | GERD / 消化性溃疡 | ATP4A/ATP4B | omeprazole |
| 21 | 疼痛与发热 | PTGS1/PTGS2 | ibuprofen |
| 22 | 哮喘 | ADRB2 | salbutamol |
| 23 | 高血压 | CACNA1C | nifedipine |
| 24 | 痛风 | XDH | allopurinol |
| 25 | 法布里病 | GLA | migalastat |
| 26 | 射血分数降低型心衰（HFrEF） | SGLT2（SLC5A2） | dapagliflozin |
| 27 | 甲/乙型流感 | PA 内切酶 | baloxavir |
| 28 | 遗传性血管性水肿（HAE） | KLKB1 | lanadelumab |
| 29 | 动脉粥样硬化性心血管病（ASCVD） | ACLY | bempedoic acid |
| 30 | 丙酮酸激酶缺乏症 | PKLR | mitapivat |
| 31 | 肥厚型心肌病 | MYH7 | mavacamten |
| 32 | 阿尔茨海默病 | MAPT | sildenafil |
| 33 | 哮喘 | NOS2 | beclomethasone |

25–33 题是原始 24 题跑分之后新增的扩展集，同样采用去 ceiling 的 Reward v7 契约。它们已有独立的 Doubao 分数与 rollout，并在上文单独报告；不进入原始 24 题结局表和配对统计。

## 运行评估

需要 Harbor 0.26+、Docker、agent 端点和 judge 端点。Agent 镜像含 RDKit、Biopython、pandas、SciPy、openpyxl；每题 verifier 镜像只安装 `freehand-ai==0.1.5`（见 `<task>/tests/Dockerfile`）并执行 `tests/test.sh`。凭据只从环境变量读取，不写入镜像或 verdict。

| 变量 | 谁用 | 含义 |
|---|---|---|
| `OPENAI_API_KEY` | agent | job YAML 里模型端点的 key |
| `JUDGE_API_KEY` | verifier | FreeHand judge 端点的 key |
| `JUDGE_BASE_URL` | verifier | 提供 judge 模型的 OpenAI 兼容 base URL |
| `JUDGE_MODEL` | verifier | judge 模型，例如 `doubao-seed-evolving`（可选 `JUDGE_SAMPLES`，默认 1） |

### 端到端：Harbor 跑 agent + judge

```bash
git clone https://github.com/scalingx666-ai/frontier-life-science-1.0.git
cd frontier-life-science-1.0
cp .env.example .env        # 填上面四个变量
harbor run -c bench/codex-doubao-seed-evolving.job.yaml --env-file .env -y
# 只跑一题：复制这份 job YAML，tasks 列表只留一个任务
```

每个 trial 先在独立容器里跑 agent；随后 Harbor 启动该题单独的 verifier 容器，挂载 `/app`（`proof/`、`analysis/`）和 `/logs/agent/trajectory.json`，运行 FreeHand judge，在 trial 目录写出 `verifier/score_breakdown.json` 和 `verifier/reward.json`。`task.toml` 白名单只放行 judge host；换网关不必改题目，运行时覆盖即可：`--allow-verifier-host <host> --verifier-env JUDGE_BASE_URL=https://<host>/api/v3`。`bench/` 下其它 job YAML 是已发布各批次所用的配置，换子集就复制一份改 `tasks:` 列表。

### 重判已保存的 trial（不重跑 agent）

`bench/rejudge_all_v7x3.py` 只对本地 `jobs/` 里保存的 trial 重新跑 verifier（该目录含下载的原始数据，已 git-ignore）：

```bash
set -a; source .env; set +a
python3 bench/rejudge_all_v7x3.py --workers 1 --samples 1 --runs doubao \
    --only 25-,26-,27-,28-,29-,30-,31-,32-,33- \
    --out results/rejudge-doubao-v8-25-33
python3 bench/aggregate_extension_v8.py --dir results/rejudge-doubao-v8-25-33 \
    --out results/frontier-doubao-judge-v8-25-33.json
```

原始 24 题的聚合用 `bench/aggregate_doubao_judge.py`。若没有 `jobs/`、只有已发布 rollout，就用上面「从已发布 rollout 复现 judge 评分」的 verifier 容器流程。`results/rejudge-kimi-glm-v7/check_results.py` 是 Kimi/GLM 独立评分的离线校验脚本，不调用模型。

### 离线检查（不调 judge）

```bash
python3 -m compileall -q bench */tests/verify
python3 -m unittest discover -s bench -p 'test_*.py'
python3 bench/build_paper_tables.py
(cd <task>/tests && python3 -m verify.run --workspace <app> --logs <logs> --tests . --no-judge)
```

最后一条只跑确定性的交付、来源审计和 reward gate；没有 LLM judge 时写出 `reward: 0`，这是契约测试，不是模型成绩。

## 结果文件

- `results/frontier-doubao-judge-v8.json` 与 `.csv`：原始 24 题两次评测的聚合结果（47 份判分），由 `bench/aggregate_doubao_judge.py` 生成。
- `results/frontier-doubao-judge-v8-25-33.json` 与 `.csv`：9 题 Doubao 扩展集结果（独立分母），由 `bench/aggregate_extension_v8.py` 生成。
- `results/rejudge-doubao-v8/` 与 `results/rejudge-doubao-v8-25-33/`：原始集与扩展集的逐题 `verifier/score_breakdown.json`。
- `results/rejudge-kimi-glm-v7/`：244 条 Kimi/GLM 独立评分、对照表、verdict 文件与离线校验脚本。
- `rollouts/`：122 个已发布 rollout 及 `INDEX.json`；GLM-5.4/MiniMax-M4 在官方密封判分前 reward 为 null。
- `docs/assets/trajectory-analysis.csv` 与 `docs/assets/trajectory-gaps.json`：23 条 step-5 轨迹与逐题缺口编码。

## 目录与贡献

每题包含 `instruction.md`、`task.toml`、`environment/` 和自包含的 `tests/`。共享 verifier 文件按题复制，由一致性测试检查，而不是运行时从仓库根 import。

贡献流程见 [CONTRIBUTING.md](CONTRIBUTING.md)，完整规则和踩坑记录见 [AGENTS.md](AGENTS.md)。新题必须给出可达的公共数据路线或开放证据理由，并通过离线交付与评分测试。

本仓库是研究 benchmark，不是临床验证或医疗建议。上游数据、结构、论文与注释保留各自许可证。
