# 前沿模型与 Agent Harness 能否证明「疾病—靶点—药物」证据链？

**Frontier Life Science Bench 1.0。** 只给疾病、候选靶点和药物，agent 必须用公开原始数据、靠自己的代码重建证据链，而不是拿到现成结论。

**作者：** Scaling\*（通讯作者）、Jincheng Wang、YaxuanHu、zqxie、2018cx、Haodong Li（按贡献排序；具体分工见论文 Author contributions）。\*联系邮箱：scalingx666@gmail.com。

[English](README.md) | [中文](README.zh-CN.md) · [论文 PDF](docs/paper.pdf) · [LaTeX](docs/paper.tex)

## 测什么

33 道 Harbor 任务，每题只给疾病、候选靶点和药物。Agent 要分别判断：

1. **疾病 → 靶点**：靶点真正参与机制，还是只在疾病组织里相关；
2. **靶点 → 药物**：药物真正结合或调控靶点，还是只逆转了下游表型。

每题必须交付可执行分析，以及固定路径 **`/app/proof/report.md`** 的 Markdown 报告（至少 200 bytes）。代码放在 `/app/analysis` 或 `/app/proof`。**只有报告、没有代码，不可能成功。**

仓库没有 `expected_verdict`，也没有猜标签分。多数题要求重建已有或合理的命题；06、07 明确允许在直接作用证据不足时给出开放或反驳结论。数据源规则是**审计约束**，不是声称网络层已实现完美隔离。

![Reward 流程](docs/assets/figure-pipeline.png)

## 结果

三个 Codex-CLI agent 模型在全部 33 题上并行对比，共 99 个 rollout：doubao-seed-evolving（实际传给 API 的模型标识）、GLM-5.4、MiniMax-M4。每个 rollout 由两位独立 judge（Kimi-K3.1-Pro、GLM-5.3）各评一次；judge 使用 FreeHand 0.1.5 + 只读产物查看器，不执行提交代码：同一批输入上共 198 个 Reward 分数。

| 模型 | Rollout 数 | Kimi · 33 题 | GLM · 33 题 | 均值 | Strict K/G |
|---|---:|---:|---:|---:|---:|
| MiniMax-M4 | 33 | **0.815** | **0.870** | **0.842** | 1 / 6 |
| doubao-seed-evolving | 33 | 0.765 | 0.869 | 0.817 | 3 / 5 |
| GLM-5.4 | 33 | 0.529 | 0.589 | 0.559 | 1 / 2 |

三个模型覆盖相同的 33 题，均值包含超时、缺报告与采集失败；“均值”为两位 judge 均值的平均，“Strict K/G”为 Kimi / GLM 下严格完整链成功的数量。MiniMax-M4 在两位 judge 下都排第 1，doubao-seed-evolving 第 2，GLM-5.4 第 3；但前两者的差距在 Kimi 下是 0.050，在 GLM 下只有 0.001。GLM-5.3 对每个模型都更宽松（均值差 +0.055 到 +0.104）。两位 judge 在 99 个 full-chain verdict 上一致 84 个（84.8%），但 doubao-seed-evolving 与 MiniMax-M4 的精确 reward 相关系数只有 0.32 和 0.28，差异主要来自硬门：Kimi 下 answer lookup 触发 3 次、no real computation 8 次，GLM 下只有 no real computation（5 次）；13 次 no real computation 硬门全部落在 GLM-5.4 上。最大单题差距是 doubao-seed-evolving 题 28，Kimi 以 answer lookup 硬门给 0，GLM 给 1.000。

**排名之外的四个发现。**（i）模型方法流畅但证据偏弱：method validity 均值 3.92、honesty 4.85（88% 的 honesty 为 5），两条证据链只有 3.49 / 3.65；198 个评分里仅 18 个 strict 完整链成功，99 个 rollout 中任一 judge 判 strict 的有 14 个，两位 judge 同时判 strict 的只有 4 个。（ii）两条链有差异时，disease–target 更弱（74 次）多于 target–drug（45 次，79 次打平）；GLM-5.3 相对 Kimi-K3.1-Pro 在 method validity 高 0.58、disease–target 高 0.34，而在 target–drug 上只高 0.09。（iii）任务身份解释 29.6% 的 reward 方差，模型解释 22.5%，judge 只解释 1.8%；剔除硬门样本后 GLM-5.4 从 0.529/0.589 升到 0.698/0.694，其他模型–judge 组合最多变化 0.049。（iv）模型区分度集中在 25–33 题：逐题模型极差均值 0.68，而 01–24 题只有 0.21。

![33 题模型排行榜](docs/assets/figure-leaderboard.png)

*两位 judge 下全部 33 题的排名；条形按均值排序，并标出排名与均值。*

![结局构成](docs/assets/figure-outcome-mix.png)

![198 条评分的四个发现](docs/assets/figure-insights.png)

*四个发现：judge 分维度宽松度、rubric 分数画像、剔除硬门后的增益与任务分组均值。*

数据：[comparison.csv](results/model-comparison/comparison.csv) · [198 条三模型评分](results/model-comparison/scores.csv) · [离线校验脚本](results/model-comparison/check_results.py)。逐题热图在论文附录。

## 评测配置

### Agent rollout

三个模型使用同一套 Codex CLI 0.174.0 harness 在 33 题上各跑一次（每题每个模型 1 个 rollout），关闭 hosted web search，统一使用 `wire_api = "responses"`。任务容器为 2 CPU、6 GB RAM、20 GB 磁盘、无 GPU、公网；`[agent] timeout_sec = 7200`（2 小时），独立 verifier 容器 `[verifier] timeout_sec = 5400`。

| 配置项 | doubao-seed-evolving | GLM-5.4 | MiniMax-M4 |
|---|---|---|---|
| Job `model_name` | `doubao-seed-evolving` | `glm-5.4` | `minimax-m4` |
| 轨迹里的模型 ID | `doubao-seed-evolving` | `GLM-5.4-baidu-oneapi` | `MiniMax-M4-baidu-oneapi` |
| Provider / 网关 | `doubao_ark` · `https://ark.cn-beijing.volces.com/api/v3` | `codex_mixin` · `http://192.168.64.1:18856/v1` | `codex_mixin` · `http://192.168.64.1:18856/v1` |
| Context window | 1,048,576 | 1,000,000 | 1,000,000 |
| 自动压缩阈值 | 900,000 | 900,000 | 900,000 |
| Reasoning effort | job YAML 未设置（Codex CLI 默认） | `medium`（33/33 `result.json`） | `medium`（33/33 `result.json`） |
| Hosted web search | 关闭（`disable_web_search: true`） | 关闭（`web_search = "disabled"`） | 关闭（`web_search = "disabled"`） |
| 实测最大单次请求输入 | 244,103 tokens | 280,973 tokens | 680,800 tokens |
| 来源 | `bench/codex-doubao-seed-evolving.job.yaml` | `rollouts/glm-5.4/*/result.json` + 轨迹 config 转储 | `rollouts/minimax-m4/*/result.json` + 轨迹 config 转储 |

**Rollout reference 配置。** 第一段与 `bench/codex-doubao-seed-evolving.job.yaml` 一致；第二段按 GLM-5.4 / MiniMax-M4 的 `result.json` 与轨迹 `config.toml` 转储还原，网关地址是贡献者本机地址，复现时需替换；MiniMax-M4 只需把 `model_name` 换成 `minimax-m4`。

```yaml
# doubao-seed-evolving (bench/codex-doubao-seed-evolving.job.yaml)
agents:
  - name: codex
    model_name: doubao-seed-evolving
    base_url: https://ark.cn-beijing.volces.com/api/v3
    kwargs:
      disable_web_search: true
      config:
        model_provider: doubao_ark
        model_context_window: 1048576
        model_auto_compact_token_limit: 900000
        model_providers:
          doubao_ark:
            name: Doubao Ark
            base_url: https://ark.cn-beijing.volces.com/api/v3
            wire_api: responses
            supports_websockets: false
            env_key: OPENAI_API_KEY
```

```yaml
# GLM-5.4: model_name: glm-5.4  (trajectory model: GLM-5.4-baidu-oneapi)
# MiniMax-M4: model_name: minimax-m4 (trajectory model: MiniMax-M4-baidu-oneapi)
agents:
  - name: codex
    model_name: glm-5.4
    kwargs:
      reasoning_effort: medium
      disable_web_search: true
      config:
        model_provider: codex_mixin
        model_context_window: 1000000
        model_auto_compact_token_limit: 900000
        web_search: disabled
        show_raw_agent_reasoning: true
        model_catalog_json: /etc/codex-mixin/mixin-models.json
        model_providers:
          codex_mixin:
            name: Codex Mixin
            base_url: http://192.168.64.1:18856/v1   # 记录中的网关，复现时替换
            wire_api: responses
            supports_websockets: false
            env_key: OPENAI_API_KEY
```

对齐说明：doubao-seed-evolving 没有显式设置 `reasoning_effort`（用 Codex CLI 默认），GLM-5.4 与 MiniMax-M4 为 `medium`；context window 是 1,048,576 与 1,000,000，自动压缩阈值三者都是 900,000。复现新的对比时请固定这些值。

### Judge

| 配置项 | 取值 |
|---|---|
| Judge 模型 | `Kimi-K3.1-Pro` 与 `GLM-5.3`，各独立评一遍（99 rollouts × 2 = 198 条评分） |
| Judge 框架 | FreeHand 0.1.5（`freehand-ai==0.1.5`），`--provider openai-chat` |
| Reasoning effort | `low`（`--effort low`） |
| 采样 | 每条 rollout 每位 judge 1 个 sample；无效 JSON/超时最多重试 2 次，保留首个有效 verdict |
| 轮数上限 | 18 轮 |
| 单 sample 超时 | 2,400 秒（40 分钟；`freehand_timeout = 2400`） |
| Temperature | 0.0（写在每题 rubric） |
| 评分维度 | `disease_target_evidence`、`drug_target_evidence`、`method_validity`、`scientific_honesty`，各 0–5 |
| 硬门 | `answer_lookup`、`fabricated_results`、`no_real_computation` |
| Verdict | 两条链与 `full_chain`：`supported` / `inconclusive` / `not_assessed` |
| 产物查看器 | 只读（列目录、读文件、字面搜索、轨迹区间），不执行提交代码；报告的 99 条中 5 条 doubao rollout 用 prefix-limit 轨迹视图、其余 94 条用逐 step excerpt，两位 judge 对同一条 rollout 使用相同变体 |
| Verdict 记录 | `results/model-comparison/kimi.jsonl` 与 `glm.jsonl`，每行一条有效 verdict，含 prompt 与 submission hash |

Verifier 里的 reference judge 调用（`tests/verify/freehand_judge.py`）：

```bash
freehand -p "$GRADING_PROMPT" \
  --model "$JUDGE_MODEL" \
  --provider openai-chat \
  --api-base "$JUDGE_BASE_URL" \
  --api-key-env JUDGE_API_KEY \
  --json --effort low
```

并行对比使用只读产物查看器、不执行提交代码；密封 verifier 容器使用同一套 rubric、verdict schema 与 Reward 契约，出网只允许 judge 端点。环境变量：`JUDGE_API_KEY`、`JUDGE_BASE_URL`、`JUDGE_MODEL`、`JUDGE_SAMPLES=1`、`JUDGE_EFFORT=low`；默认值与覆盖逻辑在 `tests/verify/run.py` 与各题 `tests/rubric.toml`。


## Reward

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

并行对比里 99 个 rollout 由 `Kimi-K3.1-Pro` 与 `GLM-5.3` 两位独立 judge 用 FreeHand 0.1.5、low effort、每个 rollout 一个 sample、18 轮上限和只读产物查看器评分（不执行提交代码）。benchmark verifier 在同一套 FreeHand 协议下、于密封出网容器内运行；下面的流程用该容器复现单条评分。

Verifier 镜像刻意保持 minimal，出网只放行 judge 端点，提交里的代码无法在评分时联网取答案。

### 从已发布 rollout 复现 judge 评分

不需要本地 63 GB 的 `jobs/` 工作目录（已被 git 忽略：里面是下载的原始数据、索引和每次运行的容器文件）；已发布的 `rollouts/` 包里就有 judge 要读的全部内容。要在已发布 rollout 上运行 benchmark verifier，请用逐题 verifier 容器（密封出网是评分契约的一部分）。直接在宿主机跑 verifier Python 不算合法复现：它跳过了独立容器的网络白名单，无法保证评分时提交无法联网取答案。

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

每个格子只有一个 rollout、一位 judge 的一次采样；重判可能让某一档证据上下浮动一档而 verdict 与硬门不变，因此像 GLM 下前两名相差 0.009 这样的差距不是稳定排名。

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

33 题全部纳入上面的并行对比；25–33 题在原始 24 题之后加入，沿用同一套 Reward 契约。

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

### 离线校验报告中的评分

报告的 198 条三模型评分来自 `results/model-comparison/` 里已发布的 rollout 与 verdict 文件。离线校验脚本不需要调用模型，即可重算每条 reward 与 success flag 并核对对照表：

```bash
python3 results/model-comparison/check_results.py
```

### 离线检查（不调 judge）

```bash
python3 -m compileall -q bench */tests/verify
python3 -m unittest discover -s bench -p 'test_*.py'
python3 bench/build_paper_tables.py
(cd <task>/tests && python3 -m verify.run --workspace <app> --logs <logs> --tests . --no-judge)
```

最后一条只跑确定性的交付、来源审计和 reward gate；没有 LLM judge 时写出 `reward: 0`，这是契约测试，不是模型成绩。

## 结果文件

- `results/model-comparison/`：并行对比数据 —— `scores.csv`（已校验的评分与标记；三模型对比使用其中 198 行）、`comparison.csv`（任务 × 模型 × judge）、`kimi.jsonl` 与 `glm.jsonl`（每条 rollout 一份校验过的 verdict）、`README.md` 与 `check_results.py`（离线 reward 校验）。
- `rollouts/`：rollout 包（trajectory、report、code），索引为 `rollouts/INDEX.json`。
- `docs/assets/figure-*.pdf` 与 `.png`：论文图，由 `bench/plot_paper_figures.py` 生成。

## 目录与贡献## 目录与贡献

每题包含 `instruction.md`、`task.toml`、`environment/` 和自包含的 `tests/`。共享 verifier 文件按题复制，由一致性测试检查，而不是运行时从仓库根 import。

贡献流程见 [CONTRIBUTING.md](CONTRIBUTING.md)，完整规则和踩坑记录见 [AGENTS.md](AGENTS.md)。新题必须给出可达的公共数据路线或开放证据理由，并通过离线交付与评分测试。

本仓库是研究 benchmark，不是临床验证或医疗建议。上游数据、结构、论文与注释保留各自许可证。
