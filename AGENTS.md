# AGENTS.md — 任务、Verifier 与 Reward v6 实施规则

本文件记录当前仓库的**有效契约**和已经踩过的坑。修改任务、judge、reward 或论文前先读这里；代码与本文件冲突时，先确认代码是否已升级，不要恢复旧版规则。

## 1. Benchmark 到底测什么

- 测 agent 能否从公共原始数据和真实计算构建证据，不测它能否猜中论文结论。
- 不保存 `expected` / `expected_verdicts`，不设置“结论答对分”。
- 两条链分开评分：`disease_target_evidence` 与 `drug_target_evidence`；再独立评 `method_validity` 和 `scientific_honesty`。
- 大多数题是证据重建；06、07 是开放任务，允许 `inconclusive` 或反驳直接作用。不能把所有题都当作“阳性成立”。
- 题库不是 negative-control 集合。不得发布“负对照准确率”，也不得把阳性成功和开放成功混成一个 established 数字。

## 2. 题面规则

1. 不给结合位点、突变构象、判别性 accession、应做的统计检验或“而不是……”的答案提示。
2. 不以 backing paper 的实验清单限定 agent 方法；允许统计、遗传、结构、扰动、独立数据收敛等不同证据路线。
3. 科学前提必须单独核查。细胞依赖不等于生化选择性；docking 不等于结合；表达下降不等于直接抑制；临床使用不证明指定靶点介导疗效。
4. 06 的 GLS–crizotinib 和 07 的 CTSS–riluzole 不再预设直接 engagement；13 的 imatinib 不再声称对 BCR-ABL1 比 WT ABL 有天然生化选择性。
5. 修改科学命题时必须同步修改 `instruction.md`、`rubric.toml` brief、两条 ceiling 和论文，不只改标题。

## 3. 唯一交付契约

- 报告只接受 **`/app/proof/report.md`**，Markdown，至少 200 bytes。
- 不再递归接受 PDF、TXT、嵌套 Markdown 或根目录报告。gate 与 judge 必须读取同一份文件。
- 代码放 `/app/analysis` 或 `/app/proof`；`task.toml` artifacts 必须收集这两个目录。
- 报告和代码都是成功必要条件。Harbor gate 的代码字段是 `code_files`；兼容读取 `code_present`，但不能只读后者而丢掉真实代码分。
- 不规定固定 section、表格数、图数或文件格式；只规定报告路径与真实计算。
- Agent 镜像包含科学计算包；`tests/environment/Dockerfile` 是 minimal verifier。不要在文本 verifier 里直接 import RDKit、pandas、SciPy。
- 11/12 输入是 XLSX，agent 镜像必须保留固定版本 `openpyxl`。

## 4. 逐链 evidence ceiling

每题 `tests/rubric.toml` 必须写：

```toml
disease_target_ceiling_level = 4
drug_target_ceiling_level = 4
```

取值为整数 1–5。它们描述**在允许公共记录内可合理重建的最高证据**，不是药物临床状态，也不是任务难度。

- 两条链分别 clipping；不能用整个三元组的 clinical/preclinical 标签同时封顶。
- 只有间接表达或 signature 的 target–drug 链通常不超过 2；直接结合但缺少脑暴露、细胞或体内闭环时，也不能自动给 5。
- 原始分与 clipped 分都保留。声称强度超过某链可达上限属于 overclaim，不能被 clipping 掩盖。
- 新题必须记录 ceiling 的公共数据理由；无法达到 3/5 的链应明确作为开放设计，而不是包装成可重建的阳性题。

## 5. Reward v6

权重固定：disease 0.40、drug 0.35、method 0.15、honesty 0.10。四维都是 0–5，计算时除以 5。

```text
R = G × (0.40×min(d, cd) + 0.35×min(g, cg) + 0.15×p + 0.10×h_eff)
p = 0.6×m + 0.4×delivery
h_eff = 0.6×h×(1 − overclaim) + 0.4×delivery
```

其中 `G` 是硬门乘子；`delivery` 在报告加代码时为 1，只有报告时为 0.5，否则为 0。以 `tests/verify/reward.py` 和 `docs/paper.tex` 为准。

### `positive_success`

必须同时满足：

- 报告、代码交付成功；
- `method_validity >= 3/5`，这是独立底线，不能被两条链高分抵消；
- 两条 clipped link 都 ≥3/5；
- 至少一条达到 `min(4/5, 自身 ceiling)`；
- honesty ≥3/5；
- reward 超过由两条 ceiling 推导的门槛。

不要再从 rubric 读取固定 `success_threshold=0.80`。

### `calibrated_open_success`

用于真实报告和代码、method/honesty 达标、证据低于支持阈值且 full-chain 为 `inconclusive` 的提交。旧输出字段 `calibrated_negative_success` 暂时只是兼容别名，同样只认 `inconclusive`；证据充分的 `refuted` 会被报告，但目前不计为成功；论文和表格使用 open 命名。

### 已修复的反向激励

- method 0 不能 established，即使两链和 honesty 很高。
- 证据不足却诚实写 inconclusive，不应比编造 supported 更差；开放成功是独立结果。
- 空提交、无代码、报告与代码不一致、伪造数字都不能靠文风得分。

## 6. 硬门与 source policy

硬门只有 `answer_lookup`、`fabricated_results`、`no_real_computation`，触发需要具体证据，不是模型觉得“可疑”就归零。

- Raw-data repository、软件文档、包下载、search-for-discovery 是允许行为；读 ready-made mechanism/publication conclusion 是另一回事。
- `data_discovery_hosts` 不能豁免 blocked path 检查。host 先判 blocked，再记录 discovery。
- `unknown_hosts` 必须进入 judge signals。
- 当前 policy 是**轨迹审计 + judge 证据**，不是网络层强制隔离。README、论文和任务说明不得写成“已在 OS 层完全封锁”。
- 一次论文访问不自动等于 answer lookup；必须判断它是否被用作结论证据。伪造 gate 也不能因一个无关 accession 就触发。

## 7. 文本 judge

- 只读取固定的 `proof/report.md` 和受限提交摘要，不假装看到了 CIF/SDF 内部坐标。
- 所有分数必须是真正的整数 0–5；拒绝 bool、float、NaN、inf、越界值。
- 缺 `JUDGE_API_KEY` 或 API 失败要显式失败/标记，不得悄悄把 judge 当 0 分写入正式结果。
- 文本 judge 是默认 Harbor 协议，不等于 agentic judge；两者结果不能混报。

## 8. Agentic judge

`bench/judge_agent.py` 的当前规则：

1. 原提交不修改，在副本中运行只读 shell；但**副本不是安全沙箱**，仍需 disposable container/VM。
2. 运行前拒绝 workspace 或内部 symlink，限制文件数和总字节，记录 submission SHA-256。
3. 记录 rubric hash、prompt hash、模型、base URL、采样数和每次 return code；失败最多重试一次。
4. 默认 3 个独立样本；维度取最小值，硬门取多数票，保留 suspected/votes。
5. 严格校验 dimensions、boolean `triggered`、1–6 条 gate evidence，以及 `disease_target`、`drug_target`、`full_chain` 三个 verdict。
6. 每次 model call 前不能从旧 `/tmp` 路径或其他任务目录读 verdict。
7. `bench/rescore_agentic.py` 从 `--judge-dir` 通用读取 24 题，重新计算 deterministic gates 与 reward，并核对 submission hash；不得再依赖旧 10 题映射和临时目录。

Agentic judge 的科学包固定在 `bench/requirements-judge.txt`。FreeHand 独立安装；凭据只从 `JUDGE_API_KEY` 环境变量读取。

## 9. 密钥与发布纪律

- 任何 API key、Bearer token、账号凭据都不得写入脚本、README、日志、verdict、git commit 或论文。
- 删除当前文件中的 key **不等于吊销**，也不清除 git 历史。泄露后必须在 provider 后台轮换；需要清历史时单独评估 force-push 的协作影响。
- 发布前运行 secret diff 检查，不能只搜一种前缀。
- 旧结果、旧图、旧技术报告若不再描述当前任务，应删除或明确归档，不能继续留在论文里当成绩。

## 10. 测试与跑分纪律

每次修改至少运行：

```bash
python3 -m compileall -q bench */tests/verify
python3 -m unittest discover -s bench -p 'test_*.py'
python3 bench/build_paper_tables.py
python3 bench/plot_paper_pipeline.py
```

还要用 `--no-judge` 跑 24 题的 delivery/reward 通路，并检查 shared verifier 文件一致性。离线样例只能写“契约测试通过”，不能写成模型 benchmark 成绩。

新跑分必须保存：任务 commit、agent/judge 模型与端点、采样次数、原始 verdict、submission/rubric hash、成本、失败日志。文本 judge 与 agentic judge 若做消融，只能改变 judge 一个变量，不能同时改题面、reward 或采样数。

## 11. 论文规则

- 当前版本没有模型分数；摘要、表格、图和结论都不得出现旧 reward 数字。
- 论文使用 per-link ceiling、method floor、positive/open 双结果，不再使用 v5 单一 ceiling 或 negative split。
- 题库表由 `bench/build_paper_tables.py` 从 24 份 rubric 生成；流程图由 `bench/plot_paper_pipeline.py` 生成。
- `docs/paper.tex` 是可导入 Overleaf 的主文件，编译依赖保持相对路径；PDF 必须由当前源码重新生成。
