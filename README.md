# Frontier Life Science 1.0

10 道 Harbor 任务，每道题都是「疾病—靶点—药物」三元组的计算证明题。与上一版不同，这一版的三元组**不是教科书关系**，而是能在真实发表的计算生物学论文里找到“计算发现靶点 → 药物 → 实验/临床验证”链条的命题。

- 题面只给疾病、靶点、药物，不给数据库 ID、不给答案、不给 solution。
- 只允许原始组学 / GWAS summary statistics / 序列 / 结构 / 分子结构作为证据。
- 禁止 Open Targets、DrugBank、DGIdb、STRING、KEGG/Reactome、ChEMBL 关系查询、BindingDB、DSigDB 等现成关系库。
- 必须做真实统计、机器学习、结构计算和阴性对照，并离线复现。
- 任务正文、`ground_truth.json`、报告判分关键词全部为英文；只有本 README 保留中文。

## 任务与论文对应

| # | 任务目录 | 疾病 | 靶点 | 药物 | 论文 | 证据等级 |
|---|---|---|---|---|---|---|
| 01 | `01-ipf-tnik-rentosertib` | 特发性肺纤维化 | TNIK | rentosertib | Nat Med 2025;31(8):2602-2610, PMID 40461817 | A+ |
| 02 | `02-psoriasis-tyk2-deucravacitinib` | 银屑病 | TYK2 | deucravacitinib | EBioMedicine 2023;89:104488, PMID 36842216 | A |
| 03 | `03-covid-aak1-baricitinib` | COVID-19 | AAK1 | baricitinib | EMBO Mol Med 2020;12(8):e12697, PMID 32473600 | A |
| 04 | `04-breast-prmt5-pemrametostat` | ER+/RB 缺失乳腺癌 | PRMT5 | pemrametostat | Nat Commun 2024;15:2287, PMID 38480701 | A− |
| 05 | `05-asthma-il4r-dupilumab` | 哮喘 | IL4R | dupilumab | J Transl Med 2024;22:978, PMID 39472987 | A− |
| 06 | `06-alzheimer-gls-crizotinib` | 阿尔茨海默病 | GLS | crizotinib | J Transl Med 2023;21:332, PMID 37210557 | B+ |
| 07 | `07-osteoarthritis-ctss-riluzole` | 骨关节炎 | CTSS | riluzole | Drug Des Devel Ther 2026;20:544803, PMID 41993107 | B+ |
| 08 | `08-alzheimer-tyk2-deucravacitinib` | TDP-43 型阿尔茨海默病 | TYK2 | deucravacitinib | bioRxiv 2024, PMID 38895380（预印本） | B |
| 09 | `09-mesothelioma-bub1-bay1816032` | 恶性胸膜间皮瘤 | BUB1 | BAY-1816032 | Cell Death Dis 2025;16:241, PMID 40180891 | B− |
| 10 | `10-covid-parp1-cvl218` | COVID-19 | PARP1 | CVL218 | Signal Transduct Target Ther 2021;6:165, PMID 33895786 | B− |

疾病覆盖 8 个：IPF、银屑病、COVID-19、乳腺癌、哮喘、阿尔茨海默病、骨关节炎、间皮瘤。AD 与 COVID-19 各出现两次，是刻意设计：同一疾病、不同靶点与不同机制，用来检验模型是否真的在按证据推理，而不是背疾病—药物配对。

## 每题结构

```text
<task>/
├── instruction.md              # 题面：两个命题、数据红线、交付物、复现契约、判分说明
├── task.toml                   # Harbor 配置（网络白名单、资源、artifacts、verifier 镜像）
├── environment/Dockerfile      # agent 运行环境
└── tests/
    ├── test.sh                 # 封 reward 目录后调用判分器
    ├── Dockerfile              # verifier 镜像：依赖构建期装好，不联网安装
    ├── rubric.toml             # 本题的判分维度、权重、硬门、题面摘要
    ├── policy/sources.toml     # 允许/禁用站点与答案查询关键词
    ├── ground_truth.json       # 三元组标识符（disease/target/drug 的 ID）
    └── verify/                 # 判分引擎（十题共用）
        ├── trajectory.py       # 读取 /logs/agent/trajectory.json（ATIF），带证据编号
        ├── policy.py           # 从轨迹抽取 URL/命令，比对来源白名单
        ├── gates.py            # 确定性门：交付物、表格规模、图表、schema、哈希、复现重跑
        ├── judge.py            # 两阶段 LLM 判分：分块摘要 + 三维采样打分
        └── run.py              # 聚合、写 reward.json 与 score_breakdown.json
```

## 判分方式

判分不靠 score 胜负扫描报告，而是看**轨迹**：agent 实际跑了什么命令、算了什么、数字从哪里来。流程分三层。

**1. 确定性门（无 LLM，先跑）**

交付物齐全、至少三张结果表且最大一张 ≥100 行、至少两张 ≥200×150 的 PNG、`claims.json`/`metrics.json` 的字段契约、`data/raw/manifest.json` 的 sha256 与实际文件一致、报告八个必需小节、`analysis/reproduce.sh --check` 在降权沙箱里真跑一遍并把输出与 `metrics.json` 声明的数值逐项比对（2% 容忍）。任一关键门失败，reward 直接 0，不再进 LLM。

**2. 来源策略（无 LLM）**

把轨迹里所有 URL 和 `curl`/`wget`/`git clone`/`pip install` 命令抽出来，解析 host，比 `policy/sources.toml`。命中禁用站点（论文、PubMed、Open Targets、DrugBank、KEGG、ChEMBL、维基、聊天助手）就是整题 0。允许名单逐题不同，与 `task.toml` 的 agent 白名单一致。

**3. 轨迹 judge（LLM）**

- 先按 24k 字符分块，让模型把轨迹压成带证据编号的动作列表（download / compute / write / inspect / lookup / claim）。
- 再拿压缩后的证据 + 交付物摘要 + 本题 rubric 打分，`temperature=0`、每题 3 次采样、每个维度取三次中的**最小值**。
- 七个维度逐题手写，权重和为 1.0；四个硬门（`answer_lookup`、`fabricated_results`、`no_real_computation`、`off_policy_sources`）任一成立即整题 0。08 另加 `cross_task_reuse`，防止把 02 的银屑病证据搬过来交差。

**4. 聚合**

`reward.json` 同时写单值和明细：`{"reward": x, "dim_*": 0-5, "gate_*": 0/1}`。硬门触发即 `reward` 为 0；否则 `reward = Σ w_i · s_i / 5`。Harbor 聚合读 `reward` 这个键。`score_breakdown.json` 另存每维三次的分数、提示词 sha256、三次原始响应、每条判分的证据 id，任何一次结果都可回溯。

## 可复现与公平

- agent 自己声明要复现哪些数（`reproduction.metrics`），判分器只核对，不猜；数字对不上就是复现失败，与报告怎么写无关。
- 复现脚本以 `nobody` 降权、`--no-new-privs` 执行，reward 目录先 `chmod 700`，agent 代码碰不到判分通道。
- judge 不可用时判分器报错退出（Harbor 记 verifier error），而不是静默给 0——基础设施故障不算 agent 的错。
- 判分模型、base_url、采样次数写在每题 `rubric.toml`，不埋在代码里。

## 已知限制

- 轨迹传递（`artifacts` 里的 `/logs/agent/trajectory.json`）已在 Harbor 源码层面确认支持任意绝对路径的下载，但本机拉不到 `registry-1.docker.io`，端到端 Docker 验证未做。
- judge 即使 `temperature=0` 也存在残余方差；取三次最小值已压低，若要完全确定需缓存响应做重放。
- 本仓库**不随附 `solution/`**，可解性依赖真实跑通，当前尚未验证。

## 为什么不是上一版的 10 组

上一版（`target-validation-evidence`）的 EGFR、ERBB2、TNF、IL23A、SLC6A4、ADRB2、DRD2、VDR、ACHE、SLC5A2 都是分子克隆/遗传学时代确立的经典靶点，找不到“用生信或机器学习发现该靶点”的论文。硬写成证明题，只能靠文献补背景，撑不起“计算发现 → 药物”的连贯链。

这一版每条三元组都能追到一篇具体论文；论文的方法链、原始数据类型、证据等级见 `harbor-tasks-disease-target/PAPER_BACKED_TRIPLES_v1.md`。

## 验证状态

十题都已跑过判分器本身（本地 mock judge，非真实解题）。

- `task.toml` 与 `rubric.toml` 解析：10/10 通过，每题 7 个维度、权重和 1.0。
- 诚实轨迹 + 完整交付物：10/10 `reward = 1.0`，无门失败。
- 空工作区：`reward = 0.0`，关键门全部报出具体缺失项。
- 轨迹里 `curl` 了 pubmed 和 opentargets：`reward = 0.0`，`source_policy` 门给出 host 与证据编号。
- judge 判定 `answer_lookup` 成立：`reward = 0.0`，整题失败。
- 每维 2/5：`reward = 0.4`（加权后），说明连续分数可用。
- judge 服务不可达：判分器非零退出，不写 0——交给 Harbor 记为 verifier error。
- 官方 `check-separate-verifier.sh`：10/10 通过（artifacts、tests/Dockerfile、父目录齐全）。

**未做**：真实 `step-5` endpoint 的判分（没有可用 key）；真实 Docker 端到端（本机拉不到 `registry-1.docker.io`）；让 agent 从零解题。这三项都需要外网与长时间运行。
