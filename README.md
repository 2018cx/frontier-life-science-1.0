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
├── instruction.md              # 题面：两个命题、数据红线、交付物、评分维度
├── task.toml                   # Harbor 配置（网络白名单、资源、verifier 镜像）
├── environment/Dockerfile      # agent 运行环境
└── tests/
    ├── test.sh                 # 调 rewardkit
    ├── common.py               # 共用的 manifest/哈希/禁用源检查
    ├── reward.toml             # 根级 all-pass 聚合
    ├── ground_truth.json       # 正确答案：ID、可接受结论、任务特定概念
    ├── structure/              # 交付结构完整性
    ├── provenance/             # 原始数据哈希与来源政策
    ├── computation/            # 真实计算与离线复现
    ├── claims/                 # 标识符、结论方向、证据指向
    ├── rigor/                  # 阴性对照、正交证据、局限性
    └── judge/                  # 可选 LLM judge：报告论证是否由证据支撑
```

判分维度：`structure`（all-pass）、`provenance`（all-pass）、`computation`（threshold 0.85）、`claims`（all-pass）、`rigor`（threshold 0.80）、`judge`（all-pass，默认跳过），根级 `all-pass`。

## LLM judge（可选）

确定性 rubric 只能检查“该交的东西交了、数字对得上、有对照”，不能判断生物学论证是否真的成立。`tests/judge/` 补这一层，但默认关闭，保证离线可复现。

- 启用方式：设置 `JUDGE_API_KEY`；或显式设置 `JUDGE_ENABLED=1`。未设置时 judge 维度直接跳过并记 1.0。
- 连接参数：`JUDGE_BASE_URL` 默认 `https://co.air-outer.com/v1`，`JUDGE_MODEL` 默认 `step-5`，均可用环境变量覆盖。
- 判定逻辑：每份报告采样 2 次（`temperature=0`），要求两次都 `score >= 4`、`verdict = pass`、引用至少 2 个真实 evidence id，且 JSON 结构合法。任一次不满足即该维度 0 分。
- 失败策略：API 连续 3 次失败会判 judge 维度 0 分（fail-closed），不会静默放行。
- 安全：密钥只从环境变量读，不写入仓库；报告中的指令性文本会被分隔符包裹并要求 judge 忽略，降低 prompt injection 风险。
- 成本：每题每次判分 2 次调用，输入包含 claims、metrics、表格摘要和报告正文（截断到 16000 字符）。

## 为什么不是上一版的 10 组

上一版（`target-validation-evidence`）的 EGFR、ERBB2、TNF、IL23A、SLC6A4、ADRB2、DRD2、VDR、ACHE、SLC5A2 都是分子克隆/遗传学时代确立的经典靶点，找不到“用生信或机器学习发现该靶点”的论文。硬写成证明题，只能靠文献补背景，撑不起“计算发现 → 药物”的连贯链。

这一版每条三元组都能追到一篇具体论文；论文的方法链、原始数据类型、证据等级见 `harbor-tasks-disease-target/PAPER_BACKED_TRIPLES_v1.md`。

## 验证状态

- `harbor lint`：10/10 通过。
- `TaskConfig.model_validate_toml`：10/10 通过。
- rewardkit 空工作区：10/10 得 0.0，无异常。
- rewardkit 完整英文样例：01（小分子题）与 05（抗体题）均得 1.0，六个维度全部满分；样例只用于验证判分器，不作为参考答案分发。
- judge 维度：用本地 mock OpenAI 兼容服务验证了三条路径——未启用时跳过且不改变分数、返回 `score=5/pass` 时通过、返回 `score=2/fail` 时整题 0.0。
- 未做：用真实 `step-5` endpoint 跑 judge（没有可用 key）；端到端真实解题（让 agent 从零下载组学数据并完成 10 题）。这两步都依赖外网与较长运行时间，当前仓库不附带 solution。
