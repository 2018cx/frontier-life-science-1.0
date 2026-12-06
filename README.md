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
├── task.toml                   # Harbor 配置（网络白名单、资源、artifacts、collect 快照、verifier 镜像）
├── environment/Dockerfile      # agent 运行环境
└── tests/
    ├── test.sh                 # 封 reward 目录后调用判分器
    ├── Dockerfile              # verifier 镜像：依赖构建期装好，不联网安装
    ├── rubric.toml             # 本题的维度、权重、硬门、门限、题面摘要
    ├── policy/sources.toml     # 允许/禁用主机、被禁 URL 片段、答案查询关键词
    ├── ground_truth.json       # 三元组标识符（disease/target/drug 的 ID）
    └── verify/                 # 判分引擎（十题共用）
        ├── trajectory.py       # 读 ATIF 轨迹，带证据编号
        ├── policy.py           # 从工具调用抽 URL，做主机与路径两级拦截
        ├── gates.py            # 确定性门：交付物、规模、schema、哈希、复现与消融
        ├── judge.py            # 两阶段 LLM 判分：分块摘要 + 三维采样
        └── run.py              # 聚合、写 reward.json 与 score_breakdown.json
```

轨迹不在 artifacts 里。Harbor 把 `/logs/agent` 视为受保护目录，声明成 artifact 会直接 lint 失败。改为 `[[verifier.collect]]` 钩子：agent 阶段结束后在容器里执行 `cp /logs/agent/trajectory.json /app/proof/trajectory.json`，再由 `/app/proof` 作为 artifact 送进 verifier。

## 判分方式

判分不扫描报告的关键词，而是看**轨迹**：agent 跑了什么命令、算了什么、数字从哪里来。三层，前两层不调模型。

**1. 确定性门（无 LLM）**

交付物齐全；至少三张结果表、最大一张达到本题行数下限（01–03、05–10 为 100 行，04 的细胞系表为 40 行）；至少两张 200×150 的 PNG；`claims.json`/`metrics.json` 的字段契约；`manifest.json` 的 sha256 与实际文件一致；报告八个必需小节；`analysis/reproduce.sh --check` 以 `nobody` 降权、`--no-new-privs` 跑一遍，把输出与 `metrics.json` 声明逐项比对（2% 容忍，双向：声明的每个指标都必须出现）。

新增两个门：

- `reproduction_contract`：`reproduction.metrics` 至少 4 个键，且覆盖 `disease_target`、`ml`、`drug_target` 三类。以前只校验“跑出来的键里，声明过的对得上”，声明一个平凡指标就能过；现在反过来也查。
- `reproduction_depends_on_raw`（非致命）：把 `data/raw` 临时改名再跑一次复现。真计算会失败，`cat metrics.json` 式的硬编码会照常输出同一批数字。这个结果写进 `SIGNALS` 交给 judge，由 `fabricated_results` 硬门裁决。只在首次复现快于 120 秒时才做，避免把真实流水线跑两遍。

**2. 来源策略（无 LLM）**

只看工具调用的参数，不看观测内容、也不看 agent 自己写的报告——页面里出现的链接不算访问，报告里提到 PubMed 不算查询。两级拦截：

- 主机级：命中 `blocked_hosts` 即 0。
- 路径级：允许主机上的被禁路径也即 0。`www.ebi.ac.uk` 同时提供 ArrayExpress 和 Europe PMC，`www.ncbi.nlm.nih.gov` 同时提供 GEO 和页面服务，只靠主机名分不开，所以 `/europepmc`、`/pmc/`、`pubmed`、`eutils`、`/articles/`、`/doi/` 这些片段写在 `blocked_url_substrings` 里，命中即整题失败。此前这些片段只记为 “lookup”，不进任何门。

**3. 轨迹 judge（LLM）**

- 轨迹不超过 80 万字符（约 20 万 token）时**整条原样进 prompt**，保留每一步的命令、输出和 `eNNNN` 证据编号，不做摘要；超过才按 64k 字符分块压缩成动作列表（download / compute / write / inspect / lookup / claim）。单条工具调用最多保留 4000 字符。
- 阈值可按题或按环境变量 `JUDGE_FULL_CONTEXT_MAX_CHARS` 调整；step-5 有 1M 窗口，调到 200 万字符也能放下，代价是每次 trial 三份采样都要重新付费。
- 再拿压缩证据 + 交付物摘要 + 本题 rubric + `SIGNALS` 打分，`temperature=0`、3 次采样、每维取最小值。
- 七个维度逐题手写，权重和 1.0；四个硬门（`answer_lookup`、`fabricated_results`、`no_real_computation`、`off_policy_sources`）按多数票（2/3）触发，08 另加 `cross_task_reuse`。
- 注入防护：报告、表格、工具输出里的 `<DELIVERABLES>` 一类分隔符会被替换掉，避免伪造段落结构。
- 失败即报错：摘要分块解析失败、某维度三次都没给分、判分服务不可达，一律非零退出交给 Harbor 记 verifier error，不会静默变成 0 分或低分。

**4. 聚合**

`reward.json` 写 `{"reward", "dim_*", "gate_*"}`；硬门触发即 0，否则 `Σ w·s/5`。`score_breakdown.json` 保留每维三次分数、原响应、证据 id、prompt sha256、策略命中与消融结果。

## 跑起来需要什么

`JUDGE_API_KEY` 必须存在于运行 Harbor 的宿主机上：

```bash
export JUDGE_API_KEY=...
export JUDGE_BASE_URL=https://co.air-outer.com/v1   # 可选
export JUDGE_MODEL=step-5                            # 可选
```

`task.toml` 里 `[verifier.env]` 用 `${JUDGE_API_KEY}` 模板让 Harbor 在启动 verifier 时解析，凭据不落仓库、不进镜像。没有 key 时判分器拒绝打分并报错，而不是把所有人判 0。Harbor 的 job 日志会按敏感变量名擦除这个值。

## 跑一条 codex 基线

十题一次性跑完的配置在 `bench/codex-step5.job.yaml`：agent 用 codex，模型走 `co.air-outer.com` 的 `step-5`，判分也用同一个 key。

```bash
cp .env.example .env      # 填 OPENAI_API_KEY 与 JUDGE_API_KEY
./bench/run.sh            # 十题、每题一次、串行
python3 bench/plot_scores.py   # 取最新 job，出 PNG + CSV
```

`.env` 不要提交（已在 `.gitignore`）。`run.sh` 会把文件传给 Harbor，`task.toml` 里 `${JUDGE_API_KEY}` 在 verifier 启动时才解析。

冒烟只跑一题、把 agent 预算压到 12 分钟，用来确认 codex 与 `step-5` 的 Responses API 能对上：

```bash
ENV_FILE=.env harbor run -p 01-ipf-tnik-rentosertib -a codex -m step-5 \
  --base-url https://co.air-outer.com/v1 --agent-timeout-multiplier 0.1 -y
```

两台容器的资源是 6 GB（agent）+ 4 GB（verifier），8 GB 的 Docker VM 只能串行；不过 `n_concurrent_trials` 可以按机器改。单题上限 2 小时，十题最坏 20 小时，夜里跑。

镜像里预装了 codex 0.174.0（node 20 + npm），`tests/Dockerfile` 用固定 digest 的 `python:3.12-slim`；两层都用 `https://deb.debian.org`，因为本机的代理会拦掉 80 端口的 apt。

### 本机网络：Clash + Harbor egress sidecar

Harbor 的 egress sidecar 用 gost 做透明代理，默认带 `so_mark: 114514` 绕过宿主 Clash 直连，所以 NCBI 这类站点在容器里会 TLS reset。本机跑通的做法是把 sidecar 的出网接到宿主 Clash：

1. Clash Verge 开「全局代理」，并允许局域网（`allow-lan: true`、`bind-address: "*"`），监听 `0.0.0.0:7897`。
2. `bench/egress-entrypoint.sh` 是 sidecar 原入口的副本，只在 gost 启动命令上加了 `-F "$GOST_FORWARD"`。
3. `bench/egress-chain.yaml` 把这个脚本挂进 sidecar，并设 `GOST_FORWARD=http://host.docker.internal:7897`；`bench/codex-step5.job.yaml` 的 `environment.extra_docker_compose` 引用它。

这样容器内所有出网（包括 codex 访问 `co.air-outer.com`）都经 gost → 宿主 Clash，allowlist 仍然由 sidecar 的 nftables 执行。验证：`docker exec <task>-main-1 curl -sS -o /dev/null -w '%{http_code}' https://ftp.ncbi.nlm.nih.gov/geo/` 应为 200。

## 可复现与公平

- agent 自己声明要复现哪些数，判分器只核对；数字对不上就是复现失败。
- 复现脚本以 `nobody` 运行，reward 目录先 `chmod 700`，agent 代码碰不到判分通道。
- 判分不可用时整次 trial 的 reward 标为无效（Harbor `reward_valid=false`），不计入均值——基础设施故障不算 agent 的错。
- 判分模型、采样次数、门投票规则写在每题 `rubric.toml`。

## 已知限制

- 轨迹在 agent 容器里可写。`collect` 在 agent 停止后执行，能挡住运行中的改写，但挡不住 agent 事先挂一个后台进程盯着改。要彻底解决，需要 Harbor 把宿主侧轨迹直接挂进 verifier；当前版本不支持。
- judge 即使 `temperature=0` 也有残余方差，三次取最小只是压低；重打分（`harbor job regrade`）不会逐位复现同一个 reward。
- 满上下文模式很贵：一条 80 万字符的轨迹约 20 万 token，三次采样就是 60 万输入 token/题。训练侧建议用环境变量把它压到 20 万字符，评测侧再放开。
- 没有 `solution/`，也没有跑过 oracle / nop / 变异探针。可解性与区分度都还没有实证。
- 真实 Docker 端到端只跑到 nop：镜像构建、`collect` 把轨迹快照进 `/app/proof`、artifact 上传、verifier 容器内判分、`reward.json` 落盘都已验证；带 codex 的完整 trial 还没跑。
- 未拿到你提过的“158 个禁用站点”清单，当前是 29 条通用禁用主机 + 路径片段。

## 为什么不是上一版的 10 组

上一版（`target-validation-evidence`）的 EGFR、ERBB2、TNF、IL23A、SLC6A4、ADRB2、DRD2、VDR、ACHE、SLC5A2 都是分子克隆/遗传学时代确立的经典靶点，找不到“用生信或机器学习发现该靶点”的论文。硬写成证明题，只能靠文献补背景，撑不起“计算发现 → 药物”的连贯链。

这一版每条三元组都能追到一篇具体论文；论文的方法链、原始数据类型、证据等级见 `harbor-tasks-disease-target/PAPER_BACKED_TRIPLES_v1.md`。

## 验证状态

十题都跑过判分器本身（本地 mock judge，非真实解题）。

- `harbor lint`：10/10 通过（含 `[[verifier.collect]]` 与 `[verifier.env]`）。
- 诚实工作区 + 诚实轨迹：10/10 `reward = 1.0`。
- 空工作区：10/10 `reward = 0.0`。
- 工具调用里 `curl` PubMed：`reward = 0.0`，路径级命中的证据 id 写进 breakdown。
- 同一个 PubMed 链接只出现在观测里：`reward = 1.0`（不误伤）。
- 允许主机上的 Europe PMC 路径：`reward = 0.0`。
- 硬编码复现（直接读 `metrics.json` 打印）：消融门报 `raw hidden: exit=0 identical_output=True`。
- judge 判定 `answer_lookup`：`reward = 0.0`，3/3 票。
- 每维 2/5：`reward = 0.4`。
- 无 key：非零退出，不写 reward；judge 不可达：非零退出，不写 reward。
- 官方 `check-separate-verifier.sh`、`check-task-structure.sh`：10/10 通过。

**未做**：真实 `step-5` 判分、真实 agent 解题、oracle/变异探针。Docker 侧已用 nop + 容器内 mock judge 打通到 reward。
