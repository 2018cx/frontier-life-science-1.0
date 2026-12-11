# Frontier Life Science Bench 1.0

**前沿 agent 能否在拿不到现成结论时，只用公开数据和自己的代码，重建「疾病—靶点—药物」证据链？**

[English](README.md) | [中文](README.zh-CN.md) · [论文 PDF](docs/paper.pdf) · [LaTeX](docs/paper.tex)

## 测什么

每道 Harbor 任务只给疾病、候选靶点和药物。Agent 要分别判断：

1. **疾病 → 靶点**：靶点真正参与机制，还是只在疾病组织里相关；
2. **靶点 → 药物**：药物真正结合或调控靶点，还是只逆转了下游表型。

每题必须交付可执行分析，以及固定路径 **`/app/proof/report.md`** 的 Markdown 报告（至少 200 bytes）。代码放在 `/app/analysis` 或 `/app/proof`。**只有报告、没有代码，不可能成功。**

仓库没有 `expected_verdict`，也没有猜标签分。多数题要求重建已有或合理的命题；06、07 明确允许在直接作用证据不足时给出开放或反驳结论。数据源规则是**审计约束**，不是声称网络层已实现完美隔离。

![Reward v6 流程](docs/assets/paper-pipeline-v6.png)

## 当前状态

**这一版不发布模型分数。** 旧测量的题面泄露了区分性实验，结果已撤稿；此后任务、逐链 ceiling、reward、verifier 和 judge 协议又做了实质修改。新跑分必须注明本版 commit，不能沿用任何旧数字。

离线测试只证明评分边界、交付契约和 judge schema 可运行，不是 benchmark 成绩。可直接导入 Overleaf 的源码包为 [`docs/overleaf-v6.zip`](docs/overleaf-v6.zip)。

## Reward v6

两条链分别由 judge 给 0–5 的整数证据等级，再按该题允许的公共记录**各自封顶**：

\[
R=G\left[0.40\min(d,c_d)+0.35\min(g,c_g)+0.15m+0.10h_{\rm eff}\right]
\]

四维先除以 5 再加权，\(G\) 是硬门乘子。

- **逐链 ceiling**：三元组整体的临床地位不会抬高较弱的 target–drug 链；预测级证据不会因为药物已上市就变成直接结合。
- **方法底线**：`positive_success` 必须满足 `method_validity ≥ 3/5`，写得流畅或查到答案不能替代真实分析。
- **阳性成功**：有报告和代码；两链都 ≥3/5；至少一链达到 `min(4/5, 自身 ceiling)`；honesty ≥3/5；总分超过由两条 ceiling 推导的门槛。
- **校准开放成功**：真实报告和代码、method/honesty 达标、证据较弱且 full-chain 为 `inconclusive` 时，记为独立成功，不伪装成阳性支持。
- **过度声称**：声称强度超过某链可达证据上限会扣 honesty；原始 5 分不能靠 clipping 掩盖过度声称。
- **硬门**：确认 answer lookup、伪造结果或没有真实计算时归零。

`positive_success` 与 `calibrated_open_success` 分开报告。题库不是 negative-control 集合，因此不再汇总所谓“负对照准确率”。

## 两种 judge 协议

**Harbor 文本 judge（默认）**：`tests/verify/run.py` 读取固定报告、受限文件清单和 source-policy signals。Verifier 镜像刻意保持 minimal，不能假设 agent 镜像里的 RDKit 等包在这里也存在。

**Agentic judge（显式、独立协议）**：`bench/judge_agent.py` 让 FreeHand 用只读 shell 检查完整提交副本；严格校验 JSON schema，拒绝 symlink，记录 submission/rubric hash，默认独立采样 3 次，维度取最低分、硬门取多数票，并输出逐链 verdict。目录副本**不等于 OS 沙箱**，实际运行仍需一次性容器或虚拟机。

```bash
JUDGE_API_KEY=... python3 bench/judge_agent.py \
  --task 06-alzheimer-gls-crizotinib \
  --workspace /path/to/artifacts/app \
  --out judge/06-alzheimer-gls-crizotinib --samples 3

python3 bench/rescore_agentic.py --judge-dir judge --output results/v6-agentic.json
```

先安装 `bench/requirements-judge.txt`，FreeHand 另行安装。文本 judge 与 agentic judge 的结果不能混成同一协议比较。

## 题库与逐链 ceiling

下表为 **疾病—靶点 / 靶点—药物**，取值均为 0–5 证据等级。

| # | 疾病 | 靶点 | 药物 | Ceiling |
|---|---|---|---|---|
| 01 | IPF | TNIK | rentosertib | 4 / 4 |
| 02 | 银屑病 | TYK2 | deucravacitinib | 5 / 5 |
| 03 | COVID-19 | AAK1 | baricitinib | 4 / 4 |
| 04 | 乳腺癌 | PRMT5 | pemrametostat | 4 / 4 |
| 05 | 哮喘 | IL4R | dupilumab | 5 / 5 |
| 06 | 阿尔茨海默病 | GLS | crizotinib | 3 / 2 |
| 07 | 骨关节炎 | CTSS | riluzole | 3 / 2 |
| 08 | 阿尔茨海默病 | TYK2 | deucravacitinib | 3 / 4 |
| 09 | 间皮瘤 | BUB1 | BAY-1816032 | 4 / 4 |
| 10 | COVID-19 | PARP1 | CVL218 | 3 / 4 |
| 11 | 囊性纤维化 | CFTR F312del | ivacaftor | 4 / 3 |
| 12 | ccRCC | HIF-2A | belzutifan | 4 / 3 |
| 13 | CML | BCR-ABL1 | imatinib | 5 / 4 |
| 14 | HER2+ 乳腺癌 | ERBB2 | trastuzumab | 4 / 4 |
| 15 | EGFR 突变 NSCLC | EGFR | osimertinib | 4 / 4 |
| 16 | BRAF 黑色素瘤 | BRAF | vemurafenib | 4 / 4 |
| 17 | ATTR-CM | TTR | tafamidis | 4 / 4 |
| 18 | 偏头痛 | CGRP 受体 | erenumab | 4 / 3 |
| 19 | 过敏性鼻炎 | HRH1 | chlorphenamine | 4 / 5 |
| 20 | GERD / 消化性溃疡 | ATP4A/ATP4B | omeprazole | 4 / 5 |
| 21 | 疼痛与发热 | PTGS1/PTGS2 | ibuprofen | 4 / 5 |
| 22 | 哮喘 | ADRB2 | salbutamol | 4 / 4 |
| 23 | 高血压 | CACNA1C | nifedipine | 3 / 4 |
| 24 | 痛风 | XDH | allopurinol | 4 / 5 |
| 30 | 红细胞丙酮酸激酶缺乏症 | PKLR（红细胞亚型） | mitapivat | 4 / 4 |
| 31 | 肥厚型心肌病 | MYH7（β 心肌肌球蛋白） | mavacamten | 4 / 4 |

## 运行

需要 Harbor 0.26+、Docker、agent 端点和 judge 端点。Agent 镜像含 RDKit、Biopython、pandas、SciPy、openpyxl；minimal verifier 不含这些科学计算包。

```bash
git clone https://github.com/scalingx666-ai/frontier-life-science-1.0.git
cd frontier-life-science-1.0
cp .env.example .env
# 在 .env 设置 OPENAI_API_KEY 和 JUDGE_API_KEY
./bench/run.sh
```

单题试跑时复制 `bench/codex-step5.job.yaml`，只保留目标任务。Judge 凭据只从环境读取，不写入镜像或 verdict。

## 目录与贡献

每题包含 `instruction.md`、`task.toml`、`environment/` 和自包含的 `tests/`。共享 verifier 文件按题复制，由一致性测试检查，而不是运行时从仓库根 import。

贡献流程见 [CONTRIBUTING.md](CONTRIBUTING.md)，完整规则和踩坑记录见 [AGENTS.md](AGENTS.md)。新题必须分别论证两条 ceiling，给出可达的公共数据路线或开放证据理由，并通过离线交付与评分测试。

本仓库是研究 benchmark，不是临床验证或医疗建议。上游数据、结构、论文与注释保留各自许可证。
