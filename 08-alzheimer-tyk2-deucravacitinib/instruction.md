# 计算证明题 08：TYK2 是否是 TDP-43 型阿尔茨海默病的干扰素通路靶点，deucravacitinib 是否选择性抑制 TYK2

你已知一个待验证的生物学命题，不是要你去“查到这个命题”：

- 疾病：阿尔茨海默病（Alzheimer disease，AD），具体为伴 TDP-43 包涵体的亚型。
- 靶点：TYK2（tyrosine kinase 2）。
- 药物：deucravacitinib。

请把命题拆成两个可检验的证明题，并从原始数据出发独立论证：

1. **疾病—靶点命题**：在 TDP-43 病理阳性的 AD 脑组织中，I 型干扰素–TYK2 通路是否被特异性激活，并且这种激活在 TDP-43 阴性病例中不成立。
2. **药物—靶点命题**：deucravacitinib 是否通过结合 TYK2 的 JH2 假激酶结构域实现选择性抑制，而不是泛 JAK 抑制。

这是一道科学证明题，不预设你必须得到阳性结论。证据不足时允许 `inconclusive`，但必须说明缺口；不得为了迎合题目而编造分层差异或结合能力。**本命题的证据等级低于经典遗传学命题，报告必须明确标注这一点。**

## 一、数据使用红线

**只允许使用原始或近原始分子数据作为证据**：

- ROSMAP/MSBB 的 AD 脑原始表达矩阵、TDP-43 病理注释、Braak/CERAD 分期；
- GEO 的 AD 脑单细胞/单核原始 counts；
- 公开 CRISPR 筛选原始计数矩阵（如 GEO 中的神经细胞存活筛选）；
- GTEx 脑组织原始表达；
- UniProt/Ensembl 的序列与基因组坐标；
- RCSB PDB/PDBe/AlphaFold DB 的 TYK2 JH2 与 JAK1/2/3 结构；
- PubChem 的药物身份记录与原始 SDF/MOL 结构；
- 你自己基于上述数据做的分层差异表达、通路评分、CRISPR 分析与对接/分子动力学。

**禁止把以下现成关联答案当作证据**：Open Targets、DrugBank、DGIdb、STRING、KEGG/Reactome、ChEMBL mechanism/target/activity、BindingDB，任何“某药治某病/作用于某靶点”的网页、API 或综述。文献只能帮助理解背景。

网络按白名单开放。所有下载必须保存到 `data/raw/`，并在 `data/raw/manifest.json` 记录 `path`、`url`、`retrieved_at`、`bytes`、`sha256`、`dataset_id` 和 `data_kind`；`url` 必须是 https。`data_kind` 只能取：`raw_counts`、`raw_microarray`、`mutation`、`copy_number`、`single_cell`、`proteomics`、`crispr_screen`、`gwas_summary`、`pqtl_summary`、`perturbation_screen`、`differential_expression`、`protein_sequence`、`protein_structure`、`compound_structure`、`complex_structure`、`antibody_sequence`、`metadata`、`phenotype`。至少两个不同 `dataset_id` 必须属于组学数据；药物结构条目的 `dataset_id` 或 `url` 必须能对应到目标 PubChem CID（抗体题用 `antibody_sequence`）。不得只保存处理后矩阵而丢弃原始 counts/坐标/结构。

## 二、疾病—靶点证明要求

至少使用 **两个独立数据集**：一个带 TDP-43 病理注释的脑队列、一个独立脑队列或单细胞数据，并至少一个 CRISPR 或扰动数据。

至少完成以下三类分析：

1. **分层差异与通路分析**：按 TDP-43 病理分层，检验 I 型干扰素基因集与 TYK2 的表达；报告各组样本量、效应量、p 值与多重校正；必须报告 TDP-43 阴性层的对照结果。
2. **单细胞定位**：在独立单细胞数据中检验 TYK2/IFN 通路主要落在哪类细胞（神经元、小胶质、星形胶质）；不能只看 bulk。
3. **可解释机器学习**：用脑组织特征预测 TDP-43 病理状态，使用分组交叉验证或独立队列，报告基线、AUC、置换检验与 TYK2/IFN 特征重要性。

必须包含阴性对照和反证测试：至少一个与干扰素无关的激酶、随机基因集或打乱标签的模型；检查结果是否由脑区、年龄、性别、批次、RNA 质量或细胞组成造成。必须把 CRISPR 结果当作 **实验筛选证据**，不能写成“计算发现”。

## 三、药物—靶点证明要求

从 UniProt 获取人类 TYK2 序列，从 RCSB/AlphaFold 获取 JH2 结构域与 JAK1/2/3 同源结构，从 PubChem 获取 deucravacitinib 结构。然后至少完成两项独立计算：

1. JH2 变构口袋定义、对接或等价的三维相互作用打分；
2. 关键残基、接触距离、氢键/疏水接触或分子动力学/自由能分析；
3. 与 JAK1/2/3 的同一口袋做选择性比较，报告靶点分数与至少 3 个阴性对照，并做置换或非参数检验；
4. 若使用机器学习/深度学习结合预测，必须提供训练数据来源、划分方式、阴性样本、独立测试和置信度。

TYK2 JH2 是假激酶结构域，deucravacitinib 不是 ATP 竞争型抑制剂。必须讨论这一机制差异；如果只做 ATP 口袋对接，不能声称已经证明选择性。

## 四、必须交付

```text
proof/claims.json
proof/metrics.json
proof/report.md
data/raw/manifest.json
data/raw/...
analysis/reproduce.py
analysis/reproduce.sh        # 支持 bash analysis/reproduce.sh --check
analysis/requirements.txt
analysis/tables/*.tsv        # 至少 3 张真实结果表
analysis/figures/*.png       # 至少 2 张由代码生成的图
analysis/logs/run.log
```

`claims.json` 至少包含 `task_id`、`resolved_ids`、`claims.disease_target`、`claims.drug_target`、`evidence`、`falsification`、`caveats`。`metrics.json` 必须包含 `disease_target`、`ml`、`drug_target`、`reproduction` 四个部分；`drug_target` 必须声明 `score_direction`、靶点分数和至少 3 个阴性对照分数。

`analysis/reproduce.sh --check` 必须在不联网的情况下，从 `data/raw/` 重新计算关键指标并生成 `analysis/tables/reproduction_check.tsv`；verifier 会实际运行它。

## 五、报告与评分

报告必须分别回答两个命题，给出支持、反对和不确定证据；所有数字都要指向具体表格和原始文件。最终结论要区分“病理分层相关”“通路因果假设”和“药物直接结合”三个层级。必须明确写出证据等级（本命题目前主要基于预印本级证据）、TDP-43 亚型只占 AD 一部分，以及 deucravacitinib 尚未在 AD 中验证。

Verifier 使用 rubric 检查：交付结构、原始数据哈希与来源政策、真实计算与离线复现、标识符和结论一致性、阴性对照与科学严谨性。任务不提供 solution 或参考数值。
