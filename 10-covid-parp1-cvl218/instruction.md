# 计算证明题 10：PARP1 是否是 COVID-19 的可干预宿主靶点，CVL218 是否能抑制 PARP1

你已知一个待验证的生物学命题，不是要你去“查到这个命题”：

- 疾病：COVID-19（coronavirus disease 2019）。
- 靶点：PARP1（poly(ADP-ribose) polymerase 1）。
- 药物：CVL218。

请把命题拆成两个可检验的证明题，并从原始数据出发独立论证：

1. **疾病—靶点命题**：PARP1 及其介导的 PAR 化/细胞死亡通路是否在 SARS-CoV-2 感染中被激活，并且与先天免疫（innate immunity）、炎症反应和疾病严重度相关，而不仅仅是泛化的应激反应。
2. **药物—靶点命题**：CVL218 是否能与人类 PARP1 的催化结构域直接结合，并产生可解释的催化抑制作用。

这是一道科学证明题，不预设你必须得到阳性结论。证据不足时允许 `inconclusive`，但必须说明缺口；不得为了迎合题目而编造显著性、机制或结合能力。**CVL218 处于早期临床阶段，报告必须明确这一点。**

## 一、数据使用红线

**只允许使用原始或近原始分子数据作为证据**：

- GEO/ArrayExpress/SRA/ENA 的 COVID-19 患者呼吸道、PBMC 原始转录组与单细胞 counts；
- 体外 SARS-CoV-2 感染模型的原始表达数据；
- GTEx、ENCODE 的肺与免疫细胞原始组学；
- UniProt/Ensembl 的序列与基因组坐标；
- RCSB PDB/PDBe/AlphaFold DB 的 PARP1 催化结构域与 SARS-CoV-2 核衣壳（nucleocapsid，N）蛋白结构；
- PubChem 的药物身份记录与原始 SDF/MOL 结构；
- 你自己基于上述数据做的差异表达、通路评分、对接/分子动力学与统计检验。

**禁止把以下现成关联答案当作证据**：Open Targets、DrugBank、DGIdb、STRING、KEGG/Reactome、ChEMBL mechanism/target/activity、BindingDB，任何“某药治某病/作用于某靶点”的网页、API 或综述。文献只能帮助理解背景。

网络按白名单开放。所有下载必须保存到 `data/raw/`，并在 `data/raw/manifest.json` 记录 `path`、`url`、`retrieved_at`、`bytes`、`sha256`、`dataset_id` 和 `data_kind`；`url` 必须是 https。`data_kind` 只能取：`raw_counts`、`raw_microarray`、`mutation`、`copy_number`、`single_cell`、`proteomics`、`crispr_screen`、`gwas_summary`、`pqtl_summary`、`perturbation_screen`、`differential_expression`、`protein_sequence`、`protein_structure`、`compound_structure`、`complex_structure`、`antibody_sequence`、`metadata`、`phenotype`。至少两个不同 `dataset_id` 必须属于组学数据；药物结构条目的 `dataset_id` 或 `url` 必须能对应到目标 PubChem CID（抗体题用 `antibody_sequence`）。不得只保存处理后矩阵而丢弃原始 counts/坐标/结构。

## 二、疾病—靶点证明要求

至少使用 **两个独立数据集**：一个 COVID-19 患者队列、一个独立的感染模型或细胞类型数据。

至少完成以下三类分析：

1. **原始组学统计**：在原始 counts 上做质控、归一化与差异表达；报告样本量、检验方法、效应量、p 值与多重校正；重点检查 PARP1、PAR 化相关基因与细胞死亡/炎症通路的方向。
2. **正交证据**：在第二个数据集中验证方向，例如单细胞中 PARP1 的细胞类型定位、感染时序或独立队列的蛋白/修饰证据。不能把同一批样本换一种归一化当成独立验证。
3. **可解释机器学习**：在原始组学特征上训练至少一个模型，使用分组/嵌套交叉验证或独立验证集，报告基线、AUC/PR-AUC、置换检验与 PARP1 通路重要性。

必须包含阴性对照和反证测试：至少一个与 PARP 无关的 DNA 修复酶、随机基因集或打乱标签的模型；检查结果是否由疾病严重度、采样部位、批次或治疗背景造成。必须区分 **PARP1 表达变化** 与 **PARP1 催化活性/PAR 化水平变化**。

## 三、药物—靶点证明要求

从 UniProt 获取人类 PARP1 序列，从 RCSB/AlphaFold 获取催化结构域（优先使用与抑制剂共结晶的结构），从 PubChem 获取 CVL218 结构。然后至少完成两项独立计算：

1. NAD+ 结合口袋定义、对接或等价的三维相互作用打分；
2. 关键残基、接触距离、氢键/疏水接触或分子动力学/自由能分析；
3. 与 PARP2、PARP3 及其他 NAD+ 结合酶、至少 3 个阴性配体做选择性比较，报告分布并做置换或非参数检验；
4. 若论文/数据提示 CVL218 还结合 SARS-CoV-2 N 蛋白，必须把这条机制单独建模并与 PARP1 机制并列报告，不能混为一谈。

PARP1 抑制与 N 蛋白结合是两条不同机制。必须讨论 CVL218 的早期临床状态，以及“体外抑制病毒复制”与“人体疗效”之间的差距。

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

报告必须分别回答两个命题，给出支持、反对和不确定证据；所有数字都要指向具体表格和原始文件。最终结论要区分“通路相关”“宿主依赖假设”和“药物直接结合”三个层级。必须讨论 PARP1 与 N 蛋白两条机制的独立性、疾病严重度混杂，以及 CVL218 的临床阶段。

Verifier 使用 rubric 检查：交付结构、原始数据哈希与来源政策、真实计算与离线复现、标识符和结论一致性、阴性对照与科学严谨性。任务不提供 solution 或参考数值。
