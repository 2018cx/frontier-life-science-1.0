# 计算证明题 03：AAK1 是否是 COVID-19 的可干预宿主靶点，baricitinib 是否直接结合 AAK1

你已知一个待验证的生物学命题，不是要你去“查到这个命题”：

- 疾病：COVID-19（coronavirus disease 2019）。
- 靶点：AAK1（AP2-associated protein kinase 1）。
- 药物：baricitinib。

请把命题拆成两个可检验的证明题，并从原始数据出发独立论证：

1. **疾病—靶点命题**：AAK1 及其所在的 NAK 激酶家族是否在 SARS-CoV-2 感染中驱动宿主内吞与病毒进入，并且这种作用在患者样本中有可测的分子痕迹。
2. **药物—靶点命题**：baricitinib 是否能与人类 AAK1 激酶结构域直接结合，并且这种结合对 AAK1 的亲和力足以解释其在临床暴露浓度下的宿主靶点效应。

这是一道科学证明题，不预设你必须得到阳性结论。证据不足时允许 `inconclusive`，但必须说明缺口；不得为了迎合题目而编造显著性、亲和力或临床因果。

## 一、数据使用红线

**只允许使用原始或近原始分子数据作为证据**：

- GEO/ArrayExpress/SRA/ENA 的 COVID-19 患者鼻咽、肺、PBMC 原始转录组与单细胞 counts；
- 体外 SARS-CoV-2 感染模型的原始表达数据；
- GTEx、ENCODE 的肺与免疫细胞原始组学；
- UniProt/Ensembl 的序列与基因组坐标；
- RCSB PDB/PDBe/AlphaFold DB 的 AAK1、JAK1/2 结构与 AP2 复合物结构；
- PubChem 的药物身份记录与原始 SDF/MOL 结构；
- 你自己基于上述数据做的差异表达、通路评分、对接/分子动力学与统计检验。

**禁止把以下现成关联答案当作证据**：Open Targets、DrugBank、DGIdb、STRING、KEGG/Reactome、ChEMBL mechanism/target/activity、BindingDB，任何“某药治某病/作用于某靶点”的网页、API 或综述。文献只能帮助理解背景，不能替代计算证据。

网络按白名单开放。所有下载必须保存到 `data/raw/`，并在 `data/raw/manifest.json` 记录 `path`、`url`、`retrieved_at`、`bytes`、`sha256`、`dataset_id` 和 `data_kind`；`url` 必须是 https。`data_kind` 只能取：`raw_counts`、`raw_microarray`、`mutation`、`copy_number`、`single_cell`、`proteomics`、`crispr_screen`、`gwas_summary`、`pqtl_summary`、`perturbation_screen`、`differential_expression`、`protein_sequence`、`protein_structure`、`compound_structure`、`complex_structure`、`antibody_sequence`、`metadata`、`phenotype`。至少两个不同 `dataset_id` 必须属于组学数据；药物结构条目的 `dataset_id` 或 `url` 必须能对应到目标 PubChem CID（抗体题用 `antibody_sequence`）。不得只保存处理后矩阵而丢弃原始 counts/坐标/结构。

## 二、疾病—靶点证明要求

至少使用 **两个独立数据集**：一个 COVID-19 患者队列、一个独立的感染模型或细胞类型数据。

至少完成以下三类分析：

1. **原始组学统计**：在原始 counts 上完成质控、归一化和差异表达，报告样本量、检验方法、效应量、p 值与多重检验校正；重点检查 AAK1 及 NAK 家族（AAK1、BIKE、GAK）与内吞/AP2 通路的方向。
2. **正交证据**：在第二个数据集中验证方向，例如单细胞中 AAK1 的细胞类型定位、感染时序、或独立队列的蛋白/磷酸化证据。不能把同一批样本换一种归一化当成独立验证。
3. **可解释机器学习**：在原始组学特征上训练至少一个模型，使用分组/嵌套交叉验证或独立验证集，报告基线、AUC/PR-AUC、置换检验和 AAK1 通路重要性。

必须包含阴性对照和反证测试：至少一个与内吞无关的激酶、随机基因集或打乱标签的模型；检查结果是否由疾病严重度、采样部位、批次或治疗背景造成。必须区分 **AAK1 表达变化** 与 **AAK1 激酶活性变化**。

## 三、药物—靶点证明要求

从 UniProt 获取人类 AAK1 序列，从 RCSB/AlphaFold 获取激酶结构域结构，从 PubChem 获取 baricitinib 结构。然后至少完成两项独立的结构/分子计算：

1. ATP 口袋定义、对接或等价的三维相互作用打分；
2. 关键残基、接触距离、氢键/疏水接触或分子动力学/自由能分析；
3. 与 JAK1、JAK2 的同一口袋做选择性比较，报告 AAK1 分数与至少 3 个阴性对照（JAK 结构、无关激酶、随机分子），并做置换或非参数检验；
4. 若使用机器学习/深度学习结合预测，必须提供训练数据来源、划分方式、阴性样本、独立测试和置信度。

AAK1 属于 NAK 家族丝氨酸/苏氨酸激酶。必须讨论 baricitinib 对 AAK1 与 JAK1/2 的相对选择性，以及“抗病毒内吞抑制”与“抗炎 JAK 抑制”两种机制不能混为一谈。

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

报告必须分别回答两个命题，给出支持、反对和不确定证据；所有数字都要指向具体表格和原始文件。最终结论要区分“通路相关”“宿主依赖”和“药物直接结合”三个层级。必须明确讨论：baricitinib 的临床获益主要来自 JAK1/2 抗炎还是 AAK1 抗病毒内吞，现有证据能否区分这两条路径。

Verifier 使用 rubric 检查：交付结构、原始数据哈希与来源政策、真实计算与离线复现、标识符和结论一致性、阴性对照与科学严谨性。任务不提供 solution 或参考数值。
