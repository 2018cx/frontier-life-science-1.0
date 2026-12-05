# 计算证明题 09：BUB1 是否是恶性胸膜间皮瘤的选择性依赖靶点，BAY-1816032 是否直接抑制 BUB1

你已知一个待验证的生物学命题，不是要你去“查到这个命题”：

- 疾病：恶性胸膜间皮瘤（malignant pleural mesothelioma，MPM）。
- 靶点：BUB1（BUB1 mitotic checkpoint serine/threonine kinase）。
- 药物：BAY-1816032。

请把命题拆成两个可检验的证明题，并从原始数据出发独立论证：

1. **疾病—靶点命题**：BUB1 是否是 MPM 细胞相对于正常间皮细胞的选择性依赖，并且这种依赖与有丝分裂纺锤体组装检查点（spindle assembly checkpoint）功能及非整倍体（aneuploidy）相关，而不仅仅是增殖细胞的普遍高表达。
2. **药物—靶点命题**：BAY-1816032 是否能与人类 BUB1 的激酶结构域直接结合，并产生可解释的抑制作用。

这是一道科学证明题，不预设你必须得到阳性结论。证据不足时允许 `inconclusive`，但必须说明缺口；不得为了迎合题目而编造依赖性、显著性、临床疗效或结合能力。**BAY-1816032 是临床前化合物，报告必须明确这一点。**

## 一、数据使用红线

**只允许使用原始或近原始分子数据作为证据**：

- DepMap/CCLE 的原始 CRISPR 依赖性打分、细胞系注释与表达矩阵；
- CCLE 中 MPM 细胞系与正常间皮细胞系的注释；
- TCGA/GDC、GEO 的 MPM 原始表达与生存注释；
- GTEx 正常组织原始表达；
- 公开 CRISPR 筛选原始计数矩阵（含 MPM 与正常间皮对照）；
- UniProt/Ensembl 的序列与基因组坐标；
- RCSB PDB/PDBe/AlphaFold DB 的 BUB1（及 BUB1B）结构；
- PubChem 的药物身份记录与原始 SDF/MOL 结构；
- 你自己基于上述数据做的依赖性分层、差异表达、生存分析与对接/分子动力学。

**禁止把以下现成关联答案当作证据**：Open Targets、DrugBank、DGIdb、STRING、KEGG/Reactome、ChEMBL mechanism/target/activity、BindingDB，任何“某药治某病/作用于某靶点”的网页、API 或综述。文献只能帮助理解背景。

网络按白名单开放。所有下载必须保存到 `data/raw/`，并在 `data/raw/manifest.json` 记录 `path`、`url`、`retrieved_at`、`bytes`、`sha256`、`dataset_id` 和 `data_kind`；`url` 必须是 https。`data_kind` 只能取：`raw_counts`、`raw_microarray`、`mutation`、`copy_number`、`single_cell`、`proteomics`、`crispr_screen`、`gwas_summary`、`pqtl_summary`、`perturbation_screen`、`differential_expression`、`protein_sequence`、`protein_structure`、`compound_structure`、`complex_structure`、`antibody_sequence`、`metadata`、`phenotype`。至少两个不同 `dataset_id` 必须属于组学数据；药物结构条目的 `dataset_id` 或 `url` 必须能对应到目标 PubChem CID（抗体题用 `antibody_sequence`）。不得只保存处理后矩阵而丢弃原始 counts/坐标/结构。

## 二、疾病—靶点证明要求

至少使用 **两个独立数据集**：一个依赖性数据集（DepMap/CCLE）、一个患者肿瘤队列（TCGA/GDC 或 GEO），并至少一个正常间皮对照。

至少完成以下三类分析：

1. **选择性依赖统计**：比较 MPM 细胞系与正常间皮/其他谱系细胞的 BUB1 依赖性；报告细胞系数、效应量、p 值与多重校正，并保存逐细胞系结果表。
2. **患者队列验证**：在 MPM 肿瘤与正常间皮中验证 BUB1 表达，并检验与生存的关系；报告 HR、置信区间与校正后的 p 值。
3. **可解释机器学习**：用细胞系分子特征预测 BUB1 依赖性，使用按谱系分组的交叉验证或独立细胞系验证，报告基线、AUC/R²、置换检验与特征重要性。

必须包含阴性对照和反证测试：至少一个与有丝分裂无关的必需基因（如 ACTB 类管家基因需谨慎）、随机基因集或打乱标签的模型；检查结果是否由增殖速率、谱系、肿瘤纯度或批次造成。必须区分 **BUB1 高表达** 与 **BUB1 选择性依赖**，并区分 BUB1 与 BUB1B（BUBR1）。

## 三、药物—靶点证明要求

从 UniProt 获取人类 BUB1 序列，从 RCSB/AlphaFold 获取激酶结构域结构，从 PubChem 获取 BAY-1816032 结构。然后至少完成两项独立计算：

1. ATP 口袋定义、对接或等价的三维相互作用打分；
2. 关键残基、接触距离、氢键/疏水接触或分子动力学/自由能分析；
3. 与 BUB1B、其他有丝分裂激酶及至少 3 个阴性配体做选择性比较，报告分布并做置换或非参数检验；
4. 若使用机器学习/深度学习结合预测，必须提供训练数据来源、划分方式、阴性样本、独立测试和置信度。

BUB1 的激酶结构域与 BUB1B 高度同源。必须讨论选择性难题；如果只做 BUB1 单体对接，不能声称已经证明对 BUB1B 的选择性。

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

报告必须分别回答两个命题，给出支持、反对和不确定证据；所有数字都要指向具体表格和原始文件。最终结论要区分“肿瘤选择性依赖”“患者预后相关”和“药物直接结合”三个层级。必须讨论 MPM 的罕见性与细胞系代表性、正常间皮对照的可得性，以及 BAY-1816032 的临床前状态。

Verifier 使用 rubric 检查：交付结构、原始数据哈希与来源政策、真实计算与离线复现、标识符和结论一致性、阴性对照与科学严谨性。任务不提供 solution 或参考数值。
