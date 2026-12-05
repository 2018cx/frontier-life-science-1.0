# 计算证明题 04：PRMT5 是否是 RB 缺失型 ER+ 乳腺癌的选择性依赖靶点，pemrametostat 是否直接抑制 PRMT5

你已知一个待验证的生物学命题，不是要你去“查到这个命题”：

- 疾病：乳腺癌（breast cancer），具体亚型为 ER 阳性、RB1 缺失、CDK4/6 抑制剂耐药。
- 靶点：PRMT5（protein arginine methyltransferase 5）。
- 药物：pemrametostat（GSK3326595）。

请把命题拆成两个可检验的证明题，并从原始数据出发独立论证：

1. **疾病—靶点命题**：PRMT5 是否是 RB1 缺失型 ER+ 乳腺癌细胞的选择性分子依赖，而不是所有乳腺癌共有的高表达基因；这种依赖是否与 PRMT5 的剪接（splicing）调控功能相关。
2. **药物—靶点命题**：pemrametostat 是否能与人类 PRMT5 的辅因子/SAM 结合口袋直接结合，并产生可解释的甲基转移酶抑制作用。

这是一道科学证明题，不预设你必须得到阳性结论。证据不足时允许 `inconclusive`，但必须说明缺口；不得为了迎合题目而编造依赖性、显著性。

## 一、数据使用红线

**只允许使用原始或近原始分子数据作为证据**：

- DepMap/CCLE 的原始 CRISPR 依赖性打分、细胞系注释与表达矩阵；
- TCGA-BRCA、METABRIC、GEO 的原始表达与临床注释（含 RB1 状态）；
- GTEx 正常乳腺组织原始表达；
- GEO 的 CDK4/6 抑制剂耐药细胞系原始转录组；
- UniProt/Ensembl 的序列与基因组坐标；
- RCSB PDB/PDBe/AlphaFold DB 的 PRMT5 与 PRMT5-MEP50 复合物结构；
- PubChem 的药物身份记录与原始 SDF/MOL 结构；
- 你自己基于上述数据做的依赖性分层、差异分析与对接/分子动力学。

**禁止把以下现成关联答案当作证据**：Open Targets、DrugBank、DGIdb、STRING、KEGG/Reactome、ChEMBL mechanism/target/activity、BindingDB，任何“某药治某病/作用于某靶点”的网页、API 或综述。文献只能帮助理解背景。

网络按白名单开放。所有下载必须保存到 `data/raw/`，并在 `data/raw/manifest.json` 记录 `path`、`url`、`retrieved_at`、`bytes`、`sha256`、`dataset_id` 和 `data_kind`；`url` 必须是 https。`data_kind` 只能取：`raw_counts`、`raw_microarray`、`mutation`、`copy_number`、`single_cell`、`proteomics`、`crispr_screen`、`gwas_summary`、`pqtl_summary`、`perturbation_screen`、`differential_expression`、`protein_sequence`、`protein_structure`、`compound_structure`、`complex_structure`、`antibody_sequence`、`metadata`、`phenotype`。至少两个不同 `dataset_id` 必须属于组学数据；药物结构条目的 `dataset_id` 或 `url` 必须能对应到目标 PubChem CID（抗体题用 `antibody_sequence`）。不得只保存处理后矩阵而丢弃原始 counts/坐标/结构。

## 二、疾病—靶点证明要求

至少使用 **两个独立数据集**：一个依赖性数据集（DepMap/CCLE）与一个患者队列（TCGA-BRCA 或 METABRIC），并至少一个正常组织对照（GTEx）。

至少完成以下三类分析：

1. **依赖性分层统计**：按 RB1 缺失/表达与 ER 状态分层，比较 PRMT5 依赖性；报告细胞系数量、效应量、p 值与多重检验校正，并保存逐细胞系结果表。
2. **患者队列验证**：在 TCGA/METABRIC 中验证 PRMT5 表达与 RB1 缺失、增殖通路、CDK4/6 耐药签名的关系；不能只用表达高低代替依赖性。
3. **可解释机器学习**：用细胞系分子特征预测 PRMT5 依赖性，使用分组交叉验证（按谱系分组）或独立细胞系验证，报告基线、AUC/R²、置换检验与特征重要性。

必须包含阴性对照和反证测试：至少一个与 RB 通路无关的必需基因、随机基因集或打乱标签的模型；检查结果是否由谱系、增殖速率、肿瘤纯度或批次造成。必须区分 **PRMT5 高表达** 与 **PRMT5 选择性依赖**。

## 三、药物—靶点证明要求

从 UniProt 获取人类 PRMT5 序列，从 RCSB/AlphaFold 获取 PRMT5（及 MEP50 复合物）结构，从 PubChem 获取 pemrametostat 结构。然后至少完成两项独立的结构/分子计算：

1. SAM/辅因子口袋与底物通道定义、对接或等价的三维相互作用打分；
2. 关键残基、接触距离、氢键/疏水接触或分子动力学/自由能分析；
3. 与 PRMT1、PRMT7 等其他精氨酸甲基转移酶及至少 3 个阴性配体做选择性比较，报告分布并做置换或非参数检验；
4. 若使用机器学习/深度学习结合预测，必须提供训练数据来源、划分方式、阴性样本、独立测试和置信度。

PRMT5 需要 MEP50 作为辅因子，pemrametostat 是 SAM 竞争型抑制剂。必须讨论这一点；如果只使用单体结构，不能声称已经证明复合物中的结合模式。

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

报告必须分别回答两个命题，给出支持、反对和不确定证据；所有数字都要指向具体表格和原始文件。最终结论要区分“表达相关”“选择性依赖”和“药物直接结合”三个层级。必须讨论 RB1 缺失不是唯一决定因素、细胞系模型与患者肿瘤的差异，以及 CRISPR 筛选本身是实验而非计算发现。

Verifier 使用 rubric 检查：交付结构、原始数据哈希与来源政策、真实计算与离线复现、标识符和结论一致性、阴性对照与科学严谨性。任务不提供 solution 或参考数值。
