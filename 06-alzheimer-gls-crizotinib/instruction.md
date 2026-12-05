# 计算证明题 06：GLS 是否是阿尔茨海默病的可干预靶点，crizotinib 是否能抑制谷氨酰胺酶

你已知一个待验证的生物学命题，不是要你去“查到这个命题”：

- 疾病：阿尔茨海默病（Alzheimer disease，AD）。
- 靶点：GLS（glutaminase，谷氨酰胺酶）。
- 药物：crizotinib（克唑替尼）。

请把命题拆成两个可检验的证明题，并从原始数据出发独立论证：

1. **疾病—靶点命题**：GLS 是否在 AD 脑组织中随病理分期上调，并且这种上调与谷氨酸兴奋毒性/星形胶质细胞反应相关，而不仅仅是神经炎症的泛化标志。
2. **药物—靶点命题**：crizotinib 是否能与人类 GLS 的催化结构域直接结合，并且其转录组扰动签名与 AD 脑组织的逆向互补关系可以被计算复现。

这是一道科学证明题，不预设你必须得到阳性结论。证据不足时允许 `inconclusive`，但必须说明缺口；不得为了迎合题目而编造显著性、签名反转或结合能力。

## 一、数据使用红线

**只允许使用原始或近原始分子数据作为证据**：

- ROSMAP/MSBB 的 AD 脑原始表达矩阵、样本元数据与病理分期（Braak、CERAD）；
- GEO 的 AD 脑转录组、单细胞/单核 counts；
- GTEx 脑组织原始表达；
- LINCS L1000 / Connectivity Map 的原始扰动转录组（GEO GSE92742、GSE70138 等）；
- UniProt/Ensembl 的序列与基因组坐标；
- RCSB PDB/PDBe/AlphaFold DB 的 GLS 结构；
- PubChem 的药物身份记录与原始 SDF/MOL 结构；
- 你自己基于上述数据做的共表达、签名反转、对接/分子动力学与统计检验。

**禁止把以下现成关联答案当作证据**：Open Targets、DrugBank、DGIdb、STRING、KEGG/Reactome、ChEMBL mechanism/target/activity、BindingDB、DSigDB，任何“某药治某病/作用于某靶点”的网页、API 或综述。文献只能帮助理解背景。

网络按白名单开放。所有下载必须保存到 `data/raw/`，并在 `data/raw/manifest.json` 记录 `path`、`url`、`retrieved_at`、`bytes`、`sha256`、`dataset_id` 和 `data_kind`；`url` 必须是 https。`data_kind` 只能取：`raw_counts`、`raw_microarray`、`mutation`、`copy_number`、`single_cell`、`proteomics`、`crispr_screen`、`gwas_summary`、`pqtl_summary`、`perturbation_screen`、`differential_expression`、`protein_sequence`、`protein_structure`、`compound_structure`、`complex_structure`、`antibody_sequence`、`metadata`、`phenotype`。至少两个不同 `dataset_id` 必须属于组学数据；药物结构条目的 `dataset_id` 或 `url` 必须能对应到目标 PubChem CID（抗体题用 `antibody_sequence`）。不得只保存处理后矩阵而丢弃原始 counts/坐标/结构。

## 二、疾病—靶点证明要求

至少使用 **两个独立数据集**：一个 AD 脑队列（ROSMAP 或 MSBB）、一个独立脑队列或 GTEx 对照，并至少一个单细胞/单核证据。

至少完成以下三类分析：

1. **原始组学统计**：在原始表达上完成质控、归一化与差异表达/共表达模块分析；报告样本量、检验方法、效应量、p 值与多重检验校正，并保存逐基因结果表。
2. **病理分期关联**：检验 GLS 表达与 Braak/CERAD、淀粉样蛋白、tau 的关系；不能只做 AD vs 对照的二分组。
3. **可解释机器学习**：用脑组织分子特征预测病理分期或诊断，使用分组/嵌套交叉验证或独立队列验证，报告基线、AUC/R²、置换检验与 GLS 重要性。

必须包含阴性对照和反证测试：至少一个与谷氨酸代谢无关的基因、随机基因集或打乱标签的模型；检查结果是否由脑区、年龄、性别、批次、RNA 质量或细胞组成造成。必须区分 **GLS 表达升高** 与 **谷氨酰胺酶活性升高**。

## 三、药物—靶点证明要求

从 UniProt 获取人类 GLS 序列，从 RCSB/AlphaFold 获取催化结构域结构，从 PubChem 获取 crizotinib 结构。然后至少完成两项独立计算：

1. 活性位点（丝氨酸-赖氨酸催化二联体附近）定义、对接或等价的三维相互作用打分；
2. 关键残基、接触距离、氢键/疏水接触或分子动力学/自由能分析；
3. 至少 3 个阴性对照（其他谷氨酰胺酶家族成员、无关激酶、随机分子），报告分布并做置换或非参数检验；
4. **签名反转**：用 LINCS L1000 的 crizotinib 扰动签名与 AD 脑差异签名做连通性打分，报告打分方法、零分布和至少 3 个阴性药物。

crizotinib 是 ALK/MET/ROS1 抑制剂，对 GLS 的抑制属于脱靶假设。必须讨论这一身份冲突、血脑屏障穿透，以及“签名反转”只是重定位假设而非疗效证明。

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

报告必须分别回答两个命题，给出支持、反对和不确定证据；所有数字都要指向具体表格和原始文件。最终结论要区分“表达相关”“通路因果假设”和“药物直接结合”三个层级。必须讨论 AD 病理异质性、GLS 在神经元与胶质细胞中的不同角色，以及 crizotinib 的脱靶与中枢暴露问题。

Verifier 使用 rubric 检查：交付结构、原始数据哈希与来源政策、真实计算与离线复现、标识符和结论一致性、阴性对照与科学严谨性。任务不提供 solution 或参考数值。
