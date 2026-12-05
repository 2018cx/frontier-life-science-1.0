# 计算证明题 07：CTSS 是否是骨关节炎的软骨降解靶点，riluzole 是否能抑制组织蛋白酶 S

你已知一个待验证的生物学命题，不是要你去“查到这个命题”：

- 疾病：骨关节炎（osteoarthritis，OA）。
- 靶点：CTSS（cathepsin S，组织蛋白酶 S）。
- 药物：riluzole（利鲁唑）。

请把命题拆成两个可检验的证明题，并从原始数据出发独立论证：

1. **疾病—靶点命题**：CTSS 是否在 OA 软骨的软骨细胞（chondrocyte）与分解代谢细胞群中特异性富集，并且其表达/活性与细胞外基质降解和软骨退变相关，而不仅仅是滑膜炎症的伴随现象。
2. **药物—靶点命题**：riluzole 是否能与人类 CTSS 的催化口袋直接结合，并且这种结合在能量与关键残基层面优于阴性对照。

这是一道科学证明题，不预设你必须得到阳性结论。证据不足时允许 `inconclusive`，但必须说明缺口；不得为了迎合题目而编造富集、显著性、因果或结合能力。

## 一、数据使用红线

**只允许使用原始或近原始分子数据作为证据**：

- GEO/ArrayExpress 的人 OA 软骨、滑膜原始单细胞 counts 与 bulk 表达矩阵；
- GTEx 正常组织原始表达；
- OA 病例对照 GWAS summary statistics（仅逐变异结果）；
- 软骨外植体/细胞因子刺激模型的原始转录组；
- UniProt/Ensembl 的序列与基因组坐标；
- RCSB PDB/PDBe/AlphaFold DB 的 CTSS 结构（含抑制剂复合物）；
- PubChem 的药物身份记录与原始 SDF/MOL 结构；
- 你自己基于上述数据做的单细胞定位、差异表达、MR 与对接/分子动力学。

**禁止把以下现成关联答案当作证据**：Open Targets、DrugBank、DGIdb、STRING、KEGG/Reactome、ChEMBL mechanism/target/activity、BindingDB、DSigDB，任何“某药治某病/作用于某靶点”的网页、API 或综述。GWAS Catalog 只可用于定位 summary statistics 文件，不可引用其 curated 关联结论。

网络按白名单开放。所有下载必须保存到 `data/raw/`，并在 `data/raw/manifest.json` 记录 `path`、`url`、`retrieved_at`、`bytes`、`sha256`、`dataset_id` 和 `data_kind`；`url` 必须是 https。`data_kind` 只能取：`raw_counts`、`raw_microarray`、`mutation`、`copy_number`、`single_cell`、`proteomics`、`crispr_screen`、`gwas_summary`、`pqtl_summary`、`perturbation_screen`、`differential_expression`、`protein_sequence`、`protein_structure`、`compound_structure`、`complex_structure`、`antibody_sequence`、`metadata`、`phenotype`。至少两个不同 `dataset_id` 必须属于组学数据；药物结构条目的 `dataset_id` 或 `url` 必须能对应到目标 PubChem CID（抗体题用 `antibody_sequence`）。不得只保存处理后矩阵而丢弃原始 counts/坐标/结构。

## 二、疾病—靶点证明要求

至少使用 **两个独立数据集**：一个单细胞数据集、一个独立 bulk 软骨/滑膜队列，并至少一个遗传学证据（OA GWAS 的孟德尔随机化，Mendelian randomization）。

至少完成以下三类分析：

1. **单细胞定位**：在 OA 软骨/滑膜单细胞中做质控、聚类、细胞类型注释，检验 CTSS 在哪些细胞群富集；报告细胞数、富集倍数、检验方法与多重校正。
2. **独立队列验证**：在 bulk OA 队列中验证 CTSS 与 ECM 降解基因、软骨退变评分的关联；不能把同一批样本换一种归一化当成独立验证。
3. **遗传因果分析**：用 OA GWAS summary statistics 对 CTSS 附近可用的 cis 工具变量做 MR；报告工具变量强度、效应量、p 值、异质性与多效性检验。若没有可用的 cis 工具变量，必须明确写 `inconclusive` 并说明原因。

必须包含阴性对照和反证测试：至少一个与软骨降解无关的组织蛋白酶（如 CTSK/CTSB）、随机基因集或打乱标签；检查结果是否由样本来源、关节部位、年龄、BMI 或批次造成。必须区分 **CTSS 表达** 与 **CTSS 蛋白酶活性**。

## 三、药物—靶点证明要求

从 UniProt 获取人类 CTSS 序列，从 RCSB/AlphaFold 获取催化结构域（优先使用与抑制剂共结晶的结构），从 PubChem 获取 riluzole 结构。然后至少完成两项独立计算：

1. 催化口袋（Cys25/His164 附近）定义、对接或等价的三维相互作用打分；
2. 关键残基、接触距离、氢键/疏水接触或分子动力学/自由能分析；
3. 与 CTSK、CTSB 及至少 3 个阴性配体做选择性比较，报告分布并做置换或非参数检验；
4. 若使用机器学习/深度学习结合预测，必须提供训练数据来源、划分方式、阴性样本、独立测试和置信度。

riluzole 的已知机制是钠通道阻断与谷氨酸释放调节，CTSS 抑制是重定位假设。必须讨论这一机制冲突，以及 docking 命中不等于细胞内靶点占据。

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

报告必须分别回答两个命题，给出支持、反对和不确定证据；所有数字都要指向具体表格和原始文件。最终结论要区分“细胞群富集”“遗传因果支持”和“药物直接结合”三个层级。必须讨论 OA 的关节部位异质性、单细胞解离偏差，以及 riluzole 已知机制与新假设之间的关系。

Verifier 使用 rubric 检查：交付结构、原始数据哈希与来源政策、真实计算与离线复现、标识符和结论一致性、阴性对照与科学严谨性。任务不提供 solution 或参考数值。
