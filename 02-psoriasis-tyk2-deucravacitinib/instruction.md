# 计算证明题 02：TYK2 是否是银屑病的因果靶点，deucravacitinib 是否选择性作用于 TYK2 的 JH2 结构域

你已知一个待验证的生物学命题，不是要你去“查到这个命题”：

- 疾病：银屑病（psoriasis）。
- 靶点：TYK2（tyrosine kinase 2）。
- 药物：deucravacitinib。

请把命题拆成两个可检验的证明题，并从原始数据出发独立论证：

1. **疾病—靶点命题**：TYK2 的功能改变是否对银屑病具有因果效应，而不仅仅是与免疫激活共变的一个相关基因。
2. **药物—靶点命题**：deucravacitinib 是否通过结合 TYK2 的 JH2 假激酶结构域实现选择性抑制，而不是泛 JAK 抑制剂。

这是一道科学证明题，不预设你必须得到阳性结论。证据不足时允许 `inconclusive`，但必须说明缺口；不得为了迎合题目而编造显著性、因果方向或结合能力。

## 一、数据使用红线

**只允许使用原始或近原始分子数据作为证据**：

- GWAS summary statistics（银屑病病例对照、独立复制队列）——只允许逐变异关联结果，不允许 curated association 条目；
- eQTL/pQTL summary statistics（GTEx、eQTL Catalogue、UKB-PPP 等公开资源）；
- GEO/ArrayExpress 的银屑病皮损与非皮损原始转录组、单细胞 counts；
- UniProt/Ensembl 的序列与基因组坐标；
- RCSB PDB/PDBe/AlphaFold DB 的 TYK2 与 JAK1/2/3 结构；
- PubChem 的药物身份记录与原始 SDF/MOL 结构；
- 你自己基于上述数据做的 MR、共定位、孟德尔随机化敏感性分析和结构计算。

**禁止把以下现成关联答案当作证据**：Open Targets、DrugBank、DGIdb、STRING、KEGG/Reactome、ChEMBL mechanism/target/activity、BindingDB，任何“某药治某病/作用于某靶点”的网页、API 或综述。GWAS Catalog 只可用于定位 summary statistics 文件，不可引用其 curated 关联结论。文献只能帮助理解背景。

网络按白名单开放。所有下载必须保存到 `data/raw/`，并在 `data/raw/manifest.json` 记录 `path`、`url`、`retrieved_at`、`bytes`、`sha256`、`dataset_id` 和 `data_kind`；`url` 必须是 https。`data_kind` 只能取：`raw_counts`、`raw_microarray`、`mutation`、`copy_number`、`single_cell`、`proteomics`、`crispr_screen`、`gwas_summary`、`pqtl_summary`、`perturbation_screen`、`differential_expression`、`protein_sequence`、`protein_structure`、`compound_structure`、`complex_structure`、`antibody_sequence`、`metadata`、`phenotype`。至少两个不同 `dataset_id` 必须属于组学数据；药物结构条目的 `dataset_id` 或 `url` 必须能对应到目标 PubChem CID（抗体题用 `antibody_sequence`）。不得只保存处理后矩阵而丢弃原始 counts/坐标/结构。

## 二、疾病—靶点证明要求

至少使用 **两个独立数据集**：一个发现队列、一个复制队列（不同人群或不同联盟），并至少一个正交分子证据（皮损转录组、单细胞或 eQTL/pQTL）。

至少完成以下三类分析：

1. **遗传因果分析**：以 TYK2 功能缺失或表达调控变异为工具变量，做双样本 MR；报告工具变量强度（F 统计量）、效应量、标准误、p 值、异质性检验与多效性检验。
2. **共定位**：对 TYK2 表达/蛋白丰度与银屑病做 colocalization，报告 PP.H4 或等价的共享因果变异证据；不能只用 MR 的 p 值代替共定位。
3. **正交表达证据**：在独立皮损转录组或单细胞中验证 TYK2/IFN 通路的激活方向，并说明细胞类型来源。

必须包含阴性对照和反证测试：至少一个与银屑病无关的基因、随机 SNP 集或打乱表型的 MR；检查结果是否由人群分层、LD 结构、样本重叠或弱工具变量造成。必须区分 **遗传 proxied 的 TYK2 抑制** 与 **药物抑制**，不能把 MR 结果直接写成临床疗效。

## 三、药物—靶点证明要求

从 UniProt 获取人类 TYK2 序列，从 RCSB/AlphaFold 获取 JH2 结构域与 JAK1/2/3 同源结构，从 PubChem 获取 deucravacitinib 结构。然后至少完成两项独立的结构/分子计算：

1. JH2 结构域的变构口袋定义、对接或等价的三维相互作用打分；
2. 关键残基、接触距离、氢键/疏水接触或分子动力学/自由能分析；
3. 与 JAK1、JAK2、JAK3 的同一口袋做选择性比较，报告靶点分数与至少 3 个阴性对照（其他 JAK 结构、无关激酶、随机分子），并做置换或非参数检验；
4. 若使用机器学习/深度学习结合预测，必须提供训练数据来源、划分方式、阴性样本、独立测试和置信度。

TYK2 的 JH2 是假激酶结构域，deucravacitinib 的结合模式与 ATP 竞争型 JAK 抑制剂不同。必须讨论这一机制差异；如果只做 ATP 口袋对接，不能声称已经证明选择性。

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

`claims.json` 至少包含 `task_id`、`resolved_ids`（disease、target_ensembl、target_uniprot、drug_pubchem_cid）、`claims.disease_target`、`claims.drug_target`、`evidence`、`falsification`、`caveats`。`metrics.json` 必须包含 `disease_target`、`ml`、`drug_target`、`reproduction` 四个部分；`drug_target` 必须声明 `score_direction`、靶点分数和至少 3 个阴性对照分数。

`analysis/reproduce.sh --check` 必须在不联网的情况下，从 `data/raw/` 重新计算关键指标并生成 `analysis/tables/reproduction_check.tsv`；verifier 会实际运行它。

## 五、报告与评分

报告必须分别回答两个命题，给出支持、反对和不确定证据；所有数字都要指向具体表格和原始文件。最终结论要区分“遗传相关”“因果支持”和“药物直接结合”三个层级，不能把 MR 的 p 值、共定位后验概率或 docking 分数单独写成因果证明。必须讨论 TYK2 与 JAK1/2/3 的选择性、银屑病亚型异质性，以及 MR 工具变量只能模拟“部分抑制”的局限。

Verifier 使用 rubric 检查：交付结构、原始数据哈希与来源政策、真实计算与离线复现、标识符和结论一致性、阴性对照与科学严谨性。任务不提供 solution 或参考数值。
