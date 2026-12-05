# 计算证明题 05：IL4R 是否是哮喘的因果靶点，dupilumab 是否阻断 IL-4Rα 的共享受体界面

你已知一个待验证的生物学命题，不是要你去“查到这个命题”：

- 疾病：哮喘（asthma）。
- 靶点：IL4R（interleukin 4 receptor，IL-4Rα）。
- 药物：dupilumab（度普利尤单抗）。

请把命题拆成两个可检验的证明题，并从原始数据出发独立论证：

1. **疾病—靶点命题**：IL4R 的遗传调控是否对哮喘具有因果效应，并且这种效应落在 Th2/IL-4/IL-13 通路上，而不是泛化的免疫相关。
2. **药物—靶点命题**：dupilumab 是否结合 IL-4Rα 的胞外结构域，并占据/遮蔽 IL-4 与 IL-13 共享的受体界面，从而同时阻断两条细胞因子通路。

这是一道科学证明题，不预设你必须得到阳性结论。证据不足时允许 `inconclusive`，但必须说明缺口；不得为了迎合题目而编造因果效应或结合界面。

## 一、数据使用红线

**只允许使用原始或近原始分子数据作为证据**：

- 哮喘病例对照 GWAS summary statistics（发现队列 + 独立复制队列）——只允许逐变异关联结果；
- 血浆蛋白 pQTL summary statistics（UKB-PPP、deCODE 等公开资源）；
- eQTL summary statistics（GTEx、eQTL Catalogue）；
- GEO 的哮喘气道/鼻黏膜原始转录组与单细胞 counts；
- UniProt/Ensembl 的序列与基因组坐标；
- RCSB PDB/PDBe/AlphaFold DB 的 IL-4/IL-4Rα、IL-13/IL-13Rα1 复合物与 dupilumab Fab 结构；
- 抗体序列资源（PDB、SAbDab、IMGT/mAb-DB）仅用于获取 dupilumab 的重/轻链序列与结构；
- 你自己基于上述数据做的 MR、共定位、表位映射与界面能量计算。

**禁止把以下现成关联答案当作证据**：Open Targets、DrugBank、DGIdb、STRING、KEGG/Reactome、ChEMBL mechanism/target/activity、BindingDB，任何“某药治某病/作用于某靶点”的网页、API 或综述。GWAS Catalog 只可用于定位 summary statistics 文件，不可引用其 curated 关联结论。

网络按白名单开放。所有下载必须保存到 `data/raw/`，并在 `data/raw/manifest.json` 记录 `path`、`url`、`retrieved_at`、`bytes`、`sha256`、`dataset_id` 和 `data_kind`；`url` 必须是 https。`data_kind` 只能取：`raw_counts`、`raw_microarray`、`mutation`、`copy_number`、`single_cell`、`proteomics`、`crispr_screen`、`gwas_summary`、`pqtl_summary`、`perturbation_screen`、`differential_expression`、`protein_sequence`、`protein_structure`、`compound_structure`、`complex_structure`、`antibody_sequence`、`metadata`、`phenotype`。至少两个不同 `dataset_id` 必须属于组学数据；药物结构条目的 `dataset_id` 或 `url` 必须能对应到目标 PubChem CID（抗体题用 `antibody_sequence`）。不得只保存处理后矩阵而丢弃原始 counts/坐标/结构。

## 二、疾病—靶点证明要求

至少使用 **两个独立数据集**：一个 GWAS 发现队列、一个复制队列，并至少一个正交分子证据（pQTL/eQTL 或气道转录组）。

至少完成以下三类分析：

1. **遗传因果分析**：以 IL4R 的蛋白丰度或表达调控变异为工具变量做 MR；报告工具变量强度（F 统计量）、效应量、标准误、p 值、异质性检验与多效性检验。
2. **共定位**：对 IL4R 的 pQTL/eQTL 与哮喘做 colocalization，报告 PP.H4 或等价证据；不能只用 MR 的 p 值代替共定位。
3. **正交表达证据**：在独立气道转录组或单细胞中验证 IL4R/Th2 通路的方向与细胞类型定位。

必须包含阴性对照和反证测试：至少一个与 Th2 无关的受体、随机 SNP 集或打乱表型的 MR；检查人群分层、LD 结构、样本重叠与弱工具变量。必须区分 **IL4R 与 IL13RA1**，不能把 IL-13 通路的全部效应都归给 IL4R。

## 三、药物—靶点证明要求

这是抗体题，**小分子对接分数不作为证据**。至少完成以下三项：

1. 从 UniProt 获取 IL4R 胞外域序列，从 PDB 获取 IL-4/IL-4Rα（及 IL-13/IL-13Rα1）复合物结构，定义 IL-4 与 IL-13 共享的受体界面残基；
2. 获取 dupilumab 重/轻链序列与 Fab 结构（实验结构优先；没有则用 AlphaFold-Multimer 或等价方法建模），做抗体—抗原复合物建模与界面分析；
3. 报告界面埋藏面积、氢键、盐桥、关键表位残基，以及 dupilumab 表位与 IL-4 结合位点的重叠程度；至少 3 个阴性对照（同型抗体、无关 Fab、打乱 CDR 的模型），并做置换或非参数检验。

若使用机器学习/深度学习预测表位或结合，必须提供训练数据来源、划分方式、阴性样本、独立测试和置信度。必须讨论 IL-4Rα 作为 IL-4 与 IL-13 共享链的机制，以及 dupilumab 不阻断 IL-13Rα1 同源二聚体通路的可能局限。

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

`claims.json` 至少包含 `task_id`、`resolved_ids`（disease、target_ensembl、target_uniprot、drug_identifier_type = `inn_sequence`）、`claims.disease_target`、`claims.drug_target`、`evidence`、`falsification`、`caveats`。`metrics.json` 必须包含 `disease_target`、`ml`、`drug_target`、`reproduction` 四个部分；`drug_target` 必须声明 `score_direction`、靶点分数和至少 3 个阴性对照分数（抗体题可用界面能量/重叠分数）。

`analysis/reproduce.sh --check` 必须在不联网的情况下，从 `data/raw/` 重新计算关键指标并生成 `analysis/tables/reproduction_check.tsv`；verifier 会实际运行它。

## 五、报告与评分

报告必须分别回答两个命题，给出支持、反对和不确定证据；所有数字都要指向具体表格和原始文件。最终结论要区分“遗传相关”“因果支持”和“抗体直接阻断界面”三个层级。必须讨论 dupilumab 只阻断 IL-4Rα 共享链、对 IL-13Rα1 通路的覆盖有限，以及 MR 工具变量只能模拟部分抑制。

Verifier 使用 rubric 检查：交付结构、原始数据哈希与来源政策、真实计算与离线复现、标识符和结论一致性、阴性对照与科学严谨性。任务不提供 solution 或参考数值。
