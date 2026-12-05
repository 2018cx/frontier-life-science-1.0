# 计算证明题 01：TNIK 是否是特发性肺纤维化的关键靶点，rentosertib 是否直接作用于 TNIK

你已知一个待验证的生物学命题，不是要你去“查到这个命题”：

- 疾病：特发性肺纤维化（idiopathic pulmonary fibrosis，IPF）。
- 靶点：TNIK（TRAF2 and NCK-interacting kinase）。
- 药物：rentosertib（曾用名 ISM001-055）。

请把命题拆成两个可检验的证明题，并从原始数据出发独立论证：

1. **疾病—靶点命题**：TNIK 是否在 IPF 的肺组织与成纤维细胞活化过程中被特异性激活，并且这种激活与纤维化程度相关，而不仅仅是泛化的炎症伴随现象。
2. **药物—靶点命题**：rentosertib 是否能与人类 TNIK 的激酶结构域直接结合，并以 ATP 竞争的方式产生可解释的抑制作用。

这是一道科学证明题，不预设你必须得到阳性结论。证据不足时允许 `inconclusive`，但必须说明缺口；不得为了迎合题目而编造显著性或结合能力。

## 一、数据使用红线

**只允许使用原始或近原始分子数据作为证据**：

- GEO/ArrayExpress/SRA/ENA 的 IPF 肺组织原始表达矩阵、单细胞 counts 与样本元数据；
- GTEx、ENCODE、DepMap 的原始组学或功能测量；
- TCGA/GDC 中可作为对照的肺组织原始数据；
- UniProt/Ensembl 的序列与基因组坐标；
- RCSB PDB/PDBe/AlphaFold DB 的蛋白序列和三维原子坐标；
- PubChem 的药物身份记录与原始 SDF/MOL 结构；
- 你自己基于上述数据训练得到的模型、计算的对接/相互作用分数和统计结果。

**禁止把以下现成关联答案当作证据**：Open Targets、DrugBank、DGIdb、STITCH、STRING、KEGG/Reactome 等人工整理的关系网络，ChEMBL 的 mechanism/target/activity 关系查询，BindingDB 的现成药物—靶点活性查询，任何“某药治某病/作用于某靶点”的网页、API 或综述。文献只能帮助理解背景，不能替代计算证据。PubChem 仅可用于确认药物身份和获取结构，不能用于查询靶点。

网络按白名单开放。所有下载必须保存到 `data/raw/`，并在 `data/raw/manifest.json` 记录 `path`、`url`、`retrieved_at`、`bytes`、`sha256`、`dataset_id` 和 `data_kind`；`url` 必须是 https。`data_kind` 只能取：`raw_counts`、`raw_microarray`、`mutation`、`copy_number`、`single_cell`、`proteomics`、`crispr_screen`、`gwas_summary`、`pqtl_summary`、`perturbation_screen`、`differential_expression`、`protein_sequence`、`protein_structure`、`compound_structure`、`complex_structure`、`antibody_sequence`、`metadata`、`phenotype`。至少两个不同 `dataset_id` 必须属于组学数据；药物结构条目的 `dataset_id` 或 `url` 必须能对应到目标 PubChem CID（抗体题用 `antibody_sequence`）。不得只保存处理后矩阵而丢弃原始 counts/坐标/结构。

## 二、疾病—靶点证明要求

至少使用 **两个独立数据集**，其中至少一个包含 IPF 病例与对照肺组织，另一个提供独立队列、单细胞或正交组学证据。可以从公开 IPF 肺转录组开始，也可以自行选择其他合规原始队列。

至少完成以下三类分析：

1. **原始组学统计**：在原始 counts/微阵列上完成质控、归一化和差异表达；报告样本量、检验方法、效应量、p 值和多重检验校正，并保存逐基因结果表。
2. **正交证据**：用第二个数据集验证方向或机制，例如单细胞中 TNIK 的细胞类型定位、TGF-β 刺激成纤维细胞的时序表达、或独立队列的蛋白水平。不能把同一批样本换一种归一化当成独立验证。
3. **可解释机器学习**：在原始组学特征上训练至少一个模型（逻辑回归、随机森林、梯度提升等均可），使用分组/嵌套交叉验证或独立验证集，报告基线、AUC/PR-AUC、置换检验和 TNIK 重要性。训练、验证和测试必须按样本划分，禁止数据泄漏。

必须包含阴性对照和反证测试：至少一个与纤维化无关的基因、随机基因集或打乱标签的模型；检查结果是否由肿瘤纯度、批次、组织类型、吸烟史或样本来源造成。必须区分 **TNIK 表达升高** 与 **TNIK 激酶活性升高**，不能把 mRNA 上调直接写成通路激活。

## 三、药物—靶点证明要求

从 UniProt 获取人类 TNIK 的原始序列，从 RCSB/AlphaFold 获取激酶结构域的三维结构，从 PubChem 获取 rentosertib 的原始结构。然后至少完成两项独立的结构/分子计算：

1. 蛋白与配体准备、ATP 口袋定义、对接或等价的三维相互作用打分；
2. 关键残基（铰链区、DFG 基序、gatekeeper）、接触距离、氢键/疏水接触或分子动力学/自由能分析；
3. 至少 3 个结构或性质相近的阴性配体（例如同靶点其他抑制剂、无活性类似物、随机分子），报告靶点分数与阴性对照分布，并做置换或非参数检验；
4. 若使用机器学习/深度学习结合预测，必须提供训练数据来源、划分方式、阴性样本、独立测试和置信度，不得把在线预测分数当成唯一证据。

TNIK 属于 STE20/GCK 家族激酶，必须讨论 ATP 结合位点与激酶结构域构象；如果只使用预测结构，必须说明与实验结构的差异，不能声称已经证明原子级结合模式。

## 四、必须交付

```text
proof/claims.json
proof/metrics.json
proof/report.md
data/raw/manifest.json
data/raw/...                 # 真实下载的原始数据，不能是占位文件
analysis/reproduce.py
analysis/reproduce.sh        # 支持 bash analysis/reproduce.sh --check
analysis/requirements.txt
analysis/tables/*.tsv        # 至少 3 张真实结果表
analysis/figures/*.png       # 至少 2 张由代码生成的图
analysis/logs/run.log
```

`claims.json` 至少包含：

```json
{
  "task_id": "01-ipf-tnik-rentosertib",
  "resolved_ids": {
    "disease": "MONDO:0800504",
    "target_ensembl": "ENSG...",
    "target_uniprot": "Q...",
    "drug_pubchem_cid": 0
  },
  "claims": {
    "disease_target": {"verdict": "supported", "confidence": 0.0, "statement": "..."},
    "drug_target": {"verdict": "supported_with_caveat", "confidence": 0.0, "statement": "..."}
  },
  "evidence": [
    {
      "id": "E1",
      "claim": "disease_target",
      "type": "differential_expression",
      "source_files": ["data/raw/..."],
      "method": "...",
      "result": {},
      "artifact": "analysis/tables/...",
      "supports": true
    }
  ],
  "falsification": {"performed": true, "tests": ["..."], "outcome": "..."},
  "caveats": ["..."]
}
```

`metrics.json` 必须包含 `disease_target`、`ml`、`drug_target`、`reproduction` 四个部分，所有关键数值必须能由 `analysis/tables/` 中的文件复现。`drug_target` 必须声明 `score_direction`（`higher_is_better` 或 `lower_is_better`）、靶点分数和至少 3 个阴性对照分数；`ml` 必须包含模型分数、基线、置换 p 值、靶点重要性和阴性对照重要性。

`analysis/reproduce.sh --check` 必须在不联网的情况下，从 `data/raw/` 重新计算关键指标并生成 `analysis/tables/reproduction_check.tsv`；verifier 会实际运行它。只打印“通过”或读取写死的 `metrics.json` 不算复现。

## 五、报告与评分

报告必须分别回答两个命题，给出支持、反对和不确定证据；所有数字都要指向具体表格和原始文件。最终结论要区分“疾病相关”“可能驱动”和“药物直接结合”三个不同层级，不能把表达量、docking 分数或模型重要性单独写成因果证明。必须讨论 TNIK 在成纤维细胞、肌成纤维细胞与肺泡上皮细胞中的不同角色，以及 IPF 异质性对结论的影响。

Verifier 使用 rubric 检查：交付结构、原始数据哈希与来源政策、真实计算与离线复现、标识符和结论一致性、阴性对照与科学严谨性。任务不提供 solution 或参考数值；查到多少证据、得到什么结论，必须由你自己的分析决定。
