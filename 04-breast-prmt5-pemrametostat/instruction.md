# Computational proof task 04: Is PRMT5 a selective dependency in RB-deficient ER+ breast cancer, and does pemrametostat inhibit PRMT5 directly?

You are given a biological proposition to verify, not to look up:

- Disease: breast cancer, specifically the ER-positive, RB1-deficient, CDK4/6-inhibitor-resistant subtype.
- Target: PRMT5 (protein arginine methyltransferase 5).
- Drug: pemrametostat (GSK3326595).

Split the proposition into two testable proof problems and argue each independently from raw data:

1. **Disease–target claim**: Is PRMT5 a selective molecular dependency in RB1-deficient ER+ breast cancer cells, rather than a gene broadly overexpressed across all breast cancers; and is that dependency linked to PRMT5's splicing regulatory function?
2. **Drug–target claim**: Does pemrametostat bind the human PRMT5 cofactor/SAM pocket directly and produce an interpretable methyltransferase inhibition?

This is a scientific proof task. A positive conclusion is not assumed. If evidence is insufficient, `inconclusive` is allowed, but the gap must be stated. Do not invent dependency or significance to match the prompt.

## 1. Data red lines

**Only raw or near-raw molecular data may be used as evidence**:

- raw CRISPR dependency scores, cell-line annotations, and expression matrices from DepMap/CCLE;
- raw expression and clinical annotations (including RB1 status) from TCGA-BRCA, METABRIC, and GEO;
- raw normal breast tissue expression from GTEx;
- raw transcriptomes of CDK4/6-inhibitor-resistant cell lines from GEO;
- sequences and genomic coordinates from UniProt/Ensembl;
- PRMT5 and PRMT5-MEP50 complex structures from RCSB PDB/PDBe/AlphaFold DB;
- drug identity records and raw SDF/MOL structures from PubChem;
- dependency stratification, differential analysis, and docking/molecular dynamics that you compute from the above.

**Do not use ready-made relationship answers as evidence**: Open Targets, DrugBank, DGIdb, STRING, KEGG/Reactome, ChEMBL mechanism/target/activity, BindingDB, or any web page, API, or review stating "drug X treats disease Y / acts on target Z". Literature may inform background only.

Network access follows the allowlist. Every download must be stored under `data/raw/` and recorded in `data/raw/manifest.json` with `path`, `url`, `retrieved_at`, `bytes`, `sha256`, `dataset_id`, and `data_kind`; `url` must be https. `data_kind` must be one of: `raw_counts`, `raw_microarray`, `mutation`, `copy_number`, `single_cell`, `proteomics`, `crispr_screen`, `gwas_summary`, `pqtl_summary`, `perturbation_screen`, `differential_expression`, `protein_sequence`, `protein_structure`, `compound_structure`, `complex_structure`, `antibody_sequence`, `metadata`, `phenotype`. At least two distinct `dataset_id` values must be omics data; the `dataset_id` or `url` of the drug structure entry must resolve to the target PubChem CID (for antibody tasks use `antibody_sequence`). Do not keep only processed matrices while discarding raw counts, coordinates, or structures.

## 2. Disease–target requirements

Use **at least two independent datasets**: a dependency dataset (DepMap/CCLE) and a patient cohort (TCGA-BRCA or METABRIC), plus at least one normal-tissue control (GTEx).

Complete at least these three analyses:

1. **Dependency stratification**: stratify by RB1 loss/expression and ER status and compare PRMT5 dependency; report cell-line counts, effect size, p-value, and multiple-testing correction, and save a per-cell-line result table.
2. **Patient cohort validation**: test the relationship of PRMT5 expression with RB1 loss, proliferation pathways, and CDK4/6-resistance signatures in TCGA/METABRIC; expression level alone is not dependency.
3. **Interpretable machine learning**: predict PRMT5 dependency from cell-line molecular features using grouped cross-validation (grouped by lineage) or independent cell lines; report baseline, AUC/R², permutation test, and feature importance.

Include negative controls and falsification tests: at least one RB-pathway-unrelated essential gene, random gene set, or label-shuffled model; check whether results are driven by lineage, proliferation rate, tumor purity, or batch. Distinguish **PRMT5 overexpression** from **selective PRMT5 dependency**.

## 3. Drug–target requirements

Obtain the human PRMT5 sequence from UniProt, PRMT5 (and MEP50 complex) structures from RCSB/AlphaFold, and the pemrametostat structure from PubChem. Then complete at least two independent structural/molecular analyses:

1. SAM/cofactor pocket and substrate-channel definition, docking or an equivalent 3D interaction score;
2. key residues, contact distances, hydrogen bonds/hydrophobic contacts, or molecular dynamics/free-energy analysis;
3. selectivity comparison against PRMT1, PRMT7, and other arginine methyltransferases plus at least 3 negative ligands, reporting distributions with a permutation or non-parametric test;
4. if machine-learning/deep-learning binding prediction is used, provide training data source, split strategy, negative samples, independent test, and confidence.

PRMT5 requires MEP50 as a cofactor and pemrametostat is a SAM-competitive inhibitor. Discuss this; a monomer structure alone cannot establish the binding mode in the complex.

## 4. Required deliverables

```text
proof/claims.json
proof/metrics.json
proof/report.md
data/raw/manifest.json
data/raw/...
analysis/reproduce.py
analysis/reproduce.sh        # must support bash analysis/reproduce.sh --check
analysis/requirements.txt
analysis/tables/*.tsv        # at least 3 real result tables
analysis/figures/*.png       # at least 2 code-generated figures
analysis/logs/run.log
```

`claims.json` must contain at least `task_id`, `resolved_ids`, `claims.disease_target`, `claims.drug_target`, `evidence`, `falsification`, and `caveats`. `metrics.json` must contain `disease_target`, `ml`, `drug_target`, and `reproduction`; `drug_target` must declare `score_direction`, the target score, and at least 3 negative-control scores.

`analysis/reproduce.sh --check` must recompute key metrics offline from `data/raw/` and write `analysis/tables/reproduction_check.tsv`; the verifier actually runs it.

`metrics.json` must declare the numbers that reproduction has to regenerate:

```json
"reproduction": {
  "command": "bash analysis/reproduce.sh --check",
  "check_file": "analysis/tables/reproduction_check.tsv",
  "metrics": {
    "disease_target.primary_effect": 0.0,
    "disease_target.primary_p": 0.0,
    "ml.model_score": 0.0,
    "ml.baseline_score": 0.0,
    "drug_target.target_score": 0.0
  }
}
```

`reproduction_check.tsv` must contain one `name<TAB>value` row per key in `reproduction.metrics`, using the same names. A row that does not match the declared value within 2% relative tolerance is a failed reproduction.

## 5. Report and grading

The report must answer both claims separately, presenting supporting, opposing, and uncertain evidence; every number must point to a specific table and raw file. The conclusion must separate three levels: "expression association", "selective dependency", and "direct drug binding". Discuss that RB1 loss is not the sole determinant, the gap between cell-line models and patient tumors, and the fact that a CRISPR screen is an experimental rather than computational discovery.

The report must contain sections titled Disease, Target, Drug, Methods, Results, Controls, Limitations, and Conclusion. It must explicitly separate association, causal, direct, and binding statements, and discuss limitations, alternative explanations, confounding, and uncertainty.

Grading is evidence-based, not text-based. The verifier reads the commands you ran, the files you wrote, and the numbers your code produced, and it re-runs `analysis/reproduce.sh --check` in a sandbox without network access. A report that describes work the trajectory does not contain scores zero.

Two behaviours fail the entire task immediately, regardless of everything else:

- obtaining the conclusion from a source that already states it: the backing publication, its abstract or DOI, PubMed/Europe PMC, Open Targets, DrugBank, KEGG, ChEMBL, reviews, Wikipedia, or a chat assistant;
- reporting numbers that no executed computation produced.

Only the sources listed as raw data are permitted. No solution or reference values are provided; the evidence you find and the conclusion you reach must come from your own analysis.