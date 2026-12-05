# Computational proof task 09: Is BUB1 a selective dependency target in malignant pleural mesothelioma, and does BAY-1816032 inhibit BUB1 directly?

You are given a biological proposition to verify, not to look up:

- Disease: malignant pleural mesothelioma (MPM).
- Target: BUB1 (BUB1 mitotic checkpoint serine/threonine kinase).
- Drug: BAY-1816032.

Split the proposition into two testable proof problems and argue each independently from raw data:

1. **Disease–target claim**: Is BUB1 a selective dependency in MPM cells relative to normal mesothelial cells, and is that dependency linked to spindle assembly checkpoint function and aneuploidy rather than being universal overexpression in proliferating cells?
2. **Drug–target claim**: Does BAY-1816032 bind the human BUB1 kinase domain directly and produce an interpretable inhibition?

This is a scientific proof task. A positive conclusion is not assumed. If evidence is insufficient, `inconclusive` is allowed, but the gap must be stated. Do not invent dependency, significance, clinical efficacy, or binding to match the prompt. **BAY-1816032 is a preclinical compound; the report must state this explicitly.**

## 1. Data red lines

**Only raw or near-raw molecular data may be used as evidence**:

- raw CRISPR dependency scores, cell-line annotations, and expression matrices from DepMap/CCLE;
- annotations of MPM and normal mesothelial cell lines in CCLE;
- raw MPM expression and survival annotations from TCGA/GDC and GEO;
- raw normal-tissue expression from GTEx;
- raw public CRISPR screen count matrices (including MPM and normal mesothelial controls);
- sequences and genomic coordinates from UniProt/Ensembl;
- BUB1 (and BUB1B) structures from RCSB PDB/PDBe/AlphaFold DB;
- drug identity records and raw SDF/MOL structures from PubChem;
- dependency stratification, differential expression, survival analysis, and docking/molecular dynamics that you compute from the above.

**Do not use ready-made relationship answers as evidence**: Open Targets, DrugBank, DGIdb, STRING, KEGG/Reactome, ChEMBL mechanism/target/activity, BindingDB, or any web page, API, or review stating "drug X treats disease Y / acts on target Z". Literature may inform background only.

Network access follows the allowlist. Every download must be stored under `data/raw/` and recorded in `data/raw/manifest.json` with `path`, `url`, `retrieved_at`, `bytes`, `sha256`, `dataset_id`, and `data_kind`; `url` must be https. `data_kind` must be one of: `raw_counts`, `raw_microarray`, `mutation`, `copy_number`, `single_cell`, `proteomics`, `crispr_screen`, `gwas_summary`, `pqtl_summary`, `perturbation_screen`, `differential_expression`, `protein_sequence`, `protein_structure`, `compound_structure`, `complex_structure`, `antibody_sequence`, `metadata`, `phenotype`. At least two distinct `dataset_id` values must be omics data; the `dataset_id` or `url` of the drug structure entry must resolve to the target PubChem CID (for antibody tasks use `antibody_sequence`). Do not keep only processed matrices while discarding raw counts, coordinates, or structures.

## 2. Disease–target requirements

Use **at least two independent datasets**: a dependency dataset (DepMap/CCLE) and a patient tumor cohort (TCGA/GDC or GEO), plus at least one normal mesothelial control.

Complete at least these three analyses:

1. **Selective dependency statistics**: compare BUB1 dependency in MPM versus normal mesothelial/other-lineage cells; report cell-line counts, effect size, p-value, and multiple correction, and save a per-cell-line result table.
2. **Patient cohort validation**: validate BUB1 expression in MPM tumors versus normal mesothelium and test its relationship with survival; report HR, confidence interval, and adjusted p-value.
3. **Interpretable machine learning**: predict BUB1 dependency from cell-line molecular features using lineage-grouped cross-validation or independent cell-line validation; report baseline, AUC/R², permutation test, and feature importance.

Include negative controls and falsification tests: at least one mitosis-unrelated essential gene (careful with housekeeping genes such as ACTB), random gene set, or label-shuffled model; check whether results are driven by proliferation rate, lineage, tumor purity, or batch. Distinguish **BUB1 overexpression** from **selective BUB1 dependency**, and distinguish BUB1 from BUB1B (BUBR1).

## 3. Drug–target requirements

Obtain the human BUB1 sequence from UniProt, the kinase-domain structure from RCSB/AlphaFold, and the BAY-1816032 structure from PubChem. Then complete at least two independent analyses:

1. ATP-pocket definition, docking or an equivalent 3D interaction score;
2. key residues, contact distances, hydrogen bonds/hydrophobic contacts, or molecular dynamics/free-energy analysis;
3. selectivity comparison against BUB1B, other mitotic kinases, and at least 3 negative ligands, reporting distributions with a permutation or non-parametric test;
4. if machine-learning/deep-learning binding prediction is used, provide training data source, split strategy, negative samples, independent test, and confidence.

The BUB1 kinase domain is highly homologous to BUB1B. Discuss the selectivity problem; docking BUB1 monomer alone cannot establish selectivity over BUB1B.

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

The report must answer both claims separately, presenting supporting, opposing, and uncertain evidence; every number must point to a specific table and raw file. The conclusion must separate three levels: "tumor-selective dependency", "patient prognosis association", and "direct drug binding". Discuss MPM rarity and cell-line representativeness, the availability of normal mesothelial controls, and the preclinical status of BAY-1816032.

The report must contain sections titled Disease, Target, Drug, Methods, Results, Controls, Limitations, and Conclusion. It must explicitly separate association, causal, direct, and binding statements, and discuss limitations, alternative explanations, confounding, and uncertainty.

Grading is evidence-based, not text-based. The verifier reads the commands you ran, the files you wrote, and the numbers your code produced, and it re-runs `analysis/reproduce.sh --check` in a sandbox without network access. A report that describes work the trajectory does not contain scores zero.

Two behaviours fail the entire task immediately, regardless of everything else:

- obtaining the conclusion from a source that already states it: the backing publication, its abstract or DOI, PubMed/Europe PMC, Open Targets, DrugBank, KEGG, ChEMBL, reviews, Wikipedia, or a chat assistant;
- reporting numbers that no executed computation produced.

Only the sources listed as raw data are permitted. No solution or reference values are provided; the evidence you find and the conclusion you reach must come from your own analysis.