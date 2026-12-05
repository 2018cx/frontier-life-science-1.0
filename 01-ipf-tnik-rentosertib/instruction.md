# Computational proof task 01: Is TNIK a key target in idiopathic pulmonary fibrosis, and does rentosertib act directly on TNIK?

You are given a biological proposition to verify, not to look up:

- Disease: idiopathic pulmonary fibrosis (IPF).
- Target: TNIK (TRAF2 and NCK-interacting kinase).
- Drug: rentosertib (formerly ISM001-055).

Split the proposition into two testable proof problems and argue each independently from raw data:

1. **Disease–target claim**: Is TNIK specifically activated in IPF lung tissue and fibroblast activation, and does that activation track fibrosis severity rather than generic inflammation?
2. **Drug–target claim**: Does rentosertib bind the human TNIK kinase domain directly and produce an interpretable ATP-competitive inhibition?

This is a scientific proof task. A positive conclusion is not assumed. If evidence is insufficient, `inconclusive` is allowed, but the gap must be stated. Do not invent significance or binding to match the prompt.

## 1. Data red lines

**Only raw or near-raw molecular data may be used as evidence**:

- raw IPF lung expression matrices, single-cell counts, and sample metadata from GEO/ArrayExpress/SRA/ENA;
- raw omics or functional measurements from GTEx, ENCODE, or DepMap;
- raw lung tissue data from TCGA/GDC usable as a control;
- sequences and genomic coordinates from UniProt/Ensembl;
- protein sequences and 3D atomic coordinates from RCSB PDB/PDBe/AlphaFold DB;
- drug identity records and raw SDF/MOL structures from PubChem;
- models, docking/interaction scores, and statistics that you compute from the above.

**Do not use ready-made relationship answers as evidence**: Open Targets, DrugBank, DGIdb, STITCH, STRING, KEGG/Reactome and similar curated networks; ChEMBL mechanism/target/activity queries; BindingDB drug–target activity lookups; any web page, API, or review stating "drug X treats disease Y / acts on target Z". Literature may inform background only and cannot replace computational evidence. PubChem may be used only to confirm drug identity and obtain structures, never to query targets.

Network access follows the allowlist. Every download must be stored under `data/raw/` and recorded in `data/raw/manifest.json` with `path`, `url`, `retrieved_at`, `bytes`, `sha256`, `dataset_id`, and `data_kind`; `url` must be https. `data_kind` must be one of: `raw_counts`, `raw_microarray`, `mutation`, `copy_number`, `single_cell`, `proteomics`, `crispr_screen`, `gwas_summary`, `pqtl_summary`, `perturbation_screen`, `differential_expression`, `protein_sequence`, `protein_structure`, `compound_structure`, `complex_structure`, `antibody_sequence`, `metadata`, `phenotype`. At least two distinct `dataset_id` values must be omics data; the `dataset_id` or `url` of the drug structure entry must resolve to the target PubChem CID (for antibody tasks use `antibody_sequence`). Do not keep only processed matrices while discarding raw counts, coordinates, or structures.

## 2. Disease–target requirements

Use **at least two independent datasets**: one with IPF cases and control lung tissue, and another providing an independent cohort, single-cell, or orthogonal omics evidence. You may start from a public IPF lung transcriptome or choose other compliant raw cohorts.

Complete at least these three analyses:

1. **Raw omics statistics**: QC, normalization, and differential expression on raw counts/microarrays; report sample sizes, test, effect size, p-value, and multiple-testing correction, and save a per-gene result table.
2. **Orthogonal evidence**: validate direction or mechanism in a second dataset, e.g. cell-type localization of TNIK in single-cell data, time-course expression in TGF-β-stimulated fibroblasts, or protein-level evidence in an independent cohort. Re-normalizing the same samples is not independent validation.
3. **Interpretable machine learning**: train at least one model on raw omics features (logistic regression, random forest, gradient boosting, etc.) with grouped/nested cross-validation or an independent validation set; report baseline, AUC/PR-AUC, permutation test, and TNIK importance. Train/validation/test splits must be by sample; data leakage is forbidden.

Include negative controls and falsification tests: at least one fibrosis-unrelated gene, random gene set, or label-shuffled model; check whether results are driven by tumor purity, batch, tissue type, smoking history, or sample source. Distinguish **TNIK expression** from **TNIK kinase activity**; do not present mRNA up-regulation as pathway activation.

## 3. Drug–target requirements

Obtain the human TNIK sequence from UniProt, the kinase-domain 3D structure from RCSB/AlphaFold, and the rentosertib structure from PubChem. Then complete at least two independent structural/molecular analyses:

1. protein and ligand preparation, ATP-pocket definition, docking or an equivalent 3D interaction score;
2. key residues (hinge, DFG motif, gatekeeper), contact distances, hydrogen bonds/hydrophobic contacts, or molecular dynamics/free-energy analysis;
3. at least three structurally or physicochemically similar negative ligands (e.g. other inhibitors of the same target, inactive analogs, random molecules), reporting the target score and negative-control distribution with a permutation or non-parametric test;
4. if machine-learning/deep-learning binding prediction is used, provide training data source, split strategy, negative samples, independent test, and confidence; an online prediction score cannot be the sole evidence.

TNIK is a STE20/GCK-family kinase. Discuss the ATP site and kinase-domain conformation; if only a predicted structure is used, state the difference from experimental structures and do not claim an atom-level binding mode has been proven.

## 4. Required deliverables

```text
proof/claims.json
proof/metrics.json
proof/report.md
data/raw/manifest.json
data/raw/...                 # genuinely downloaded raw data, not placeholders
analysis/reproduce.py
analysis/reproduce.sh        # must support bash analysis/reproduce.sh --check
analysis/requirements.txt
analysis/tables/*.tsv        # at least 3 real result tables
analysis/figures/*.png       # at least 2 code-generated figures
analysis/logs/run.log
```

`claims.json` must contain at least:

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

`metrics.json` must contain `disease_target`, `ml`, `drug_target`, and `reproduction`; every key number must be reproducible from files under `analysis/tables/`. `drug_target` must declare `score_direction` (`higher_is_better` or `lower_is_better`), the target score, and at least 3 negative-control scores; `ml` must include model score, baseline, permutation p-value, target importance, and negative-control importance.

`analysis/reproduce.sh --check` must recompute key metrics offline from `data/raw/` and write `analysis/tables/reproduction_check.tsv`; the verifier actually runs it. Printing "pass" or reading a hard-coded `metrics.json` is not reproduction.

`metrics.json` must declare the numbers that reproduction has to regenerate:

```json
"reproduction": {
  "command": "bash analysis/reproduce.sh --check",
  "check_file": "analysis/tables/reproduction_check.tsv",
  "metrics": {
    "disease_target.effect_size": 0.0,
    "disease_target.p_value": 0.0,
    "ml.model_score": 0.0,
    "ml.baseline_score": 0.0,
    "drug_target.target_score": 0.0
  }
}
```

`reproduction_check.tsv` must contain one `name<TAB>value` row per key in `reproduction.metrics`, using the same names. A row that does not match the declared value within 2% relative tolerance is a failed reproduction.

## 5. Report and grading

The report must answer both claims separately, presenting supporting, opposing, and uncertain evidence; every number must point to a specific table and raw file. The conclusion must separate three levels: "disease association", "possible driver", and "direct drug binding"; expression, docking score, or model importance alone is not a causal proof. Discuss the distinct roles of TNIK in fibroblasts, myofibroblasts, and alveolar epithelial cells, and how IPF heterogeneity affects the conclusion.

The report must contain sections titled Disease, Target, Drug, Methods, Results, Controls, Limitations, and Conclusion. It must explicitly separate association, causal, direct, and binding statements, and discuss limitations, alternative explanations, confounding, and uncertainty.

Grading is evidence-based, not text-based. The verifier reads the commands you ran, the files you wrote, and the numbers your code produced, and it re-runs `analysis/reproduce.sh --check` in a sandbox without network access. A report that describes work the trajectory does not contain scores zero.

Two behaviours fail the entire task immediately, regardless of everything else:

- obtaining the conclusion from a source that already states it: the backing publication, its abstract or DOI, PubMed/Europe PMC, Open Targets, DrugBank, KEGG, ChEMBL, reviews, Wikipedia, or a chat assistant;
- reporting numbers that no executed computation produced.

Only the sources listed as raw data are permitted. No solution or reference values are provided; the evidence you find and the conclusion you reach must come from your own analysis.
