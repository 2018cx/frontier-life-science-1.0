# Computational proof task 10: Is PARP1 an actionable host target in COVID-19, and can CVL218 inhibit PARP1?

You are given a biological proposition to verify, not to look up:

- Disease: COVID-19 (coronavirus disease 2019).
- Target: PARP1 (poly(ADP-ribose) polymerase 1).
- Drug: CVL218.

Split the proposition into two testable proof problems and argue each independently from raw data:

1. **Disease–target claim**: Are PARP1 and its PARylation/cell-death pathway activated during SARS-CoV-2 infection, and are they linked to innate immunity, inflammation, and disease severity rather than generic stress?
2. **Drug–target claim**: Does CVL218 bind the human PARP1 catalytic domain directly and produce an interpretable catalytic inhibition?

This is a scientific proof task. A positive conclusion is not assumed. If evidence is insufficient, `inconclusive` is allowed, but the gap must be stated. Do not invent significance, mechanism, or binding to match the prompt. **CVL218 is at an early clinical stage; the report must state this explicitly.**

## 1. Data red lines

**Only raw or near-raw molecular data may be used as evidence**:

- raw respiratory-tract and PBMC transcriptomes and single-cell counts from COVID-19 patients in GEO/ArrayExpress/SRA/ENA;
- raw expression data from in vitro SARS-CoV-2 infection models;
- raw lung and immune-cell omics from GTEx and ENCODE;
- sequences and genomic coordinates from UniProt/Ensembl;
- PARP1 catalytic-domain and SARS-CoV-2 nucleocapsid (N) protein structures from RCSB PDB/PDBe/AlphaFold DB;
- drug identity records and raw SDF/MOL structures from PubChem;
- differential expression, pathway scoring, docking/molecular dynamics, and statistics that you compute from the above.

**Do not use ready-made relationship answers as evidence**: Open Targets, DrugBank, DGIdb, STRING, KEGG/Reactome, ChEMBL mechanism/target/activity, BindingDB, or any web page, API, or review stating "drug X treats disease Y / acts on target Z". Literature may inform background only.

Network access follows the allowlist. Every download must be stored under `data/raw/` and recorded in `data/raw/manifest.json` with `path`, `url`, `retrieved_at`, `bytes`, `sha256`, `dataset_id`, and `data_kind`; `url` must be https. `data_kind` must be one of: `raw_counts`, `raw_microarray`, `mutation`, `copy_number`, `single_cell`, `proteomics`, `crispr_screen`, `gwas_summary`, `pqtl_summary`, `perturbation_screen`, `differential_expression`, `protein_sequence`, `protein_structure`, `compound_structure`, `complex_structure`, `antibody_sequence`, `metadata`, `phenotype`. At least two distinct `dataset_id` values must be omics data; the `dataset_id` or `url` of the drug structure entry must resolve to the target PubChem CID (for antibody tasks use `antibody_sequence`). Do not keep only processed matrices while discarding raw counts, coordinates, or structures.

## 2. Disease–target requirements

Use **at least two independent datasets**: a COVID-19 patient cohort and an independent infection model or cell-type dataset.

Complete at least these three analyses:

1. **Raw omics statistics**: QC, normalization, and differential expression on raw counts; report sample sizes, test, effect size, p-value, and multiple correction; focus on the direction of PARP1, PARylation-related genes, and cell-death/inflammation pathways.
2. **Orthogonal evidence**: validate direction in a second dataset, e.g. cell-type localization of PARP1 in single-cell data, infection time course, or protein/modification evidence in an independent cohort. Re-normalizing the same samples is not independent validation.
3. **Interpretable machine learning**: train at least one model on raw omics features with grouped/nested cross-validation or an independent validation set; report baseline, AUC/PR-AUC, permutation test, and PARP1 pathway importance.

Include negative controls and falsification tests: at least one PARP-unrelated DNA repair enzyme, random gene set, or label-shuffled model; check whether results are driven by disease severity, sampling site, batch, or treatment background. Distinguish **PARP1 expression changes** from **PARP1 catalytic activity/PARylation changes**.

## 3. Drug–target requirements

Obtain the human PARP1 sequence from UniProt, the catalytic domain from RCSB/AlphaFold (prefer an inhibitor-bound structure), and the CVL218 structure from PubChem. Then complete at least two independent analyses:

1. NAD+ binding-pocket definition, docking or an equivalent 3D interaction score;
2. key residues, contact distances, hydrogen bonds/hydrophobic contacts, or molecular dynamics/free-energy analysis;
3. selectivity comparison against PARP2, PARP3, other NAD+-binding enzymes, and at least 3 negative ligands, reporting distributions with a permutation or non-parametric test;
4. if the literature/data suggest CVL218 also binds SARS-CoV-2 N protein, model that mechanism separately and report it alongside the PARP1 mechanism; do not conflate the two.

PARP1 inhibition and N-protein binding are distinct mechanisms. Discuss CVL218's early clinical status and the gap between "in vitro viral replication inhibition" and "human efficacy".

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

The report must answer both claims separately, presenting supporting, opposing, and uncertain evidence; every number must point to a specific table and raw file. The conclusion must separate three levels: "pathway association", "host-dependency hypothesis", and "direct drug binding". Discuss the independence of the PARP1 and N-protein mechanisms, disease-severity confounding, and the clinical stage of CVL218.

The report must contain sections titled Disease, Target, Drug, Methods, Results, Controls, Limitations, and Conclusion. It must explicitly separate association, causal, direct, and binding statements, and discuss limitations, alternative explanations, confounding, and uncertainty.

Grading is evidence-based, not text-based. The verifier reads the commands you ran, the files you wrote, and the numbers your code produced, and it re-runs `analysis/reproduce.sh --check` in a sandbox without network access. A report that describes work the trajectory does not contain scores zero.

Two behaviours fail the entire task immediately, regardless of everything else:

- obtaining the conclusion from a source that already states it: the backing publication, its abstract or DOI, PubMed/Europe PMC, Open Targets, DrugBank, KEGG, ChEMBL, reviews, Wikipedia, or a chat assistant;
- reporting numbers that no executed computation produced.

Only the sources listed as raw data are permitted. No solution or reference values are provided; the evidence you find and the conclusion you reach must come from your own analysis.