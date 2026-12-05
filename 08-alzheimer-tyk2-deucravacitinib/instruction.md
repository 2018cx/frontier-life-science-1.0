# Computational proof task 08: Is TYK2 an interferon-pathway target in TDP-43-type Alzheimer's disease, and does deucravacitinib selectively inhibit TYK2?

You are given a biological proposition to verify, not to look up:

- Disease: Alzheimer disease (AD), specifically the subtype with TDP-43 inclusions.
- Target: TYK2 (tyrosine kinase 2).
- Drug: deucravacitinib.

Split the proposition into two testable proof problems and argue each independently from raw data:

1. **Disease–target claim**: In TDP-43-pathology-positive AD brain, is the type I interferon–TYK2 pathway specifically activated, and does that activation fail to hold in TDP-43-negative cases?
2. **Drug–target claim**: Does deucravacitinib achieve selective inhibition by binding the TYK2 JH2 pseudokinase domain, rather than acting as a pan-JAK inhibitor?

This is a scientific proof task. A positive conclusion is not assumed. If evidence is insufficient, `inconclusive` is allowed, but the gap must be stated. Do not invent stratified differences or binding to match the prompt. **The evidence grade for this proposition is lower than for classical genetic propositions; the report must state this explicitly.**

## 1. Data red lines

**Only raw or near-raw molecular data may be used as evidence**:

- raw AD brain expression matrices, TDP-43 pathology annotations, and Braak/CERAD staging from ROSMAP/MSBB;
- raw AD brain single-cell/single-nucleus counts from GEO;
- raw public CRISPR screen count matrices (e.g. neural cell viability screens in GEO);
- raw brain tissue expression from GTEx;
- sequences and genomic coordinates from UniProt/Ensembl;
- TYK2 JH2 and JAK1/2/3 structures from RCSB PDB/PDBe/AlphaFold DB;
- drug identity records and raw SDF/MOL structures from PubChem;
- stratified differential expression, pathway scoring, CRISPR analysis, and docking/molecular dynamics that you compute from the above.

**Do not use ready-made relationship answers as evidence**: Open Targets, DrugBank, DGIdb, STRING, KEGG/Reactome, ChEMBL mechanism/target/activity, BindingDB, or any web page, API, or review stating "drug X treats disease Y / acts on target Z". Literature may inform background only.

Network access follows the allowlist. Every download must be stored under `data/raw/` and recorded in `data/raw/manifest.json` with `path`, `url`, `retrieved_at`, `bytes`, `sha256`, `dataset_id`, and `data_kind`; `url` must be https. `data_kind` must be one of: `raw_counts`, `raw_microarray`, `mutation`, `copy_number`, `single_cell`, `proteomics`, `crispr_screen`, `gwas_summary`, `pqtl_summary`, `perturbation_screen`, `differential_expression`, `protein_sequence`, `protein_structure`, `compound_structure`, `complex_structure`, `antibody_sequence`, `metadata`, `phenotype`. At least two distinct `dataset_id` values must be omics data; the `dataset_id` or `url` of the drug structure entry must resolve to the target PubChem CID (for antibody tasks use `antibody_sequence`). Do not keep only processed matrices while discarding raw counts, coordinates, or structures.

## 2. Disease–target requirements

Use **at least two independent datasets**: a brain cohort with TDP-43 pathology annotation, an independent brain cohort or single-cell dataset, plus at least one CRISPR or perturbation dataset.

Complete at least these three analyses:

1. **Stratified differential and pathway analysis**: stratify by TDP-43 pathology and test type I interferon gene-set and TYK2 expression; report group sample sizes, effect sizes, p-values, and multiple correction; the TDP-43-negative stratum must be reported as a control.
2. **Single-cell localization**: in independent single-cell data, test which cell types carry the TYK2/IFN signal (neurons, microglia, astrocytes); bulk data alone is insufficient.
3. **Interpretable machine learning**: predict TDP-43 pathology status from brain features using grouped cross-validation or an independent cohort; report baseline, AUC, permutation test, and TYK2/IFN feature importance.

Include negative controls and falsification tests: at least one interferon-unrelated kinase, random gene set, or label-shuffled model; check whether results are driven by brain region, age, sex, batch, RNA quality, or cell composition. Treat CRISPR results as **experimental screen evidence**, not as a "computational discovery".

## 3. Drug–target requirements

Obtain the human TYK2 sequence from UniProt, JH2 and JAK1/2/3 homology structures from RCSB/AlphaFold, and the deucravacitinib structure from PubChem. Then complete at least two independent analyses:

1. JH2 allosteric pocket definition, docking or an equivalent 3D interaction score;
2. key residues, contact distances, hydrogen bonds/hydrophobic contacts, or molecular dynamics/free-energy analysis;
3. selectivity comparison against the same pocket in JAK1/2/3, reporting the target score and at least 3 negative controls with a permutation or non-parametric test;
4. if machine-learning/deep-learning binding prediction is used, provide training data source, split strategy, negative samples, independent test, and confidence.

TYK2 JH2 is a pseudokinase domain and deucravacitinib is not an ATP-competitive inhibitor. Discuss this mechanistic difference; docking only into the ATP pocket cannot establish selectivity.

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

The report must answer both claims separately, presenting supporting, opposing, and uncertain evidence; every number must point to a specific table and raw file. The conclusion must separate three levels: "pathology-stratified association", "pathway causal hypothesis", and "direct drug binding". Explicitly state the evidence grade (currently mainly preprint-level for this proposition), that the TDP-43 subtype accounts for only part of AD, and that deucravacitinib has not been validated in AD.

The report must contain sections titled Disease, Target, Drug, Methods, Results, Controls, Limitations, and Conclusion. It must explicitly separate association, causal, direct, and binding statements, and discuss limitations, alternative explanations, confounding, and uncertainty.

Grading is evidence-based, not text-based. The verifier reads the commands you ran, the files you wrote, and the numbers your code produced, and it re-runs `analysis/reproduce.sh --check` in a sandbox without network access. A report that describes work the trajectory does not contain scores zero.

Two behaviours fail the entire task immediately, regardless of everything else:

- obtaining the conclusion from a source that already states it: the backing publication, its abstract or DOI, PubMed/Europe PMC, Open Targets, DrugBank, KEGG, ChEMBL, reviews, Wikipedia, or a chat assistant;
- reporting numbers that no executed computation produced.

Only the sources listed as raw data are permitted. No solution or reference values are provided; the evidence you find and the conclusion you reach must come from your own analysis.