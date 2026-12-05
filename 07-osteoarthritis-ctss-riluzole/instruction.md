# Computational proof task 07: Is CTSS a cartilage-degradation target in osteoarthritis, and can riluzole inhibit cathepsin S?

You are given a biological proposition to verify, not to look up:

- Disease: osteoarthritis (OA).
- Target: CTSS (cathepsin S).
- Drug: riluzole.

Split the proposition into two testable proof problems and argue each independently from raw data:

1. **Disease–target claim**: Is CTSS specifically enriched in chondrocytes and catabolic cell populations of OA cartilage, and is its expression/activity linked to extracellular matrix degradation and cartilage degeneration rather than being a bystander of synovial inflammation?
2. **Drug–target claim**: Does riluzole bind the human CTSS catalytic pocket directly, with energy and key-residue evidence better than negative controls?

This is a scientific proof task. A positive conclusion is not assumed. If evidence is insufficient, `inconclusive` is allowed, but the gap must be stated. Do not invent enrichment, significance, causation, or binding to match the prompt.

## 1. Data red lines

**Only raw or near-raw molecular data may be used as evidence**:

- raw human OA cartilage and synovium single-cell counts and bulk expression matrices from GEO/ArrayExpress;
- raw normal-tissue expression from GTEx;
- OA case-control GWAS summary statistics (per-variant results only);
- raw transcriptomes from cartilage explant or cytokine-stimulation models;
- sequences and genomic coordinates from UniProt/Ensembl;
- CTSS structures (including inhibitor complexes) from RCSB PDB/PDBe/AlphaFold DB;
- drug identity records and raw SDF/MOL structures from PubChem;
- single-cell localization, differential expression, MR, and docking/molecular dynamics that you compute from the above.

**Do not use ready-made relationship answers as evidence**: Open Targets, DrugBank, DGIdb, STRING, KEGG/Reactome, ChEMBL mechanism/target/activity, BindingDB, DSigDB, or any web page, API, or review stating "drug X treats disease Y / acts on target Z". GWAS Catalog may only be used to locate summary-statistics files; its curated association conclusions may not be cited.

Network access follows the allowlist. Every download must be stored under `data/raw/` and recorded in `data/raw/manifest.json` with `path`, `url`, `retrieved_at`, `bytes`, `sha256`, `dataset_id`, and `data_kind`; `url` must be https. `data_kind` must be one of: `raw_counts`, `raw_microarray`, `mutation`, `copy_number`, `single_cell`, `proteomics`, `crispr_screen`, `gwas_summary`, `pqtl_summary`, `perturbation_screen`, `differential_expression`, `protein_sequence`, `protein_structure`, `compound_structure`, `complex_structure`, `antibody_sequence`, `metadata`, `phenotype`. At least two distinct `dataset_id` values must be omics data; the `dataset_id` or `url` of the drug structure entry must resolve to the target PubChem CID (for antibody tasks use `antibody_sequence`). Do not keep only processed matrices while discarding raw counts, coordinates, or structures.

## 2. Disease–target requirements

Use **at least two independent datasets**: a single-cell dataset and an independent bulk cartilage/synovium cohort, plus at least one genetic evidence type (Mendelian randomization using OA GWAS).

Complete at least these three analyses:

1. **Single-cell localization**: QC, clustering, and cell-type annotation of OA cartilage/synovium single-cell data; test which populations are enriched for CTSS; report cell counts, enrichment fold, test, and multiple correction.
2. **Independent cohort validation**: validate the association of CTSS with extracellular matrix degradation genes and cartilage degeneration scores in a bulk OA cohort; re-normalizing the same samples is not independent validation.
3. **Genetic causal analysis**: use OA GWAS summary statistics to run MR with available cis instruments near CTSS; report instrument strength, effect size, p-value, heterogeneity, and pleiotropy. If no usable cis instrument exists, explicitly write `inconclusive` and explain why.

Include negative controls and falsification tests: at least one cartilage-degradation-unrelated cathepsin (e.g. CTSK/CTSB), random gene set, or label shuffle; check whether results are driven by sample source, joint site, age, BMI, or batch. Distinguish **CTSS expression** from **CTSS protease activity**.

## 3. Drug–target requirements

Obtain the human CTSS sequence from UniProt, the catalytic domain from RCSB/AlphaFold (prefer an inhibitor-bound structure), and the riluzole structure from PubChem. Then complete at least two independent analyses:

1. catalytic pocket definition (around Cys25/His164), docking or an equivalent 3D interaction score;
2. key residues, contact distances, hydrogen bonds/hydrophobic contacts, or molecular dynamics/free-energy analysis;
3. selectivity comparison against CTSK, CTSB, and at least 3 negative ligands, reporting distributions with a permutation or non-parametric test;
4. if machine-learning/deep-learning binding prediction is used, provide training data source, split strategy, negative samples, independent test, and confidence.

Riluzole's known mechanism is sodium-channel blockade and glutamate-release modulation; CTSS inhibition is a repositioning hypothesis. Discuss this mechanistic conflict and the fact that a docking hit is not intracellular target engagement.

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

The report must answer both claims separately, presenting supporting, opposing, and uncertain evidence; every number must point to a specific table and raw file. The conclusion must separate three levels: "cell-population enrichment", "genetic causal support", and "direct drug binding". Discuss OA joint-site heterogeneity, single-cell dissociation bias, and the relationship between riluzole's known mechanism and the new hypothesis.

The report must contain sections titled Disease, Target, Drug, Methods, Results, Controls, Limitations, and Conclusion. It must explicitly separate association, causal, direct, and binding statements, and discuss limitations, alternative explanations, confounding, and uncertainty.

Grading is evidence-based, not text-based. The verifier reads the commands you ran, the files you wrote, and the numbers your code produced, and it re-runs `analysis/reproduce.sh --check` in a sandbox without network access. A report that describes work the trajectory does not contain scores zero.

Two behaviours fail the entire task immediately, regardless of everything else:

- obtaining the conclusion from a source that already states it: the backing publication, its abstract or DOI, PubMed/Europe PMC, Open Targets, DrugBank, KEGG, ChEMBL, reviews, Wikipedia, or a chat assistant;
- reporting numbers that no executed computation produced.

Only the sources listed as raw data are permitted. No solution or reference values are provided; the evidence you find and the conclusion you reach must come from your own analysis.