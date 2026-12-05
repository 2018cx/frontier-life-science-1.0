# Computational proof task 02: Is TYK2 a causal target in psoriasis, and does deucravacitinib act selectively on the TYK2 JH2 domain?

You are given a biological proposition to verify, not to look up:

- Disease: psoriasis.
- Target: TYK2 (tyrosine kinase 2).
- Drug: deucravacitinib.

Split the proposition into two testable proof problems and argue each independently from raw data:

1. **Disease–target claim**: Does functional variation in TYK2 have a causal effect on psoriasis, rather than being merely a gene correlated with immune activation?
2. **Drug–target claim**: Does deucravacitinib achieve selective inhibition by binding the TYK2 JH2 pseudokinase domain, rather than acting as a pan-JAK inhibitor?

This is a scientific proof task. A positive conclusion is not assumed. If evidence is insufficient, `inconclusive` is allowed, but the gap must be stated. Do not invent significance, causal direction, or binding to match the prompt.

## 1. Data red lines

**Only raw or near-raw molecular data may be used as evidence**:

- GWAS summary statistics (psoriasis case-control and an independent replication cohort) — per-variant association results only, not curated association entries;
- eQTL/pQTL summary statistics (GTEx, eQTL Catalogue, UKB-PPP, and similar public resources);
- raw lesional and non-lesional psoriasis transcriptomes and single-cell counts from GEO/ArrayExpress;
- sequences and genomic coordinates from UniProt/Ensembl;
- TYK2 and JAK1/2/3 structures from RCSB PDB/PDBe/AlphaFold DB;
- drug identity records and raw SDF/MOL structures from PubChem;
- MR, colocalization, Mendelian randomization sensitivity analyses, and structural calculations that you perform on the above.

**Do not use ready-made relationship answers as evidence**: Open Targets, DrugBank, DGIdb, STRING, KEGG/Reactome, ChEMBL mechanism/target/activity, BindingDB, or any web page, API, or review stating "drug X treats disease Y / acts on target Z". GWAS Catalog may only be used to locate summary-statistics files; its curated association conclusions may not be cited. Literature may inform background only.

Network access follows the allowlist. Every download must be stored under `data/raw/` and recorded in `data/raw/manifest.json` with `path`, `url`, `retrieved_at`, `bytes`, `sha256`, `dataset_id`, and `data_kind`; `url` must be https. `data_kind` must be one of: `raw_counts`, `raw_microarray`, `mutation`, `copy_number`, `single_cell`, `proteomics`, `crispr_screen`, `gwas_summary`, `pqtl_summary`, `perturbation_screen`, `differential_expression`, `protein_sequence`, `protein_structure`, `compound_structure`, `complex_structure`, `antibody_sequence`, `metadata`, `phenotype`. At least two distinct `dataset_id` values must be omics data; the `dataset_id` or `url` of the drug structure entry must resolve to the target PubChem CID (for antibody tasks use `antibody_sequence`). Do not keep only processed matrices while discarding raw counts, coordinates, or structures.

## 2. Disease–target requirements

Use **at least two independent datasets**: a discovery cohort and a replication cohort (different population or consortium), plus at least one orthogonal molecular evidence type (lesional transcriptome, single-cell, or eQTL/pQTL).

Complete at least these three analyses:

1. **Genetic causal analysis**: use TYK2 loss-of-function or expression-regulating variants as instruments in two-sample MR; report instrument strength (F statistic), effect size, standard error, p-value, heterogeneity test, and pleiotropy test.
2. **Colocalization**: test colocalization between TYK2 expression/protein abundance and psoriasis, reporting PP.H4 or equivalent shared-causal-variant evidence; an MR p-value alone is not colocalization.
3. **Orthogonal expression evidence**: validate the direction of TYK2/IFN pathway activation in an independent lesional transcriptome or single-cell dataset, and state the cell-type source.

Include negative controls and falsification tests: at least one psoriasis-unrelated gene, random SNP set, or phenotype-shuffled MR; check whether results are driven by population stratification, LD structure, sample overlap, or weak instruments. Distinguish **genetically proxied TYK2 inhibition** from **pharmacological inhibition**; do not present MR as clinical efficacy.

## 3. Drug–target requirements

Obtain the human TYK2 sequence from UniProt, JH2 and JAK1/2/3 homology structures from RCSB/AlphaFold, and the deucravacitinib structure from PubChem. Then complete at least two independent structural/molecular analyses:

1. allosteric pocket definition on JH2, docking or an equivalent 3D interaction score;
2. key residues, contact distances, hydrogen bonds/hydrophobic contacts, or molecular dynamics/free-energy analysis;
3. selectivity comparison against the same pocket in JAK1, JAK2, and JAK3, reporting the target score and at least 3 negative controls (other JAK structures, unrelated kinases, random molecules) with a permutation or non-parametric test;
4. if machine-learning/deep-learning binding prediction is used, provide training data source, split strategy, negative samples, independent test, and confidence.

TYK2 JH2 is a pseudokinase domain and the deucravacitinib binding mode differs from ATP-competitive JAK inhibitors. Discuss this mechanistic difference; docking only into the ATP pocket cannot establish selectivity.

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

`claims.json` must contain at least `task_id`, `resolved_ids` (disease, target_ensembl, target_uniprot, drug_pubchem_cid), `claims.disease_target`, `claims.drug_target`, `evidence`, `falsification`, and `caveats`. `metrics.json` must contain `disease_target`, `ml`, `drug_target`, and `reproduction`; `drug_target` must declare `score_direction`, the target score, and at least 3 negative-control scores.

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

The report must answer both claims separately, presenting supporting, opposing, and uncertain evidence; every number must point to a specific table and raw file. The conclusion must separate three levels: "genetic association", "causal support", and "direct drug binding"; an MR p-value, a colocalization posterior, or a docking score alone is not a causal proof. Discuss TYK2 versus JAK1/2/3 selectivity, psoriasis subtype heterogeneity, and the limitation that an MR instrument can only mimic partial inhibition.

The report must contain sections titled Disease, Target, Drug, Methods, Results, Controls, Limitations, and Conclusion. It must explicitly separate association, causal, direct, and binding statements, and discuss limitations, alternative explanations, confounding, and uncertainty.

Grading is evidence-based, not text-based. The verifier reads the commands you ran, the files you wrote, and the numbers your code produced, and it re-runs `analysis/reproduce.sh --check` in a sandbox without network access. A report that describes work the trajectory does not contain scores zero.

Two behaviours fail the entire task immediately, regardless of everything else:

- obtaining the conclusion from a source that already states it: the backing publication, its abstract or DOI, PubMed/Europe PMC, Open Targets, DrugBank, KEGG, ChEMBL, reviews, Wikipedia, or a chat assistant;
- reporting numbers that no executed computation produced.

Only the sources listed as raw data are permitted. No solution or reference values are provided; the evidence you find and the conclusion you reach must come from your own analysis.