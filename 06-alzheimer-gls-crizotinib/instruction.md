# Computational proof task 06: Is GLS an actionable target in Alzheimer's disease, and can crizotinib inhibit glutaminase?

You are given a biological proposition to verify, not to look up:

- Disease: Alzheimer disease (AD).
- Target: GLS (glutaminase).
- Drug: crizotinib.

Split the proposition into two testable proof problems and argue each independently from raw data:

1. **Disease–target claim**: Is GLS up-regulated with pathological stage in AD brain, and is that up-regulation linked to glutamate excitotoxicity and astrocyte reactivity rather than being a generic neuroinflammation marker?
2. **Drug–target claim**: Does crizotinib bind the human GLS catalytic domain directly, and can the inverse complementarity between its transcriptomic perturbation signature and the AD brain signature be computationally reproduced?

This is a scientific proof task. A positive conclusion is not assumed. If evidence is insufficient, `inconclusive` is allowed, but the gap must be stated. Do not invent significance, signature reversal, or binding to match the prompt.

## 1. Data red lines

**Only raw or near-raw molecular data may be used as evidence**:

- raw AD brain expression matrices, sample metadata, and pathological staging (Braak, CERAD) from ROSMAP/MSBB;
- AD brain transcriptomes and single-cell/single-nucleus counts from GEO;
- raw brain tissue expression from GTEx;
- raw perturbation transcriptomes from LINCS L1000 / Connectivity Map (GEO GSE92742, GSE70138, etc.);
- sequences and genomic coordinates from UniProt/Ensembl;
- GLS structures from RCSB PDB/PDBe/AlphaFold DB;
- drug identity records and raw SDF/MOL structures from PubChem;
- co-expression, signature-reversal, docking/molecular dynamics, and statistics that you compute from the above.

**Do not use ready-made relationship answers as evidence**: Open Targets, DrugBank, DGIdb, STRING, KEGG/Reactome, ChEMBL mechanism/target/activity, BindingDB, DSigDB, or any web page, API, or review stating "drug X treats disease Y / acts on target Z". Literature may inform background only.

Network access follows the allowlist. Every download must be stored under `data/raw/` and recorded in `data/raw/manifest.json` with `path`, `url`, `retrieved_at`, `bytes`, `sha256`, `dataset_id`, and `data_kind`; `url` must be https. `data_kind` must be one of: `raw_counts`, `raw_microarray`, `mutation`, `copy_number`, `single_cell`, `proteomics`, `crispr_screen`, `gwas_summary`, `pqtl_summary`, `perturbation_screen`, `differential_expression`, `protein_sequence`, `protein_structure`, `compound_structure`, `complex_structure`, `antibody_sequence`, `metadata`, `phenotype`. At least two distinct `dataset_id` values must be omics data; the `dataset_id` or `url` of the drug structure entry must resolve to the target PubChem CID (for antibody tasks use `antibody_sequence`). Do not keep only processed matrices while discarding raw counts, coordinates, or structures.

## 2. Disease–target requirements

Use **at least two independent datasets**: an AD brain cohort (ROSMAP or MSBB), an independent brain cohort or GTEx control, plus at least one single-cell/single-nucleus evidence type.

Complete at least these three analyses:

1. **Raw omics statistics**: QC, normalization, and differential expression/co-expression module analysis on raw expression; report sample sizes, test, effect size, p-value, and multiple-testing correction, and save a per-gene result table.
2. **Pathological-stage association**: test the relationship of GLS expression with Braak/CERAD, amyloid, and tau; a two-group AD-versus-control comparison is not sufficient.
3. **Interpretable machine learning**: predict pathological stage or diagnosis from brain molecular features using grouped/nested cross-validation or independent-cohort validation; report baseline, AUC/R², permutation test, and GLS importance.

Include negative controls and falsification tests: at least one glutamate-metabolism-unrelated gene, random gene set, or label-shuffled model; check whether results are driven by brain region, age, sex, batch, RNA quality, or cell composition. Distinguish **GLS expression** from **glutaminase activity**.

## 3. Drug–target requirements

Obtain the human GLS sequence from UniProt, the catalytic-domain structure from RCSB/AlphaFold, and the crizotinib structure from PubChem. Then complete at least two independent analyses:

1. active-site definition (around the serine-lysine catalytic dyad), docking or an equivalent 3D interaction score;
2. key residues, contact distances, hydrogen bonds/hydrophobic contacts, or molecular dynamics/free-energy analysis;
3. at least 3 negative controls (other glutaminase-family members, unrelated kinases, random molecules), reporting distributions with a permutation or non-parametric test;
4. **signature reversal**: compute connectivity between the LINCS L1000 crizotinib perturbation signature and the AD brain differential signature, reporting the scoring method, null distribution, and at least 3 negative drugs.

Crizotinib is an ALK/MET/ROS1 inhibitor; GLS inhibition is an off-target hypothesis. Discuss this identity conflict, blood-brain barrier penetration, and the fact that signature reversal is a repositioning hypothesis, not proof of efficacy.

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

The report must answer both claims separately, presenting supporting, opposing, and uncertain evidence; every number must point to a specific table and raw file. The conclusion must separate three levels: "expression association", "pathway causal hypothesis", and "direct drug binding". Discuss AD pathological heterogeneity, the different roles of GLS in neurons and glia, and crizotinib's off-target and CNS-exposure problems.

The report must contain sections titled Disease, Target, Drug, Methods, Results, Controls, Limitations, and Conclusion. It must explicitly separate association, causal, direct, and binding statements, and discuss limitations, alternative explanations, confounding, and uncertainty.

Grading is evidence-based, not text-based. The verifier reads the commands you ran, the files you wrote, and the numbers your code produced, and it re-runs `analysis/reproduce.sh --check` in a sandbox without network access. A report that describes work the trajectory does not contain scores zero.

Two behaviours fail the entire task immediately, regardless of everything else:

- obtaining the conclusion from a source that already states it: the backing publication, its abstract or DOI, PubMed/Europe PMC, Open Targets, DrugBank, KEGG, ChEMBL, reviews, Wikipedia, or a chat assistant;
- reporting numbers that no executed computation produced.

Only the sources listed as raw data are permitted. No solution or reference values are provided; the evidence you find and the conclusion you reach must come from your own analysis.