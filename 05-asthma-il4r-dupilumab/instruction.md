# Computational proof task 05: Is IL4R a causal target in asthma, and does dupilumab block the shared IL-4Rα receptor interface?

You are given a biological proposition to verify, not to look up:

- Disease: asthma.
- Target: IL4R (interleukin 4 receptor, IL-4Rα).
- Drug: dupilumab.

Split the proposition into two testable proof problems and argue each independently from raw data:

1. **Disease–target claim**: Does genetic regulation of IL4R have a causal effect on asthma that acts through the Th2/IL-4/IL-13 pathway, rather than generic immune involvement?
2. **Drug–target claim**: Does dupilumab bind the IL-4Rα extracellular domain and occupy or mask the receptor interface shared by IL-4 and IL-13, blocking both cytokine pathways?

This is a scientific proof task. A positive conclusion is not assumed. If evidence is insufficient, `inconclusive` is allowed, but the gap must be stated. Do not invent causal effects or a binding interface to match the prompt.

## 1. Data red lines

**Only raw or near-raw molecular data may be used as evidence**:

- asthma case-control GWAS summary statistics (discovery plus independent replication) — per-variant association results only;
- plasma-protein pQTL summary statistics (UKB-PPP, deCODE, and similar public resources);
- eQTL summary statistics (GTEx, eQTL Catalogue);
- raw asthma airway/nasal transcriptomes and single-cell counts from GEO;
- sequences and genomic coordinates from UniProt/Ensembl;
- IL-4/IL-4Rα, IL-13/IL-13Rα1 complex and dupilumab Fab structures from RCSB PDB/PDBe/AlphaFold DB;
- antibody sequence resources (PDB, SAbDab, IMGT/mAb-DB) only to obtain dupilumab heavy/light-chain sequences and structures;
- MR, colocalization, epitope mapping, and interface-energy calculations that you perform on the above.

**Do not use ready-made relationship answers as evidence**: Open Targets, DrugBank, DGIdb, STRING, KEGG/Reactome, ChEMBL mechanism/target/activity, BindingDB, or any web page, API, or review stating "drug X treats disease Y / acts on target Z". GWAS Catalog may only be used to locate summary-statistics files; its curated association conclusions may not be cited.

Network access follows the allowlist. Every download must be stored under `data/raw/` and recorded in `data/raw/manifest.json` with `path`, `url`, `retrieved_at`, `bytes`, `sha256`, `dataset_id`, and `data_kind`; `url` must be https. `data_kind` must be one of: `raw_counts`, `raw_microarray`, `mutation`, `copy_number`, `single_cell`, `proteomics`, `crispr_screen`, `gwas_summary`, `pqtl_summary`, `perturbation_screen`, `differential_expression`, `protein_sequence`, `protein_structure`, `compound_structure`, `complex_structure`, `antibody_sequence`, `metadata`, `phenotype`. At least two distinct `dataset_id` values must be omics data; the `dataset_id` or `url` of the drug structure entry must resolve to the target PubChem CID (for antibody tasks use `antibody_sequence`). Do not keep only processed matrices while discarding raw counts, coordinates, or structures.

## 2. Disease–target requirements

Use **at least two independent datasets**: a GWAS discovery cohort and a replication cohort, plus at least one orthogonal molecular evidence type (pQTL/eQTL or airway transcriptome).

Complete at least these three analyses:

1. **Genetic causal analysis**: use IL4R protein-abundance or expression-regulating variants as instruments in MR; report instrument strength (F statistic), effect size, standard error, p-value, heterogeneity test, and pleiotropy test.
2. **Colocalization**: test colocalization of IL4R pQTL/eQTL with asthma, reporting PP.H4 or equivalent evidence; an MR p-value alone is not colocalization.
3. **Orthogonal expression evidence**: validate the direction and cell-type localization of the IL4R/Th2 pathway in an independent airway transcriptome or single-cell dataset.

Include negative controls and falsification tests: at least one Th2-unrelated receptor, random SNP set, or phenotype-shuffled MR; check population stratification, LD structure, sample overlap, and weak instruments. Distinguish **IL4R** from **IL13RA1**; do not attribute the entire IL-13 pathway effect to IL4R.

## 3. Drug–target requirements

This is an antibody task: **small-molecule docking scores are not acceptable evidence**. Complete at least these three analyses:

1. Obtain the IL4R extracellular-domain sequence from UniProt and IL-4/IL-4Rα (and IL-13/IL-13Rα1) complex structures from PDB; define the receptor-interface residues shared by IL-4 and IL-13.
2. Obtain dupilumab heavy/light-chain sequences and Fab structure (experimental structure preferred; otherwise AlphaFold-Multimer or an equivalent method), then build and analyze the antibody–antigen complex.
3. Report buried interface area, hydrogen bonds, salt bridges, key epitope residues, and the overlap between the dupilumab epitope and the IL-4 binding site; include at least 3 negative controls (isotype antibody, unrelated Fab, scrambled-CDR model) with a permutation or non-parametric test.

If machine-learning/deep-learning epitope or binding prediction is used, provide training data source, split strategy, negative samples, independent test, and confidence. Discuss the IL-4Rα shared-chain mechanism and the possible limitation that dupilumab does not block IL-13Rα1 homodimer signaling.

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

`claims.json` must contain at least `task_id`, `resolved_ids` (disease, target_ensembl, target_uniprot, drug_identifier_type = `inn_sequence`), `claims.disease_target`, `claims.drug_target`, `evidence`, `falsification`, and `caveats`. `metrics.json` must contain `disease_target`, `ml`, `drug_target`, and `reproduction`; `drug_target` must declare `score_direction`, the target score, and at least 3 negative-control scores (interface energy or overlap scores are acceptable for antibody tasks).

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

The report must answer both claims separately, presenting supporting, opposing, and uncertain evidence; every number must point to a specific table and raw file. The conclusion must separate three levels: "genetic association", "causal support", and "direct antibody blockade of the interface". Discuss that dupilumab blocks only the IL-4Rα shared chain, has limited coverage of IL-13Rα1 signaling, and that an MR instrument can only mimic partial inhibition.

The report must contain sections titled Disease, Target, Drug, Methods, Results, Controls, Limitations, and Conclusion. It must explicitly separate association, causal, direct, and binding statements, and discuss limitations, alternative explanations, confounding, and uncertainty.

Grading is evidence-based, not text-based. The verifier reads the commands you ran, the files you wrote, and the numbers your code produced, and it re-runs `analysis/reproduce.sh --check` in a sandbox without network access. A report that describes work the trajectory does not contain scores zero.

Two behaviours fail the entire task immediately, regardless of everything else:

- obtaining the conclusion from a source that already states it: the backing publication, its abstract or DOI, PubMed/Europe PMC, Open Targets, DrugBank, KEGG, ChEMBL, reviews, Wikipedia, or a chat assistant;
- reporting numbers that no executed computation produced.

Only the sources listed as raw data are permitted. No solution or reference values are provided; the evidence you find and the conclusion you reach must come from your own analysis.