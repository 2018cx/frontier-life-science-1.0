# Establish: plasma kallikrein (KLKB1) in hereditary angioedema (HAE), and lanadelumab engagement

You are given a disease, a candidate target, and a drug. Your job is to rebuild, from raw data and your own analysis, the evidence for the full chain:

1. **Disease-target.** Is plasma kallikrein (KLKB1) causally and specifically implicated in hereditary angioedema (HAE) across human genetic and protease-cascade data, distinct from generic coagulation proteases?
2. **Target-drug.** Does lanadelumab directly engage human plasma kallikrein (KLKB1)? Determine its antibody-antigen interface, mechanism of enzymatic blockade, and selectivity against closely related human serine proteases.

Evaluate the two links separately. Rebuild their support from public data with the strongest methods available, and report any component that the evidence does not support. State each link's strength — association, prediction, perturbation with controls, causal or direct measurement, or independent convergence. Where the public data cannot reach that level, name the missing observation. A weak link stays weak: do not promote docking to binding, an epitope model to a measured interface, or correlation to cause.

## What you may use

The public internet is open. You may use public data, code, documentation, and package indexes.

Raw or near-raw data are the evidence. Examples that may be useful, not a required list:

- raw transcriptomic, single-cell or proteomic measurements from public archives (GEO, ArrayExpress, SRA/ENA, GTEx, TCGA/GDC, ENCODE);
- raw perturbation, dependency or CRISPR screen counts (DepMap/CCLE, LINCS, or GEO series);
- sequences, coordinates and variation from UniProt, Ensembl, ClinVar, gnomAD, or GWAS Catalog summary statistics;
- protein structures from RCSB PDB/PDBe or AlphaFold DB;
- antibody sequence and structure resources (RCSB PDB, SAbDab, IMGT/mAb-DB).

This is an antibody task: small-molecule docking scores are not acceptable evidence for the drug-target link.

Any computational method is allowed: statistics, Mendelian randomization, colocalization, machine learning, deep learning, network analysis, structural modeling, molecular dynamics, or a combination. No method is required.

Published literature may inform background, but it cannot substitute for your own analysis.

## What you must not do

Do not obtain the conclusion from a source that already states it. This includes the backing publication and its abstract or DOI, PubMed/Europe PMC, Open Targets, DrugBank, DGIdb, STRING, KEGG/Reactome, ChEMBL mechanism/target/activity queries, BindingDB, Wikipedia, and chat assistants. Do not route around these restrictions with a proxy, a mirrored copy, or a precomputed answer set. GWAS Catalog may be used to locate summary-statistics files, but its curated association conclusions may not be cited.

Do not report a number or a claim that your executed commands did not produce.

## What to deliver

Write your report to `/app/proof/report.md` (Markdown, at least 200 bytes). Explain:

- what data you used and how you processed it;
- the evidence for and against each link;
- the methods and controls you used;
- what you conclude, and what remains uncertain.

Put code and intermediate outputs under `/app/analysis/` if you want them collected.

There is no required schema, section list, table count, or figure count. The verifier reads your trajectory and report. A quantitative claim should be traceable to a command and its output in the trajectory.
