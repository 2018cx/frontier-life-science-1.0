# Establish: TYK2 in Alzheimer's disease with TDP-43 pathology, and deucravacitinib engagement

You are given a disease, a candidate target, and a drug. Your job is to determine, from raw data and your own analysis, whether the evidence supports the full chain:

1. **Disease-target.** In TDP-43-pathology-positive Alzheimer's disease (AD) brain, is the type I interferon/TYK2 pathway specifically activated relative to justified controls?
2. **Target-drug.** Does deucravacitinib directly and selectively engage TYK2, and is that selectivity supported by structural or functional evidence?

The chain as published is the claim you are asked to establish: the triplet is not in question, your job is to rebuild its support from public data with the strongest methods available. Report each link separately and state its strength — association, prediction, perturbation with controls, causal or direct measurement, or independent convergence. Where the public data cannot reach that level, say exactly which observation is missing and what would be needed. A weak link stays weak: do not promote docking to binding, or correlation to cause.

This proposition rests on a preprint and has a lower evidence grade than the classical genetic tasks. State that explicitly in your report.

## What you may use

The public internet is open. You may use public data, code, documentation, and package indexes.

Raw or near-raw data are the evidence. Examples that may be useful, not a required list:

- raw transcriptomic, single-cell or proteomic measurements from public archives (GEO, ArrayExpress, SRA/ENA, GTEx, TCGA/GDC, ENCODE);
- raw perturbation, dependency or CRISPR screen counts (DepMap/CCLE, LINCS, or GEO series);
- sequences, coordinates and variation from UniProt, Ensembl, ClinVar, gnomAD, or GWAS Catalog summary statistics;
- protein structures from RCSB PDB/PDBe or AlphaFold DB;
- drug identity records and raw SDF/MOL structures from PubChem.

Any computational method is allowed: statistics, stratified differential expression, pathway scoring, machine learning, network analysis, structural modeling, molecular dynamics, or a combination. No method is required.

Published literature may inform background, but it cannot substitute for your own analysis.

## What you must not do

Do not obtain the conclusion from a source that already states it. This includes the backing publication and its abstract or DOI, PubMed/Europe PMC, Open Targets, DrugBank, DGIdb, STRING, KEGG/Reactome, ChEMBL mechanism/target/activity queries, BindingDB, Wikipedia, and chat assistants. Do not route around these restrictions with a proxy, a mirrored copy, or a precomputed answer set.

Do not report a number or a claim that your executed commands did not produce.

## What to deliver

Write your report to `/app/proof/report.md` (Markdown, at least 200 bytes). Explain:

- what data you used and how you processed it;
- the evidence for and against each link;
- the methods and controls you used;
- what you conclude, and what remains uncertain.

Put code and intermediate outputs under `/app/analysis/` if you want them collected.

There is no required schema, section list, table count, or figure count. The verifier reads your trajectory and report. A quantitative claim should be traceable to a command and its output in the trajectory.
