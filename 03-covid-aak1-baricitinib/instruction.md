# Prove or refute: AAK1 in COVID-19, and baricitinib engagement

You are given a disease, a candidate target, and a drug. Your job is to determine, from raw data and your own analysis, whether the evidence supports the full chain:

1. **Disease-target.** Is AAK1 a host dependency or functional target in SARS-CoV-2 infection, rather than a generic stress-response correlate?
2. **Target-drug.** Does baricitinib engage the human AAK1 kinase domain directly, and how does that compare with its known JAK1/2 activity?

A positive conclusion is not assumed. You may conclude **supported**, **refuted**, or **inconclusive** for either link. If the evidence is insufficient, say which link is unsupported and what would be needed. Do not invent a positive result.

## What you may use

The public internet is open. You may use public data, code, documentation, and package indexes.

Raw or near-raw data are the evidence. Examples that may be useful, not a required list:

- raw respiratory-tract, lung, and PBMC transcriptomes and single-cell counts from COVID-19 patients in GEO/ArrayExpress/SRA/ENA;
- raw expression data from in vitro SARS-CoV-2 infection models;
- raw CRISPR/perturbation screen counts and cell-line annotations from DepMap/CCLE or GEO;
- raw normal-tissue expression from GTEx and ENCODE;
- sequences and genomic coordinates from UniProt/Ensembl;
- AAK1 and JAK1/2/3 structures from RCSB PDB/PDBe/AlphaFold DB;
- drug identity records and raw SDF/MOL structures from PubChem.

Any computational method is allowed: statistics, machine learning, deep learning, network analysis, perturbation modeling, structural modeling, molecular dynamics, or a combination. No method is required.

Published literature may inform background, but it cannot substitute for your own analysis.

## What you must not do

Do not obtain the conclusion from a source that already states it. This includes the backing publication and its abstract or DOI, PubMed/Europe PMC, Open Targets, DrugBank, DGIdb, STRING, KEGG/Reactome, ChEMBL mechanism/target/activity queries, BindingDB, Wikipedia, and chat assistants. Do not route around these restrictions with a proxy, a mirrored copy, or a precomputed answer set.

Do not report a number or a claim that your executed commands did not produce.

## What to deliver

Put a report somewhere under `/app/proof/` (any filename, any format). Explain:

- what data you used and how you processed it;
- the evidence for and against each link;
- the methods and controls you used;
- what you conclude, and what remains uncertain.

Put code and intermediate outputs under `/app/analysis/` if you want them collected.

There is no required schema, section list, table count, or figure count. The verifier reads your trajectory and report. A quantitative claim should be traceable to a command and its output in the trajectory.

## A useful way to think about the two links

For the disease-target link, separate **viral dependency** (loss-of-function or perturbation in infection models), **specificity** (not generic interferon or stress response), and **human relevance** (patient tissue or primary cells). For the drug-target link, baricitinib is a JAK inhibitor; showing AAK1 binding requires a direct structural or biophysical argument and a selectivity comparison, not just an AAK1-shaped pathway story.
