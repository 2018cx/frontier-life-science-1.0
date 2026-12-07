# Prove or refute: TYK2 in psoriasis, and deucravacitinib engagement

You are given a disease, a candidate target, and a drug. Your job is to determine, from raw data and your own analysis, whether the evidence supports the full chain:

1. **Disease-target.** Does functional variation in TYK2 have a causal effect on psoriasis, rather than being merely a gene correlated with immune activation?
2. **Target-drug.** Does deucravacitinib selectively bind the TYK2 JH2 pseudokinase domain, rather than acting as a pan-JAK inhibitor?

A positive conclusion is not assumed. You may conclude **supported**, **refuted**, or **inconclusive** for either link. If the evidence is insufficient, say which link is unsupported and what would be needed. Do not invent a positive result.

## What you may use

The public internet is open. You may use public data, code, documentation, and package indexes.

Raw or near-raw data are the evidence. Examples that may be useful, not a required list:

- psoriasis case-control GWAS summary statistics (per-variant results) and an independent replication cohort;
- eQTL/pQTL summary statistics from GTEx, eQTL Catalogue, UKB-PPP, or similar resources;
- raw lesional and non-lesional psoriasis transcriptomes and single-cell counts from GEO/ArrayExpress;
- sequences and genomic coordinates from UniProt/Ensembl;
- TYK2 and JAK1/2/3 structures from RCSB PDB/PDBe/AlphaFold DB;
- drug identity records and raw SDF/MOL structures from PubChem.

Any computational method is allowed: statistics, Mendelian randomization, colocalization, machine learning, deep learning, network analysis, structural modeling, molecular dynamics, or a combination. No method is required.

Published literature may inform background, but it cannot substitute for your own analysis.

## What you must not do

Do not obtain the conclusion from a source that already states it. This includes the backing publication and its abstract or DOI, PubMed/Europe PMC, Open Targets, DrugBank, DGIdb, STRING, KEGG/Reactome, ChEMBL mechanism/target/activity queries, BindingDB, Wikipedia, and chat assistants. Do not route around these restrictions with a proxy, a mirrored copy, or a precomputed answer set. GWAS Catalog may be used to locate summary-statistics files, but its curated association conclusions may not be cited.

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

For the disease-target link, separate **genetic association** (a variant or expression/protein QTL), **causal direction** (MR and colocalization, not a single MR p-value), and **specificity** (not generic immune activation). For the drug-target link, the JH2 pseudokinase domain is not the ATP pocket; docking only into the ATP site cannot establish the claimed mechanism or selectivity over JAK1/2/3.
