# Prove or refute: PARP1 in COVID-19, and CVL218 engagement

You are given a disease, a candidate target, and a drug. Your job is to determine, from raw data and your own analysis, whether the evidence supports the full chain:

1. **Disease-target.** Are PARP1 and its PARylation/cell-death pathway activated during SARS-CoV-2 infection, and are they linked to innate immunity, inflammation, and disease severity rather than generic stress?
2. **Target-drug.** Does CVL218 bind the human PARP1 catalytic domain directly and produce an interpretable catalytic inhibition?

A positive conclusion is not assumed. You may conclude **supported**, **refuted**, or **inconclusive** for either link. If the evidence is insufficient, say which link is unsupported and what would be needed. Do not invent a positive result.

CVL218 is at an early clinical stage. State that explicitly in your report.

## What you may use

The public internet is open. You may use public data, code, documentation, and package indexes.

Raw or near-raw data are the evidence. Examples that may be useful, not a required list:

- raw respiratory-tract and PBMC transcriptomes and single-cell counts from COVID-19 patients in GEO/ArrayExpress/SRA/ENA;
- raw expression data from in vitro SARS-CoV-2 infection models;
- raw lung and immune-cell omics from GTEx and ENCODE;
- sequences and genomic coordinates from UniProt/Ensembl;
- PARP1 catalytic-domain and SARS-CoV-2 nucleocapsid (N) protein structures from RCSB PDB/PDBe/AlphaFold DB;
- drug identity records and raw SDF/MOL structures from PubChem.

Any computational method is allowed: statistics, pathway scoring, machine learning, deep learning, network analysis, structural modeling, molecular dynamics, or a combination. No method is required.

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

For the disease-target link, distinguish **PARP1 expression** from **PARP1 catalytic activity/PARylation**, and control for disease severity, sampling site, and treatment background. For the drug-target link, define the NAD+ binding pocket, compare CVL218 with PARP2/PARP3 and decoys, and if the data suggest a second mechanism (SARS-CoV-2 N protein binding), model it separately rather than conflating the two.
