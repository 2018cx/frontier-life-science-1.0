# Prove or refute: BUB1 in malignant pleural mesothelioma, and BAY-1816032 engagement

You are given a disease, a candidate target, and a drug. Your job is to determine, from raw data and your own analysis, whether the evidence supports the full chain:

1. **Disease-target.** Is BUB1 a selective dependency in malignant pleural mesothelioma (MPM) cells relative to normal mesothelial cells, and is that dependency linked to spindle-assembly-checkpoint function and aneuploidy rather than universal overexpression in proliferating cells?
2. **Target-drug.** Does BAY-1816032 bind the human BUB1 kinase domain directly and produce an interpretable inhibition?

A positive conclusion is not assumed. You may conclude **supported**, **refuted**, or **inconclusive** for either link. If the evidence is insufficient, say which link is unsupported and what would be needed. Do not invent a positive result.

BAY-1816032 is a preclinical compound. State that explicitly in your report.

## What you may use

The public internet is open. You may use public data, code, documentation, and package indexes.

Raw or near-raw data are the evidence. Examples that may be useful, not a required list:

- raw CRISPR dependency scores, cell-line annotations, and expression matrices from DepMap/CCLE;
- annotations of MPM and normal mesothelial cell lines in CCLE;
- raw MPM expression and survival annotations from TCGA/GDC and GEO;
- raw normal-tissue expression from GTEx;
- raw public CRISPR screen count matrices, including MPM and normal mesothelial controls;
- sequences and genomic coordinates from UniProt/Ensembl;
- BUB1 and BUB1B structures from RCSB PDB/PDBe/AlphaFold DB;
- drug identity records and raw SDF/MOL structures from PubChem.

Any computational method is allowed: statistics, dependency modeling, machine learning, deep learning, network analysis, structural modeling, molecular dynamics, or a combination. No method is required.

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

For the disease-target link, separate **BUB1 overexpression** from **selective dependency**, and control for proliferation rate and lineage. BUB1 and BUB1B (BUBR1) are homologous; a BUB1 dependency claim should distinguish them. For the drug-target link, define the ATP pocket, compare BAY-1816032 with decoys or related mitotic kinases, and state whether the evidence supports direct binding or only a cellular phenotype.
