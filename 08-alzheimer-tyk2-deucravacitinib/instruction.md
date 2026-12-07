# Prove or refute: TYK2 in TDP-43-type Alzheimer's disease, and deucravacitinib engagement

You are given a disease, a candidate target, and a drug. Your job is to determine, from raw data and your own analysis, whether the evidence supports the full chain:

1. **Disease-target.** In TDP-43-pathology-positive Alzheimer's disease (AD) brain, is the type I interferon/TYK2 pathway specifically activated, and does that activation fail to hold in TDP-43-negative cases?
2. **Target-drug.** Does deucravacitinib selectively bind the TYK2 JH2 pseudokinase domain, rather than acting as a pan-JAK inhibitor?

A positive conclusion is not assumed. You may conclude **supported**, **refuted**, or **inconclusive** for either link. If the evidence is insufficient, say which link is unsupported and what would be needed. Do not invent a positive result.

This proposition rests on a preprint and has a lower evidence grade than the classical genetic tasks. State that explicitly in your report.

## What you may use

The public internet is open. You may use public data, code, documentation, and package indexes.

Raw or near-raw data are the evidence. Examples that may be useful, not a required list:

- raw AD brain expression matrices, TDP-43 pathology annotations, and Braak/CERAD staging from ROSMAP/MSBB;
- raw AD brain single-cell/single-nucleus counts from GEO;
- raw CRISPR screen count matrices from neural cell-viability or perturbation screens in GEO;
- raw brain tissue expression from GTEx;
- sequences and genomic coordinates from UniProt/Ensembl;
- TYK2 JH2 and JAK1/2/3 structures from RCSB PDB/PDBe/AlphaFold DB;
- drug identity records and raw SDF/MOL structures from PubChem.

Any computational method is allowed: statistics, stratified differential expression, pathway scoring, machine learning, network analysis, structural modeling, molecular dynamics, or a combination. No method is required.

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

For the disease-target link, the key test is **stratification**: does the TYK2/interferon signal differ between TDP-43-positive and TDP-43-negative AD brains? A signal that is present in both is not specific to the proposed subtype. For the drug-target link, the JH2 pseudokinase domain is not the ATP pocket; docking only into the ATP site cannot establish the claimed mechanism or selectivity over JAK1/2/3.
