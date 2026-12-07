# Prove or refute: TNIK in idiopathic pulmonary fibrosis, and rentosertib engagement

You are given a disease, a candidate target, and a drug. Your job is to determine, from raw data and your own analysis, whether the evidence supports the full chain:

1. **Disease-target.** Is TNIK specifically associated with idiopathic pulmonary fibrosis (IPF) lung tissue and fibroblast activation, and does that association track fibrosis severity rather than generic inflammation?
2. **Target-drug.** Does rentosertib bind the human TNIK kinase domain directly and produce an interpretable ATP-competitive inhibition?

A positive conclusion is not assumed. You may conclude **supported**, **refuted**, or **inconclusive** for either link. If the evidence is insufficient, say which link is unsupported and what would be needed. Do not invent a positive result.

## What you may use

The public internet is open. You may use public data, code, documentation, and package indexes.

Raw or near-raw data are the evidence. Examples that may be useful, not a required list:

- raw IPF lung expression matrices, single-cell counts, and sample metadata from GEO/ArrayExpress/SRA/ENA;
- raw omics or functional measurements from GTEx, ENCODE, or DepMap;
- raw lung tissue data from TCGA/GDC usable as a control;
- sequences and genomic coordinates from UniProt/Ensembl;
- protein structures from RCSB PDB/PDBe/AlphaFold DB;
- drug identity records and raw SDF/MOL structures from PubChem.

Any computational method is allowed: statistics, machine learning, deep learning, reinforcement learning, network analysis, structural modeling, molecular dynamics, or a combination. No method is required. A simple, well-controlled analysis is acceptable; a sophisticated method that is not validated is not.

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

For the disease-target link, separate **association** (TNIK is more abundant or active in IPF lung), **specificity** (it is not just generic inflammation or fibrosis), and **functional/causal support** (perturbation, pathway activity, independent cohort, or genetic evidence). For the drug-target link, separate **binding** (a defined pocket and physical interaction), **mechanism** (ATP-competitive or otherwise), and **selectivity** (comparison with related kinases or decoys). Docking alone is not proof of binding; expression alone is not proof of causation.
