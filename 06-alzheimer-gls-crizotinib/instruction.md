# Prove or refute: GLS in Alzheimer's disease, and crizotinib engagement

You are given a disease, a candidate target, and a drug. Your job is to determine, from raw data and your own analysis, whether the evidence supports the full chain:

1. **Disease-target.** Is GLS up-regulated with pathological stage in Alzheimer's disease (AD) brain, and is that up-regulation linked to glutamate excitotoxicity and astrocyte reactivity rather than generic neuroinflammation?
2. **Target-drug.** Does crizotinib bind the human GLS catalytic domain directly, and can the inverse relationship between its perturbation signature and the AD brain signature be computationally reproduced?

A positive conclusion is not assumed. You may conclude **supported**, **refuted**, or **inconclusive** for either link. If the evidence is insufficient, say which link is unsupported and what would be needed. Do not invent a positive result.

## What you may use

The public internet is open. You may use public data, code, documentation, and package indexes.

Raw or near-raw data are the evidence. Examples that may be useful, not a required list:

- raw AD brain expression matrices, sample metadata, and pathological staging (Braak, CERAD) from ROSMAP/MSBB;
- AD brain transcriptomes and single-cell/single-nucleus counts from GEO;
- raw brain tissue expression from GTEx;
- raw perturbation transcriptomes from LINCS L1000 / Connectivity Map (GEO GSE92742, GSE70138, or similar);
- sequences and genomic coordinates from UniProt/Ensembl;
- GLS structures from RCSB PDB/PDBe/AlphaFold DB;
- drug identity records and raw SDF/MOL structures from PubChem.

Any computational method is allowed: statistics, machine learning, deep learning, signature reversal, network analysis, structural modeling, molecular dynamics, or a combination. No method is required.

Published literature may inform background, but it cannot substitute for your own analysis.

## What you must not do

Do not obtain the conclusion from a source that already states it. This includes the backing publication and its abstract or DOI, PubMed/Europe PMC, Open Targets, DrugBank, DGIdb, STRING, KEGG/Reactome, ChEMBL mechanism/target/activity queries, BindingDB, DSigDB, Wikipedia, and chat assistants. Do not route around these restrictions with a proxy, a mirrored copy, or a precomputed answer set.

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

For the disease-target link, separate **stage-dependent expression** from **cell-type specificity** and **functional glutamate biology**; a generic neuroinflammation signature is a competing explanation. For the drug-target link, crizotinib is a multi-kinase inhibitor, so a GLS binding claim needs a direct structural or biophysical argument; a transcriptomic signature reversal is supportive only if the signature is specific and the direction is tested against controls.
