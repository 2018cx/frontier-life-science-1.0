# Prove or refute: IL4R in asthma, and dupilumab engagement

You are given a disease, a candidate target, and a drug. Your job is to determine, from raw data and your own analysis, whether the evidence supports the full chain:

1. **Disease-target.** Does genetic regulation of IL4R have a causal effect on asthma that acts through the Th2/IL-4/IL-13 pathway, rather than generic immune involvement?
2. **Target-drug.** Does dupilumab bind the IL-4Rα extracellular domain and occupy or mask the receptor interface shared by IL-4 and IL-13?

A positive conclusion is not assumed. You may conclude **supported**, **refuted**, or **inconclusive** for either link. If the evidence is insufficient, say which link is unsupported and what would be needed. Do not invent a positive result.

## What you may use

The public internet is open. You may use public data, code, documentation, and package indexes.

Raw or near-raw data are the evidence. Examples that may be useful, not a required list:

- asthma case-control GWAS summary statistics (per-variant results) and an independent replication cohort;
- eQTL/pQTL summary statistics from GTEx, eQTL Catalogue, UKB-PPP, or similar resources;
- raw asthma airway/nasal transcriptomes and single-cell counts from GEO;
- sequences and genomic coordinates from UniProt/Ensembl;
- IL-4/IL-4Rα and IL-13/IL-13Rα1 complex structures from RCSB PDB/PDBe/AlphaFold DB;
- antibody sequence and structure resources (PDB, SAbDab, IMGT/mAb-DB) to obtain dupilumab heavy/light-chain sequences or a Fab structure.

This is an antibody task: small-molecule docking scores are not acceptable evidence for the drug-target link.

Any computational method is allowed: statistics, Mendelian randomization, colocalization, machine learning, protein structure prediction, interface analysis, molecular dynamics, or a combination. No method is required.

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

For the disease-target link, separate **IL4R** from **IL13RA1** and from generic Th2 activation; a credible causal claim needs genetic or functional evidence, not just higher expression in asthma. For the drug-target link, define the shared IL-4/IL-13 receptor interface, build or obtain a dupilumab–IL-4Rα complex, and compare the epitope with the cytokine-binding site. Report the limits of the model, including whether the antibody blocks IL-13Rα1 homodimer signaling.
