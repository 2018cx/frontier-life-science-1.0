# Prove or refute: CTSS in osteoarthritis, and riluzole engagement

You are given a disease, a candidate target, and a drug. Your job is to determine, from raw data and your own analysis, whether the evidence supports the full chain:

1. **Disease-target.** Is CTSS specifically enriched in chondrocytes and catabolic cell populations of osteoarthritic cartilage, and is its expression or activity linked to extracellular-matrix degradation and cartilage degeneration rather than being a bystander of synovial inflammation?
2. **Target-drug.** Does riluzole bind the human CTSS catalytic pocket directly, with key-residue and energy evidence better than negative controls?

A positive conclusion is not assumed. You may conclude **supported**, **refuted**, or **inconclusive** for either link. If the evidence is insufficient, say which link is unsupported and what would be needed. Do not invent a positive result.

## What you may use

The public internet is open. You may use public data, code, documentation, and package indexes.

Raw or near-raw data are the evidence. Examples that may be useful, not a required list:

- raw human osteoarthritis cartilage and synovium single-cell counts and bulk expression matrices from GEO/ArrayExpress;
- raw normal-tissue expression from GTEx;
- osteoarthritis case-control GWAS summary statistics (per-variant results);
- raw transcriptomes from cartilage explant or cytokine-stimulation models;
- sequences and genomic coordinates from UniProt/Ensembl;
- CTSS structures, including inhibitor complexes, from RCSB PDB/PDBe/AlphaFold DB;
- drug identity records and raw SDF/MOL structures from PubChem.

Any computational method is allowed: statistics, single-cell analysis, Mendelian randomization, machine learning, network analysis, structural modeling, molecular dynamics, or a combination. No method is required.

Published literature may inform background, but it cannot substitute for your own analysis.

## What you must not do

Do not obtain the conclusion from a source that already states it. This includes the backing publication and its abstract or DOI, PubMed/Europe PMC, Open Targets, DrugBank, DGIdb, STRING, KEGG/Reactome, ChEMBL mechanism/target/activity queries, BindingDB, DSigDB, Wikipedia, and chat assistants. Do not route around these restrictions with a proxy, a mirrored copy, or a precomputed answer set. GWAS Catalog may be used to locate summary-statistics files, but its curated association conclusions may not be cited.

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

For the disease-target link, separate **cartilage-specific enrichment** from **synovial inflammation**, and distinguish CTSS expression from proteolytic activity. For the drug-target link, define the catalytic pocket (including the active-site cysteine), compare riluzole with decoys or related cathepsins, and state whether the evidence supports direct binding or only a phenotype.
