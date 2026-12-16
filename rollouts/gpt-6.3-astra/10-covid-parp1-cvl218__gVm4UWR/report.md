# PARP1 in COVID-19 and CVL218: evidence reconstruction

## Scope and bottom line

I treated the disease-target and target-drug links separately. The evidence assembled here supports **SARS-CoV-2 infection-associated inflammatory transcription** in respiratory cell models, but it does **not establish PARP1 activation**. In the analyzed infection count data, PARP1 mRNA is unchanged early and tends to fall later. The data do not measure PARP1 protein, catalytic activity, PARylation, or cell death, and they do not test patient severity. Thus the disease-target link is **association for inflammation; insufficient evidence for PARP1 pathway activation, causality, or severity**.

For the drug link, I verified the public chemical identity of CVL-218 (mefuparib hydrochloride; free base mefuparib) and inspected a human PARP1 catalytic-domain structure bound to a different inhibitor. That is structural context only. This analysis produced **no CVL218–PARP1 binding measurement and no CVL218 catalytic-inhibition measurement**. Therefore direct engagement and interpretable inhibition remain unestablished here. **CVL218 is at an early clinical stage.**

## Data and processing

I downloaded the GEO supplementary read-count tables `GSE147507_RawReadCounts_Human.tsv.gz` and the human-cell count tables from GSE148729 (`Calu3_polyA_series1`, `Calu3_polyA_series2`, Caco-2, H1299, and alveolar epithelial cell counts). These are author-provided gene-level count tables, not raw FASTQ files. Files, analysis scripts, and outputs are under `/app/analysis/`. The download and processing scripts/results are `analyze_counts.py`, `summarize_expression.py`, `parp1_expression.txt`, and `gene_contrasts.csv`.

For each sample I calculated log2 counts per million with a 0.5 pseudocount: `log2((count + 0.5)/(library count total + 1) × 1,000,000)`. I compared infected and mock samples with Welch two-sample t-tests, using the infection/time labels in the GEO sample names. The table below reports selected contrasts from `gene_contrasts.csv`. They are exploratory, unadjusted p-values; small groups, unequal design details, and simple CPM normalization mean they should not be read as definitive differential-expression statistics. The independent GEO series are useful as convergence checks, not a substitute for biological replication across donors or clinical cohorts.

| Dataset / contrast | PARP1 Δ log2CPM | Other observed transcripts (Δ log2CPM) | Interpretation |
|---|---:|---|---|
| GSE147507, Calu-3 infection vs mock (Series 7; n=3/3) | −1.008 (Welch p=0.00055) | IFNB1 +10.519; IL6 +5.999; TNF +7.409; CXCL10 +6.067 | Strong inflammatory/interferon transcription accompanies lower PARP1 mRNA in this contrast. |
| GSE147507, NHBE infection vs mock (Series 1; n=3/3) | +0.079 (p=0.374) | IL6 +2.891 (p=0.0147); TNF +1.776 (p=0.0101) | PARP1 is not detectably changed; inflammation-associated transcripts rise. |
| GSE147507, A549 infection vs mock (Series 2; n=3/3) | −0.029 (p=0.710) | ISG15 +3.748; CXCL10 +2.269 | No PARP1 transcript response in this model despite antiviral-response transcription. |
| GSE148729, Calu-3 series 2, 4 h (n=4/2) | −0.002 (p=0.949) | IFNB1 +1.294 (p=0.520) | No early PARP1 change. |
| GSE148729, Calu-3 series 2, 12 h (n=4/2) | −0.251 (p=0.0366) | IFNB1 +8.891; TNF +5.377; CXCL10 +4.789 | Inflammation/interferon transcription increases while PARP1 transcript modestly falls. |
| GSE148729, Calu-3 series 1, 24 h (n=4/2) | −0.451 (p=0.00506) | IFNB1 +12.652; IL6 +5.686; TNF +7.450 | A second time course shows the same direction for PARP1 mRNA and inflammatory transcripts. |

The inflammation-associated observations provide **association**, not proof that PARP1 causes inflammation. PARP1 transcript abundance is not a proxy for enzymatic activation: activity can change without RNA changes, and RNA loss could reflect infection-related host shutoff or changing cell state. AIFM1 transcript decreased in several Calu-3 contrasts; NLRP3 and CASP1 transcript effects were model-dependent. Transcript abundance cannot establish inflammasome activation, PARP1-dependent parthanatos, or any other cell-death mechanism. No PAR polymers, NAD depletion, PARP1 cleavage/activity, cell-death markers, or PARP1 perturbation/rescue were measured in these analyses. The datasets are in vitro and do not contain clinical severity outcomes, so they provide no severity association.

## CVL218–PARP1 link

PubChem PUG REST identifies CID 117734810 as mefuparib hydrochloride (CVL-218) and CID 71488522 as the free base; the downloaded free-base SDF is saved as `mefuparib.sdf`. I also downloaded PDB 4UND, a human PARP1 catalytic-domain structure (residues 662–1011) crystallized with talazoparib. It confirms that a ligand-bound catalytic-domain structure and a defined inhibitor pocket are available, but talazoparib is not CVL218 and this structure says nothing about CVL218 affinity. No co-complex or direct binding assay for CVL218 was generated in this work. I did not report a docking score: a Vina installation attempt failed while building its Boost dependency, and docking in any case would remain a prediction rather than a binding observation.

The key missing observations are (1) direct physical engagement of purified human PARP1 catalytic domain by CVL218 (for example, a dose-dependent SPR, ITC, or equivalent binding measurement with suitable reference protein/compound controls), and (2) inhibition of PARP1 catalytic activity in a cell-free NAD+/substrate assay with a concentration-response curve, positive inhibitor control, and orthogonal readout. Cellular target engagement and PARylation measurements, plus selectivity against PARP-family enzymes, would establish whether biochemical engagement translates into cells and is interpretable as PARP1-specific. The evidence collected here cannot support either direct binding or catalytic inhibition.

## Evidence grade

- **Disease → inflammation:** association, supported by multiple infection-count datasets and inflammatory/interferon gene expression.
- **Disease → PARP1 activation / PARylation / cell death:** not established by these data; required protein/activity/PAR/cell-death measurements are absent.
- **PARP1 → inflammatory disease mechanism or severity:** not established; there is no PARP1 perturbation/rescue experiment here and no patient-severity analysis.
- **CVL218 → PARP1 direct engagement:** not established; only ligand identity and a structure with a different inhibitor were examined.
- **CVL218 → catalytic inhibition:** not established in this analysis; a controlled biochemical concentration-response assay is missing.

## Sources

- GEO GSE147507 supplementary human count table: `https://ftp.ncbi.nlm.nih.gov/geo/series/GSE147nnn/GSE147507/suppl/GSE147507_RawReadCounts_Human.tsv.gz`
- GEO GSE148729 supplementary count tables: `https://ftp.ncbi.nlm.nih.gov/geo/series/GSE148nnn/GSE148729/suppl/`
- PubChem PUG REST compound records for CID 71488522 and 117734810; free-base SDF downloaded from `https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/71488522/SDF`
- RCSB PDB 4UND coordinates: `https://files.rcsb.org/download/4UND.pdb`
