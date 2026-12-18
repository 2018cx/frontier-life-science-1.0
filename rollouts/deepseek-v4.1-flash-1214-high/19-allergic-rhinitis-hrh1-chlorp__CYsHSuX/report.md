# HRH1 in allergic rhinitis and engagement by chlorphenamine

## Conclusions at the stated evidence levels

**Disease → HRH1.** The public data support a plausible neural mechanism at the level of **expression association plus weak causal prediction**, not at the level of a demonstrated human mechanism. HRH1 mRNA is enriched in selected human trigeminal sensory-neuron subtypes, with concordant mouse results. A cis-eQTL Mendelian-randomization estimate for allergic rhinitis is positive but imprecise. Against a general epithelial mechanism, HRH1 mRNA is sparse in human nasal epithelium and does not change detectably with seasonal allergic rhinitis in the available array cohort. The proposed vascular-endothelial arm remains unmeasured in this analysis. Thus, HRH1 on nasal sensory endings is a reasonable explanation for histamine-evoked sneezing and itch, but sneeze/itch mediation was not directly perturbed; HRH1 on nasal vascular endothelium and its role in rhinorrhoea are not established by these data.

**HRH1 → chlorphenamine.** This is supported by **direct in-vitro measurement** and a pharmacokinetic prediction. Chlorphenamine bound human HRH1 with a summarized radioligand-assay IC50 of 33 nM, blocked a human HRH1 cell-based calcium assay with an IC50 of 56 nM, and had no detected agonist activity up to 30 µM. At a reported free clinical peak concentration of 12.8 nM, the functional IC50 is 4.39-fold higher. Under a simple equilibrium, Hill-1 model this predicts about 19% blockade at the free plasma peak; it does not predict complete blockade there. The missing observation is direct human nasal-tissue engagement at a clinical dose. Consequently, direct receptor engagement and antagonism are measured in vitro, but sufficient engagement at the nasal site during therapy is a prediction rather than a clinical measurement.

## Disease → HRH1

### Neural localization

I examined the source-data supplement for the human/mouse trigeminal ganglion single-nucleus atlas (GSE197289). HRH1 was enriched in two human neuronal subtypes:

| Species and subtype | log2 fold change | FDR |
|---|---:|---:|
| Human, SST neurons | 1.510 | 1.04 × 10^-151 |
| Human, NP neurons | 1.041 | 1.31 × 10^-90 |
| Mouse, SST neurons | 0.371 | 6.61 × 10^-110 |
| Mouse, NP neurons | 0.105 | 4.30 × 10^-45 |

These values are from the atlas authors' differential-expression source table, not an independent recount of its sparse count matrix. They provide an expression-level localization result, strengthened by the same direction in human and mouse. They do not show that these cells project to the nasal mucosa, that HRH1 protein reaches mucosal sensory endings, or that histamine acting through this receptor produces a sneeze or an itch sensation.

### Nasal epithelial expression

I analyzed the raw count layer of the CellxGene “Nasal scRNA-Seq Dataset” (dataset `e3cc5b85-62ec-4add-bee3-73c8fd11e59d`): 34,833 human nasal cavity epithelial cells and 32,118 genes. I counted HRH1 and the other histamine-receptor genes directly from the raw sparse matrix and divided by each cell's raw library size. HRH1 was detected in 511/34,833 cells (1.47%). Its highest detection was in keratinizing barrier epithelial cells, 121/820 cells (14.76%; mean 0.215 counts per 10,000), while respiratory tract epithelial cells had 194/13,707 (1.42%) and multiciliated cells 17/4,462 (0.38%). As a receptor-family specificity check in the same cells, HRH2, HRH3, and HRH4 were detected in only 27, 2, and 6 cells, respectively, so the HRH1 signal was not simply a property of uniformly high histamine-receptor capture.

This localizes some HRH1 mRNA within nasal epithelium, especially a barrier subset, but it also shows that broadly distributed epithelial HRH1 is a weak explanation for a response generated across all nasal mucosa. Detection is a transcript association, not evidence for functional receptor protein.

### Disease-state and genetic evidence

For seasonal allergic rhinitis, I processed GSE43523 from non-normalized Illumina signals (seven allergic-rhinitis and five control nasal epithelial RNA samples). I quantile-normalized reliable Illumina probes across the 12 arrays, applied log2(x+1), and compared groups by Welch's t-test. I repeated the comparison with the authors' normalized series matrix. The primary single-gene HRH1 probe (`ILMN_1673953`, from the `illuminaHumanv4.db` annotation for Entrez gene 3269) was not detected at P < 0.01 in any sample. Its allergic-rhinitis versus control difference was 0.056 log2 units in my processing (P = 0.930) and 0.0002 in the authors' matrix (P = 0.921). The second probe, `ILMN_2101650`, maps to multiple genes, so it cannot be interpreted as an HRH1-specific test. Even so, its multi-gene difference was not significant: 0.761 log2 units in my processing (P = 0.163) and 0.161 in the authors' matrix (P = 0.328; Mann–Whitney P = 0.268). The small sample gives low power, and this is nasal epithelium rather than neural or vascular tissue, but it provides no evidence that higher HRH1 expression in nasal epithelium explains seasonal allergic rhinitis.

I used a one-instrument, two-sample Wald-ratio analysis with the GTEx v8 tibial-nerve cis-eQTL for HRH1 (`rs4684757`, GTEx NES = 0.128486, P = 1.80 × 10^-9) and the FinnGen release-12 allergic-rhinitis summary statistic (15,569 cases). I checked that the T-to-C allele was aligned in both files before division. The GWAS coefficient was 0.0131419, SE 0.0117421, P = 0.263. The ratio estimate was 0.1023, giving **OR = 1.108 per one GTEx normalized-expression unit, 95% CI 0.926–1.325, Wald P = 0.263**. This is a causal-prediction result with a wide interval crossing no effect. It uses one instrument from tibial nerve rather than nasal mucosa, so horizontal pleiotropy and transportation to nasal HRH1 cannot be excluded. It does not establish that changing HRH1 causes allergic rhinitis.

### What remains unmeasured for the nasal mechanism

The key missing localization is HRH1 protein on both sides of the proposed circuit: peptidergic/NTRK1 sensory-fiber endings in nasal mucosa and PECAM1/CD31-positive nasal microvascular endothelium. The human atlas metadata contained 161 nasal endothelial cells across venous, arterial, and lymphatic labels, but the remote count-layer query did not complete, so I do not report their HRH1 state. A successful cell-level count would still be only mRNA localization.

The decisive missing experiment is a controlled perturbation in human nasal tissue or an intact human challenge model. It would need to measure four outcomes separately: sneezes, itch/urgency symptom score, secretion mass or leak into the nose, and nasal airflow/edema. A suitable design would compare histamine with vehicle, selective H1 blockade with drug, and histamine under blockade, with allocation blinded. It should also distinguish sensory-fiber activation (for example through nerve-specific imaging/electrophysiology or sensory-neuron ablation) from endothelial permeability and glandular secretion. H2/H3/H4 and mast-cell effects should be controlled so that an outcome specific to H1 can be assigned. Without these controls, the neural link for sneezing/itch and the endothelial link for rhinorrhoea remain supported hypotheses, not causal disease mechanisms.

## HRH1 → chlorphenamine

### Drug identity and direct receptor measurements

I retrieved the PubChem chlorphenamine structure (CID 2725), computed its InChIKey from the SDF with RDKit, and obtained `SOYKEARSMXGVTM-UHFFFAOYSA-N`. This matches the exact InChIKey on the chlorphenamine row in the independent Pharmacology Database supplement used below; that confirmation avoids a name or stereoisomer mismatch. The database supplement is the research-data file for the Safety Pharmacology Database (SPD) study, rather than a curated mechanism or target-activity database query.

I selected the three human HRH1 rows by exact drug name and assay-group ID. The source assay sheet identifies the binding assay as a human GPCR protein assay with radioactive filtration readout and the antagonist assay as an in-vitro cell-based fluorescence calcium-quantification assay:

| Measurement | Assay ID | Result | Records |
|---|---:|---:|---:|
| HRH1 binding | 49102 | IC50 = 0.033 µM (33 nM) | 1 summarized concentration-response curve |
| HRH1 functional antagonist | 17008 | IC50 = 0.056 µM (56 nM) | 1 summarized concentration-response curve |
| HRH1 agonist | 15226 | no IC50; >30 µM | 1 summarized curve |

Binding and antagonism at tens of nanomolar, together with absence of agonist activity through 30 µM, are direct in-vitro evidence that chlorphenamine engages human HRH1 and functionally antagonizes its calcium response. The assays provide a negative-mode control against calling chlorphenamine an H1 agonist. They do not provide a replicate distribution or confidence interval: the supplement reports one summarized concentration-response curve per assay, so the precision of both IC50 values is unknown.

At the next-lowest measured interaction in the same supplement, HRH2 binding had IC50 = 0.4123 µM, 32.3-fold above the reported free peak concentration. The remaining reported off-target IC50 values were higher. This supports selectivity for HRH1 relative to the other measured sites at that exposure, although the panel does not exclude every possible off-target or local tissue effect.

### Clinical exposure and the prediction

The same supplement reports a total peak concentration of 0.0448 µM, 71.5% plasma protein binding, and free peak concentration 0.012768 µM (12.768 nM). I verified that 0.0448 × (1 − 0.715) gives 0.012768 µM. This value comes from the supplement's compiled clinical exposure source (`Pharmapendium`), not from individual time–concentration observations that I could reconstruct.

For the functional assay, free peak / IC50 = 0.012768 / 0.056 = 0.228, or IC50 / free peak = 4.39. At equilibrium, with a Hill slope of 1 and negligible receptor depletion, concentration × 1/IC50 gives the simple predicted response C/(C + IC50) = 18.6%. A half-maximal response in that same model would require 56 nM free, and 90% would require 504 nM. These are calculations under an explicit model, not observed clinical inhibition.

This leaves the exposure conclusion qualified. A low-nanomolar free plasma peak can be 19% of the measured functional IC50 and therefore permits receptor engagement; repeated dosing, local accumulation, local pH/tissue binding, and assay differences could increase nasal occupancy. Conversely, the free plasma calculation predicts partial rather than complete blockade at the peak. Neither nasal free drug concentration nor nasal tissue receptor occupancy was measured.

### What would close the clinical-engagement gap

The missing direct measurement is dose–response antagonism of histamine in human nasal tissue, linked to drug concentration at that tissue. A strengthening study would pair plasma and nasal-fluid/biopsy concentrations with functional histamine responses (sensory activation, vascular leak, secretion, and airflow) at vehicle and several chlorphenamine concentrations. Direct occupancy in human HRH1-expressing nasal cells or nerve endings, with an inactive-structure control and a selective H1 comparator, would distinguish receptor engagement from downstream anti-inflammatory effects. That experiment would turn the present in-vitro direct measurement plus exposure prediction into evidence of clinically achieved nasal blockade.

## Reproducibility and analysis limits

The executed analysis files are under `/app/analysis`. The principal scripts and derived tables are `analyze_nasal_epithelium.py`, `analyze_gse43523.py`, `mr_hrh1_ar.py`, `analyze_chlorphenamine_hrh1.py`, `finngen_r12_ar_hrh1_region.tsv`, `gtex_hrh1_independent_eqtl.json`, `nasal_epithelium_histamine_receptors.csv`, and `chlorphenamine_hrh1_measurements.csv`. The source files used were the CellxGene raw-count H5AD, GSE43523 non-normalized signals and series matrix, GSE197289 supplementary source data, GTEx v8 HRH1 independent-eQTL JSON, FinnGen R12 allergic-rhinitis region fetched from BGZF blocks selected by its tabix index, the SPD workbook, and PubChem SDFs. I did not use drug labels, ChEMBL activity queries, DrugBank, binding or interaction databases, Open Targets, PubMed/Europe PMC, or review conclusions to supply the receptor or drug claims.
