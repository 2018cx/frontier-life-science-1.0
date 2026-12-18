# MAPT/tau pathology in Alzheimer's disease and sildenafil engagement

## Conclusions

| Link | Verdict | Strongest support in the data | What the data do not establish |
|---|---|---|---|
| **AD tissue/progression to MAPT/tau** | **Association, with partial independent convergence; no causal support.** | MAPT transcript was modestly higher in AD than control hippocampus, while the predefined neuronal and injury composites did not change. MAPT was preserved relative to a neuronal-identity composite during Braak progression. | MAPT transcription did **not** rise per neuron as Braak stage advanced. The AD-versus-control effect was small, similar in Down-syndrome dementia, and inconsistent with the within-neuron progression direction. There is no perturbation or genetic causal test here. |
| **Sildenafil to human MAPT/tau** | **No direct-engagement evidence; only an indirect, downstream transcriptional response is observed.** | A dose series changed MAPT transcript at high concentrations, and the data also show a plausible cGMP-pathway transcriptional response. A raw co-crystal directly places sildenafil in the human PDE5 pocket. | No sildenafil co-structure or measured binding to tau was found. The MAPT transcriptional change was nonmonotonic, not tau-specific, and accompanied by a general high-dose stress response. It cannot distinguish PDE5 engagement from another drug effect, and it says nothing about tau phosphorylation, aggregation, or seeding. |

The disease link is therefore real at the level of tau pathology being used to stage AD and a small tissue-level association with MAPT expression, but it is not specific enough to call MAPT transcription a causal AD progression signal. The drug link to MAPT is unsupported at the direct-engagement level.

## Data and analysis

### Human AD brain: GSE147528

I downloaded all 20 raw 10x gene-by-nucleus count matrices from GEO. They represent paired superior-frontal and entorhinal tissue from 10 male donors with Braak stages 0 (three donors), 2 (four), and 6 (three). I retained nuclei with 500–7,999 detected genes and at least 500 counts, leaving **109,619 nuclei**. I clustered a sample stratified by tissue (up to 1,500 nuclei per sample), labelled clusters from their marker profiles, and assigned every nucleus from a 35-component representation of 3,000 variable genes. Five-fold cross-validation of the broad cell-type classifier was 0.993.

For statistical tests I summed raw counts within donor, region, and broad cell type before converting to log2 CPM. Thus a donor contributes one value per region and cell type, rather than thousands of nuclei acting as independent observations. Mixed models included region and a random donor intercept. The primary features were MAPT, a prespecified neuronal-identity composite (SLC17A7, CAMK2A, SATB2, GRIN1, SLC30A3, NEUROD6, SYN1, SNAP25, MAP2, TUBB3), and a neuronal-stress composite (HSPA1A, HSPB1, ATF3, DDIT3, HSP90AA1, SOD1). A donor-level analysis of 11,052 expressed genes provided a background distribution for MAPT's progression slope, and 9,999 Braak-label permutations provided a small-sample check. Code and outputs are in `../analysis/01_geo_tau_singlecell.py`, `../analysis/02_cluster_tau.py`, `../analysis/05_tau_label_models.py`, and `../analysis/06_tau_context.py`.

### AD compared with other dementias: GSE318560

This raw bulk RNA-seq table contains hippocampus from five controls, six AD cases, four Parkinson's disease dementia cases, and five Down-syndrome dementia cases. I normalized counts to CPM and modelled log2(CPM+1) against disease, age, sex, and postmortem interval. One bank indicator distinguished the Neuro-CEB samples. The full bank factor could not be fitted because the Cambridge and King's College banks occur only in Down-syndrome dementia, so residual bank confounding remains. The neuronal and injury composites above were tested in the same model. P values for disease contrasts are nominal. See `../analysis/04_cross_disease_bulk.py`.

### Human-neuron sildenafil perturbation: GSE254742

The raw table contains RNA-seq counts from one male AD-patient iPSC line differentiated to neurons. I mapped its Entrez identifiers with NCBI's Homo_sapiens.gene_info annotation. There are two samples at each concentration (DMSO, and 10, 25, 50, 75, or 100 µM sildenafil) after five days of treatment. I used log2 CPM, fitted a linear dose slope per 10 µM for 15,293 expressed, uniquely named genes, and applied Benjamini–Hochberg correction. I also inspected the six-dose means because a linear slope can hide a peak or toxicity. This archive contains counts, not tau protein, phosphorylation, or aggregation measurements. See `../analysis/03_sildenafil_rnaseq.py`.

I compared drug-response slopes with donor-level excitatory-neuron Braak slopes from GSE147528 for 13,488 shared genes. This is an independent perturbation-versus-disease-state comparison, although the iPSC neurons and aged excitatory neurons are not equivalent cell states. See `../analysis/09_drug_ad_alignment.py`.

### Drug and structural records

PubChem CID **135398744** is sildenafil with formula C22H30N6O4S. I downloaded its SDF and matched its heavy-atom graph to ligand VIA in the human PDE5A co-crystal **PDB 1UDT**. An exact RCSB component search for VIA returned six entries, all PDE4, PDE5, or PDE6 structures. I used RDKit for graph comparison and Biopython for contacts. For tau I used AlphaFold model AF-P10636-F1 and the AD brain paired-helical-filament structure PDB 5O3L. See `../analysis/07_structures.py` and `../analysis/08_structure_archive_search.py`.

## Link 1: AD tissue state and MAPT/tau

### What supports the link

In the independent hippocampal cohort, MAPT was **0.058 log2 CPM higher in AD than controls** (95% CI 0.012 to 0.104; nominal p=0.018). Parkinson's disease dementia had no MAPT difference (**0.002; p=0.91**). The AD change was not accompanied by a change in the prespecified neuronal composite (**0.022; p=0.75**) or injury composite (**0.019; p=0.83**). This is evidence for a small MAPT-associated AD tissue state that is not captured by those generic composites.

Within excitatory neurons, MAPT also declined more slowly than the broader neuronal-identity program. The difference, MAPT minus identity, increased by **0.124 log2 units per Braak stage** (SE 0.053; p=0.019). In inhibitory neurons the corresponding difference was 0.104 (SE 0.054; p=0.055). MAPT can therefore remain relatively preserved while other neuronal transcripts disappear.

### What argues against a strong or specific link

Cell composition changed substantially with Braak stage. In the QC-filtered data, the excitatory-neuron fraction averaged 0.676 at Braak 0, 0.366 at Braak 2, and 0.248 at Braak 6. Oligodendrocytes rose from 0.051 to 0.339 and microglia from 0.010 to 0.099. This makes an unadjusted bulk MAPT increase vulnerable to composition.

After pseudobulking within cell type, MAPT **decreased** with Braak progression in excitatory neurons: **−0.0496 log2 CPM per stage** (95% CI −0.0915 to −0.0076; p=0.0205). The inhibitory-neuron slope was **−0.0689** (95% CI −0.111 to −0.027; p=0.0014). Across six stages these slopes correspond to roughly 0.81-fold and 0.75-fold changes. Oligodendrocyte (0.089, p=0.31) and astrocyte (−0.007, p=0.92) MAPT did not track Braak stage. The neuronal-stress composite did not significantly rise in excitatory neurons (0.072 per stage; p=0.12).

The neuronal-identity composite fell by **−0.174 per stage** (p=0.0026), more than twice MAPT's decline. Thus MAPT is not uniquely lost, but neither does its transcription track tau progression upward. In the donor-level background analysis, MAPT's slope was only at the **27.7th percentile** among 11,052 expressed genes; 42.7% of expressed genes had a negative slope. Its donor-level correlation with Braak was r=−0.621 (exact permutation p=0.054). It is not an exceptional progression transcript.

The cross-disease specificity check also weakens a uniquely AD interpretation. Down-syndrome dementia had nearly the same MAPT elevation as AD (**0.058 log2 CPM; nominal p=0.066**), whereas Parkinson's disease dementia did not. This does not erase the AD signal, but it shows that the modest bulk elevation is not specific to AD among the dementias represented here. Age, postmortem interval, tissue bank, and small group sizes remain material limitations.

### Assessment

The strongest defensible statement is an **association**: AD is associated with a small tissue-level increase in MAPT, and tau pathology is by definition the outcome used to assign Braak stage in these tissues. That does not establish MAPT transcription as a cause of AD progression. The per-neuron result points in the opposite direction, the magnitude is small, and a second dementia group has the same bulk shift. This link does not reach prediction, perturbation with controls, causal inference, or direct pathology-to-protein measurement in the analysis.

## Link 2: Sildenafil and human MAPT/tau

### Direct target engagement

The structural record gives a direct positive control for sildenafil's PDE5 route. In PDB 1UDT, VIA matches the PubChem sildenafil graph and contacts **14 protein residues within 4 Å**: TYR612, HIS613, ASN661, TYR664, ALA767, ILE768, ALA779, VAL782, ALA783, LEU804, MET816, GLN817, GLY819, and PHE820. This is an observed co-crystal placement in human PDE5, not a docking prediction.

No analogous evidence exists for tau. All six RCSB entries containing sildenafil component VIA are phosphodiesterase structures. PDB 5O3L contains the ordered cross-beta core of an AD paired helical filament (residues 306–378) and no non-water heterogen. AlphaFold AF-P10636-F1 has 758 residues with mean pLDDT 49.2; **65.6% are below pLDDT 50 and only 7.5% reach 70**, consistent with a mostly flexible monomer. A docking pose onto that monomer or onto the fibril surface would therefore be a compatibility calculation, not evidence of binding. I did not use docking as engagement evidence.

This archive result is a negative structural observation, not proof that sildenafil cannot bind any tau species in cells. It establishes that the public structures provide no direct tau-engagement measurement.

### Downstream response in human neurons

The sildenafil dose series produced a dose trend for MAPT of **−0.101 log2 CPM per +10 µM** (p=0.015; FDR=0.052 across 15,293 genes). That number alone is misleading without the dose pattern. Mean log2(CPM+1) values at 0, 10, 25, 50, 75, and 100 µM were **5.15, 6.13, 5.70, 5.15, 5.27, and 4.48**. MAPT first rose, returned to control, then fell at the highest concentrations; the six-dose rank correlation was only −0.54 (p=0.27).

The response was not tau-selective. NEFM fell more strongly (−0.203 per 10 µM; FDR=0.012) and NEFL also fell (−0.140; FDR=0.049). Canonical stress-response transcripts rose sharply, including DDIT3 (+0.189; FDR<0.001) and ATF5 (+0.216; FDR<0.001). These changes indicate a broad high-dose response. PDE5A, GUCY1A1, GUCY1B1, and PRKG1 fell along the dose series, which is compatible with modulation of the cGMP pathway, but the transcriptional result cannot prove PDE5 occupancy in these cells. Among tau-associated regulators, GSK3B did not change (p=0.17), CDK5 rose (p=0.015; FDR=0.051), and DYRK1A rose (FDR=0.0015). Transcript abundance for these genes is not evidence of kinase activity or phospho-tau.

Across 13,488 genes, drug slopes had only a weak inverse correlation with the AD Braak slope (Spearman ρ=−0.090; gene-label permutation p=0.0001). Among 4,051 genes with drug-response FDR<0.05, only 46.2% changed in the same direction as the AD slope. The small magnitude and low directional agreement do not support broad reversal of the AD progression signature; the nominal permutation p also treats linked genes as exchangeable and should be read as descriptive.

### Assessment

The evidence supports **indirect perturbation and a downstream transcriptional phenotype** at high concentrations. It does not establish direct engagement of human MAPT or even establish that PDE5 was the mediator. The data contain no measurement of tau phosphorylation, oligomerization, aggregation, microtubule binding, or seeding.

## Observation needed for a stronger claim

A direct claim requires a biophysical binding measurement on explicitly defined human tau species: soluble monomer, defined repeat-domain constructs, and disease-relevant PHF/insoluble tau, with fibrils treated as a separate surface-binding question. Measure labeled sildenafil by at least two orthogonal methods, such as surface plasmon resonance and microscale thermophoresis or isothermal titration calorimetry. A specific binding result needs concentration dependence, a closely related inactive analog as a negative control, and competition; PDE5 and a known PDE5 inhibitor can serve as positive controls. Cell thermal proteome profiling or photoaffinity labeling could extend the result to a cellular target-engagement context.

If tau binding is detected, the functional test should measure site-specific phospho-tau, aggregation, and seeding in the same preparation with viability and total tau controls. A PDE5-mediated claim additionally needs PDE5 genetic or pharmacological perturbation and cGMP rescue. To test mediation of the observed MAPT transcriptional change, use multiple neuronal lines, replicate donors, nonlinear dose-response models, and an inactive sildenafil analog.

For the disease link, the missing observation is a controlled perturbation that changes MAPT or tau protein and shifts a specific AD pathology endpoint in the predicted direction, replicated across sexes and tauopathies. The present public data support only the smaller association stated above.
