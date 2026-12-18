# TYK2 in TDP-43-pathology-positive Alzheimer's disease, and deucravacitinib

This chain is a preprint-level proposition, not a classical genetic or clinical result. The public measurements I could reanalyze do not carry it. The drug engages the TYK2 pseudokinase domain in a crystal structure. A TDP-43-positive versus TDP-43-negative comparison in AD brain is not in the files I could obtain, and the AD brain cohorts that are public do not show a selective type I interferon program.

## Link 1. Disease to target

**Asked:** in TDP-43-pathology-positive AD brain, is the type I interferon/TYK2 pathway specifically activated relative to justified controls?

**Strength: not established. The observation that would decide it is missing.**

### What is missing

I searched GEO/SRA for human brain series whose sample records stratify Alzheimer's disease by TDP-43, phospho-TDP-43, or LATE-NC and also measure the transcriptome. The only public series that actually does that split is GSE352490 (24 anterior hippocampus donors: 12 LATE-NC stage 0, 12 stage 2/3). It is a 480-gene Xenium panel. The panel annotation includes IFITM3, OAS3, STAT3, and TARDBP, and it does not include TYK2, JAK1, STAT1, STAT2, IRF9, MX1, OAS1, or ISG15. A 480-plex spatial panel cannot test this pathway.

Synapse/AMP-AD, where ROSMAP and Mayo clinical tables sometimes include TDP-43, returned a geographic block (HTTP 403, `GEO_RESTRICTION`) and was not used. No proxy was used.

What would be needed is a genome-wide bulk, single-nucleus, or proteomic matrix from AD brain with a neuropathological TDP-43 call on the same donors, and controls matched for amyloid, Braak/tau, age, sex, and cell composition. That comparison was not computed because the label is not in the public matrices I could download.

### What the available AD brain data do show

These are AD-versus-control or region-versus-region contrasts. They are not a TDP-43 contrast, and they go against a selective interferon/TYK2 activation claim.

**GSE104704.** Lateral temporal cortex RNA-seq, FPKM-like values supplied by GEO. Groups taken from the SOFT sample table: AD ("Aged, diseased", n=12), aged non-AD ("Old", n=10), young (n=8). For each gene I used log2(value + 0.1) and a two-sided Mann-Whitney test (normal approximation with tie correction). AD versus aged controls:

| feature | delta log2 median (AD − old) | p |
| --- | ---: | ---: |
| TYK2 | +0.36 | 0.048 |
| STAT1 | −0.59 | 0.0012 |
| MX1 | −0.54 | 0.015 |
| ISG15 | −0.54 | 0.065 |
| 34-gene IFN mean | −0.16 | 0.47 |

The 34-gene set was TYK2, JAK1/2/3, IFNAR1/2, STAT1/2, IRF1/7/9, MX1/2, OAS1/2/3, IFIT1/2/3, ISG15, IFI6, IFI27, IFI44, IFI44L, RSAD2, USP18, ISG20, XAF1, HERC5, DDX58, IFIH1, CXCL10, CXCL9, CCL5. A single nominal TYK2 increase sits next to decreases in STAT1 and MX1. The pathway score does not move. SNAP25 was lower in AD than in aged controls (delta log2 median −0.87, p=0.008), so neuronal loss is visible in the same matrix while the interferon score is not.

**GSE53697.** Dorsolateral prefrontal cortex, 9 AD versus 8 controls, author RPKM. Same test. TYK2 delta log2 median +0.05, p=0.92. The 34-gene mean was +0.18, p=0.25. GFAP and AQP4 were higher in AD (astrocyte score +0.85, p=0.009). The cohort can detect a glial shift and does not detect an interferon shift. It also has no TDP-43 label.

**GSE226901.** Temporal cortex RNA-seq counts (26,998 genes), converted to CPM. Ten AD donors were sampled as gray matter far from pathology, close to pathology, plaque-bearing, and tangle-bearing, plus 8 controls. This separates tau-rich tissue from plaque-rich tissue, which is the closest public design to a co-pathology contrast, and it is still not a TDP-43 contrast. Tangle versus far: TYK2 delta log2 median −0.05, p=1.0; IFN mean −0.08, p=0.82. Plaque versus control: TREM2 and C1QA rose sharply, STAT1 fell (delta −0.38, p=0.0025), TYK2 was +0.35, p=0.051, and the IFN mean was +0.28, p=0.091. All AD regions pooled versus control: TYK2 +0.25, p=0.068; IFN mean +0.17, p=0.23.

Across these three cohorts the consistent pattern is glial or complement change with amyloid/plaque, not a TYK2 or type I interferon program, and none of the cohorts classify TDP-43.

**Grade for link 1: association not shown for the claim that was asked.** The missing observation is differential expression, or a pathway score, in TDP-43-positive versus TDP-43-negative AD brain with the covariates above. A nominal TYK2 increase in one temporal-cortex contrast is not that observation and is contradicted by STAT1/MX1 in the same samples.

## Link 2. Target to drug

**Asked:** does deucravacitinib directly and selectively engage TYK2, and is that supported by structural or functional evidence?

**Strength: direct structural measurement of binding to the TYK2 JH2 domain. Selectivity versus JAK1/JAK2 is a structural inference from superposition, not a binding or enzymatic measurement. Functional selectivity of this molecule in cells was not in the public count matrices.**

### Chemical identity

PubChem CID 134821691, name deucravacitinib / BMS-986165. Formula C20H22N8O3. Connectivity SMILES `CNC(=O)C1=NN=C(C=C1NC2=CC=CC(=C2OC)C3=NN(C=N3)C)NC(=O)C4CC4`. The isomeric SMILES places three deuteria on the amide methyl. Heavy-atom count is C20 N8 O3.

PDB 6NZP (2.35 Å, deposited 2019-02-14, released 2019-07-31) is human TYK2 residues 575–869, the JH2 pseudokinase domain, UniProt P29597. The bound ligand LB7 is named in the entry as 6-cyclopropaneamido-4-{[2-methoxy-3-(1-methyl-1H-1,2,4-triazol-3-yl)phenyl]amino}-N-(2H)methylpyridazine-3-carboxamide. Non-hydrogen atom counts parsed from chain A of 6NZP.pdb are C20, N8, O3 (31 atoms), the same heavy-atom composition as deucravacitinib. This is the deuteromethyl form of that molecule, not a docking model.

### Direct contacts in 6NZP

Heavy-atom distances from chain A protein to LB7. Polar pairs at ≤3.5 Å:

| TYK2 atom | LB7 atom | distance (Å) |
| --- | --- | ---: |
| Lys642 NZ | O1 | 2.88 |
| Val690 N | N2 | 2.93 |
| Val690 O | N3 | 2.94 |
| Glu688 O | N5 | 2.98 |
| Arg738 NH2 | N6 | 3.07 |
| Ser758 OG | O1 | 3.15 |
| Gln597 O | N7 | 3.27 |

Nineteen residues have at least one heavy atom within 4 Å: Leu595, Gln597, Gly598, Val603, Val640, Lys642, Ala671, Thr687, Glu688, Tyr689, Val690, Glu691, His692, Gly693, Pro694, Arg738, Asn739, Leu741, Ser758. These are measured coordinates of a co-crystal, so this link is a direct binding observation for the JH2 domain.

### Selectivity versus JAK1 and JAK2

I did not use a docking score. I aligned UniProt JH2 windows (TYK2 575–869, JAK1 561–860, JAK2 536–812) and superimposed Cα atoms of JAK1 4L00 (apo JH2, 1.8 Å) and JAK2 4FVP (apo JH2, 2.01 Å, engineered) onto 6NZP. The rotation was checked on a synthetic case and on the internal distance matrices (Pearson 0.992 for JAK1, 0.989 for JAK2). Cα RMSD is 1.42 Å over 255 JAK1 pairs and 1.93 Å over 253 JAK2 pairs.

Of the 19 contact residues, 10 are identical in JAK1 and 10 are identical in JAK2. Substitutions on the TYK2 side of the pocket include Gln597Arg and Val603Ile and Thr687Glu and Tyr689Phe and His692Gly and Arg738Lys in JAK1, and Val603Ile, Val640Leu, Ala671Val, Thr687Gln, Tyr689Phe, Glu691Lys, His692Phe, Pro694Ser, and Arg738Lys in JAK2.

After superposition, several non-identical side chains land closer to LB7 than the TYK2 contact shell: JAK1 Arg591 2.09 Å, Ile597 2.34 Å, Glu667 2.07 Å; JAK2 Gln626 1.49 Å and Lys677 0.37 Å. Those distances are a rigid-body clash test on apo crystals. They are evidence that the same ligand pose is not complementary to the JAK1/JAK2 pockets as crystallized. They are not a Ki, IC50, or occupancy measurement, and side chains could move.

### Functional evidence, and what it is not

GSE146102 is mouse primary airway epithelium, Tyk2 knockout versus wild type, with IFN-α/β or IFN-λ. Normalized counts. At 3 ng/ml IFN-α/β, mean log2 fold change (treated+1)/(mock+1) and the fraction of the wild-type induced level retained in knockout:

| gene | log2 FC wild type | log2 FC Tyk2 KO | KO / wild-type induced level |
| --- | ---: | ---: | ---: |
| Mx1 | 5.16 | 1.89 | 0.076 |
| Mx2 | 4.29 | 1.88 | 0.079 |
| Ifit1 | 5.05 | 3.93 | 0.177 |
| Isg15 | 6.62 | 5.48 | 0.219 |
| Stat1 | 4.72 | 2.49 | 0.183 |
| Irf7 | 5.55 | 3.70 | 0.190 |

The same genes still induced with IFN-λ in the knockout (Mx1 log2 FC 4.16 in both genotypes; Isg15 6.01 wild type vs 6.90 knockout). This is a genetic perturbation with a matched cytokine control: TYK2 is required for a large part of the type I response and is dispensable for the type III response in this cell type. It does not show that deucravacitinib is the molecule doing it. The sample table for GSE146102 and GSE146103 has genotype and cytokine only. A public count matrix of deucravacitinib-treated versus JAK1/2-inhibitor-treated human cells was not in GEO. GSE252010 names deucravacitinib in the design but the deposited sample is one non-demultiplexed mouse spleen library, which cannot support a contrast.

**Grade for link 2: direct for engagement of TYK2 JH2 by the deuteromethyl compound that matches deucravacitinib; structural inference for selectivity over JAK1/JAK2; genetic, not pharmacological, evidence that TYK2 carries type I interferon signaling.** A selectivity claim at the level of the drug would need biochemical IC50 or occupancy across the four JAK kinase domains, or a controlled transcriptome comparing deucravacitinib with a JAK1/2 inhibitor.

## Conclusion

The two links do not meet in the public data.

1. Deucravacitinib (deuteromethyl form) is bound in the TYK2 JH2 pocket in PDB 6NZP, with several sub-3.2 Å polar contacts. That is a direct measurement. Selectivity versus JAK1 and JAK2 is suggested by non-identical pocket residues and rigid clashes after superposition, and is not itself a binding assay.
2. TYK2 is required for much of the type I interferon transcriptional response in one mouse epithelial knockout series, and is not required for the type III response there. That is a controlled genetic perturbation of the target, not a test of the drug.
3. No public expression matrix I could analyze splits Alzheimer's brain by TDP-43 pathology and measures this pathway. In three AD cohorts that lack that label, the interferon score is not increased, and STAT1 or neuronal markers often move in the other direction. The disease-target link stays weak because the decisive contrast was not available, not because a negative TDP-43 study was completed.

## Data and methods

Expression: GSE104704, GSE53697, GSE226901, GSE146102, panel annotation from GSE352490. Structures: PDB 6NZP, 4L00, 4FVP; sequences UniProt P29597, P23458, O60674. Ligand identity: PubChem CID 134821691. Tests and distances were computed in this workspace from those files; tables are under `/app/analysis/tables/`. Literature databases that state the chain were not used as evidence.
