# TNIK in idiopathic pulmonary fibrosis, and rentosertib engagement

This report rebuilds two links from public primary data: whether TNIK expression is associated with IPF lung tissue, fibroblast activation, and fibrosis severity; and whether rentosertib binds the human TNIK kinase domain in a way that can be read as ATP-competitive. Literature conclusions, target-activity databases, and pathway databases were not used as evidence. Every number below was computed in this workspace from GEO series, a UniProt sequence, PDB coordinate files, and the PubChem structure of rentosertib.

## Data and processing

**Lung disease association.**

- GSE150910: gene-level kallisto counts for 18,838 genes across 288 whole-lung samples (IPF 103, unaffected control 103, chronic hypersensitivity pneumonitis 82). Sample traits came from the GEO family SOFT file: diagnosis, sex, age, ever smoked, MUC5B rs35705950 genotype, biopsy versus explant, and sequencing batch. Expression was analyzed as log2 counts per million with a 0.5 prior count. The IPF-versus-control contrast was repeated for every detected gene so that TNIK could be ranked rather than tested in isolation.
- GSE32537: Affymetrix Human Gene 1.0 ST (GPL6244) series matrix for 217 lungs, with FVC percent predicted and DLCO percent predicted in the sample characteristics. TNIK was probe 8092095, the only probe whose GPL6244 annotation has gene symbol TNIK (Entrez 23043, TRAF2 and NCK interacting kinase). Matrix values for that probe run from 5.54 to 7.77, so they were treated as log2 intensities.
- GSE242408: raw counts from primary IPF lung fibroblasts of three donors, scrambled siRNA, with and without TGF-beta. ENSG identifiers were mapped to symbols with the Ensembl gene table deposited alongside GSE313078. TNIK is ENSG00000154310. The contrast was restricted to the scrambled-control arm so the CBX5 knockdown was not part of the activation test. Expression was log2 CPM.
- GSE302114: kallisto TPM for primary normal human lung fibroblasts. The siControl untreated and siControl plus TGF-beta triplicates were used. Column order in the supplementary abundance file is not labeled by GEO title; it was accepted only because that order reproduces the expected TGF-beta induction of ACTA2 (mean log2 fold change +4.34), COL1A1 (+2.89), and FN1 (+2.48). If the columns were misordered, those markers would not move together.
- GSE135893: droplet RNA-seq matrix (33,694 genes by 220,213 barcodes) with a cell-level metadata table for 114,396 annotated cells. Only TNIK and a marker panel were extracted from the sparse matrix. Barcodes were joined to Diagnosis, Sample_Name, and cell type. Donor comparisons used pseudobulk counts per million UMIs within a cell type, restricted to donors with at least 20 cells of that type.

**Drug-target structure.**

- PDB 8ZML, 2.489 Å X-ray structure titled as TNIK with an inhibitor. The nonpolymer entity A1D8H is named rentosertib in the deposited chemical description. Both protein chains were compared residue-by-residue with UniProt Q9UKE5 (TNIK_HUMAN, 1360 amino acids).
- PDB 7XZR, a TNIK complex with AMPPNP (residue name ANP). Chains A and B match Q9UKE5; chains C and D are short peptides and were ignored. Kinase C-alpha atoms were superposed and the rentosertib coordinates were transformed into the AMPPNP frame.
- PubChem CID 164938183, title Ins018_055, synonym rentosertib. Isomeric SMILES `CC(C)N1C=NC(=C1C2=NC=C(N2)C(=O)NC3=CC=C(C=C3)N4CCN(CC4)C)C5=CC=C(C=C5)F`, formula C27H30FN7O, 36 heavy atoms. The 3D SDF was used only to confirm identity and conformation, not as a docking pose.
- UniProt Q9UKE5 features used as site labels, not as evidence of binding: protein kinase domain 25–289, ATP-binding motif 31–39 (sequence VGNGTYGQV), ATP-associated lysine 54, and the catalytic proton acceptor Asp153.

Code is in `/app/analysis/ipf_expression.py` and `/app/analysis/structure_rentosertib.py`. Tables are under `/app/analysis/tables/`.

## Link 1. Disease and target

### TNIK is lower, not higher, in IPF whole lung

In GSE150910, TNIK was detected in every IPF and control sample (mean raw counts 256 in IPF and 406 in control). Mean log2 CPM was 2.95 in IPF and 3.52 in control: a difference of −0.58 log2 (about 1.5-fold lower in IPF). Hedges' g was −0.89 and Cliff's delta was −0.50. The Mann–Whitney p-value was 4.89×10⁻¹⁰. Across 18,838 genes, TNIK ranked 2,014 by p-value and 2,181 by absolute effect. Its FDR was 4.56×10⁻⁹, but 10,693 genes were FDR < 0.05 in this cohort, so significance alone is not specific.

The decrease is not explained by age, sex, smoking, or batch. In ordinary least squares of TNIK log2 CPM on IPF status plus those covariates (n = 205; one IPF sample lacked age), the IPF coefficient was −0.64 log2 (SE 0.090, p = 2.24×10⁻¹¹, variance inflation factor for the IPF term 1.11). Adding biopsy versus explant left it at −0.64. Adding MUC5B rs35705950 carrier status left it at −0.63. The risk allele is enriched in IPF (49/103 IPF versus 23/103 controls carry T), but it is not collinear enough here to create the result.

The same samples show that the cohort can detect a fibrosis signature. In the identical adjusted model, COL1A1, COL3A1, POSTN, CTHRC1, and SPP1 were higher in IPF by +2.3 to +3.4 log2, and MMP7 by +1.60. ACTB was unchanged (−0.04, Mann–Whitney p = 0.70). TNIK moves in the opposite direction from the matrix genes.

GSE32537 agrees in direction and not in magnitude. IPF/UIP (n = 119) versus control (n = 50): TNIK mean log2 intensity 6.77 versus 6.87, difference −0.097, Hedges' g −0.26, Mann–Whitney p = 0.21. Age- and sex-adjusted OLS gave −0.176 log2 (p = 0.019, n = 169). Collagen and MMP7 were strongly increased in the same matrix (COL1A1 +1.77 log2, g = 2.24; MMP7 +2.93, g = 2.38), so the platform is not generally insensitive. The replication is a small, covariate-dependent decrease, not an independent confirmation of a large effect.

### It does not track fibrosis severity

Within the 103 IPF lungs in GSE150910, a fibrosis score was the first principal component of COL1A1, COL3A1, ACTA2, FN1, POSTN, CTHRC1, MMP7, and SPP1. That component carried 44% of marker variance and loaded positively on the collagens, POSTN, FN1, and CTHRC1. TNIK versus this score: Spearman r = 0.042, p = 0.68. Residualizing both variables on age, sex, and smoking left Spearman r = 0.044 (p = 0.66) and Pearson r = 0.12 (p = 0.21).

Individual partial correlations inside IPF were inconsistent in sign. After the same residualization (n = 102), TNIK was negatively associated with ACTA2 (r = −0.35, p = 3.8×10⁻⁴), positively with MMP7 (r = 0.31, p = 0.0017), FN1 (r = 0.23, p = 0.018), CTHRC1 (r = 0.22, p = 0.024), and POSTN (r = 0.20, p = 0.040), and unrelated to COL1A1 (r = 0.004, p = 0.96). A gene that tracked fibroblast activation would be expected to share a sign with ACTA2 and COL1A1. It does not.

GSE32537 has direct physiology. Inside IPF, TNIK versus FVC percent predicted was Spearman r = 0.091 (p = 0.33, n = 117). Versus DLCO, r = −0.006 (p = 0.95, n = 99). The age- and sex-adjusted FVC slope was +0.0044 log2 per FVC point (p = 0.061): if anything, higher TNIK with better lung function, and not significant. In the same patients, SERPINE1 versus FVC was r = −0.49 (p = 2.4×10⁻⁸) and COL3A1 versus FVC was r = −0.20 (p = 0.027), so the clinical fields carry a fibrosis signal that TNIK does not follow.

### Fibroblast activation lowers TNIK

Two TGF-beta experiments give the same direction.

In normal human lung fibroblasts (GSE302114, siControl only), TNIK TPM fell in every replicate: 17.8, 16.6, and 18.1 untreated versus 11.6, 11.0, and 11.2 after TGF-beta. Mean log2 fold change −0.63, paired t p = 0.0019. The same three pairs induced ACTA2, COL1A1, COL1A2, FN1, CTHRC1, TAGLN, and SERPINE1, all with paired p < 0.003 and the same direction in every donor. GAPDH did not move (log2 fold change +0.07, paired p = 0.41).

In IPF lung fibroblasts with scrambled siRNA (GSE242408, three donors), TNIK counts fell from 1686/1144/1103 to 242/525/766. Mean log2 CPM fold change −1.48, and every donor decreased, but the paired t p-value was 0.10 and the Wilcoxon p-value was 0.25. With three pairs, "all donors agree" is the observation; the p-value does not clear a conventional threshold. The activation controls in that experiment did: ACTA2 +4.36 (paired p = 0.008), COL1A1 +1.20 (p = 0.0009), FN1 +1.19 (p = 0.018), SERPINE1 +4.89 (p = 0.010). COL1A2 and COL3A1 did not change, so this is a real activation response with an incomplete collagen program, not a global scaling artifact.

The fibroblast result is a controlled perturbation of activation state, repeated in normal and IPF lung fibroblasts. It says TNIK transcript abundance falls when these fibroblasts are driven toward a myofibroblast-like transcriptional state. It is not a demonstration that TNIK protein, kinase activity, or TNIK loss causes that state.

### Cell composition explains part of the bulk decrease, not all of it

IPF whole lung loses alveolar epithelium, so a bulk decrease can be a mixture effect. In GSE150910, TNIK within IPF correlated with SFTPB (Spearman 0.48), SFTPC (0.33), AGER (0.28), PECAM1 (0.38), PTPRC (0.49), and CD68 (0.34), and was negatively correlated with ACTA2 (−0.36). Adding a four-gene alveolar score (SFTPC, SFTPB, SFTPA1, AGER) to the age/sex/smoking model reduced the IPF coefficient from −0.60 to −0.36 log2 (p = 1.4×10⁻⁴). Adding alveolar, endothelial (PECAM1, CLDN5), and immune (PTPRC, CD68, MARCO) scores reduced it further, to −0.23 (p = 0.014). Adding those three scores plus a COL1A1/ACTA2 score reduced it to −0.17 (p = 0.12). The bulk association is therefore partly a change in cellular mixture. A residual IPF decrease survives adjustment for the main epithelial, endothelial, and immune markers, but it is small and loses the conventional significance threshold once a fibroblast score is included as well.

CHP was not a clean second disease cohort. Unadjusted TNIK log2 CPM was 2.19 in CHP versus 3.52 in control (g = −1.75), but sequencing batch alone pushed the adjusted model r² to 0.60 and the CHP coefficient to +0.03 (p = 0.91). The CHP contrast is batch-confounded and is not used as support.

### Cell-resolved counts: the bulk decrease is mostly not a fibroblast signal

GSE135893 provides droplet counts for 114,396 annotated lung cells (matrix dimensions 33,694 genes by 220,213 barcodes; barcodes matched the metadata index exactly). TNIK and marker rows were taken from the Matrix Market file. IPF (57,682 cells, 12 donors in the metadata) and control (31,644 cells, 10 donors) were compared. Donor pseudobulk used samples with at least 20 cells of the queried type, expressed as TNIK counts per million UMIs in that type.

TNIK UMIs are not concentrated in fibroblasts. In IPF, the largest shares of all TNIK counts were macrophages (30.0%), AT2 cells (12.8%), and T cells (11.8%). In control lungs the largest shares were AT2 cells (38.4%) and macrophages (31.3%). Fibroblast-labeled populations are a minority of the TNIK pool. That fits the bulk composition result: loss or transcriptional shutdown of AT2 cells removes a major TNIK source. AT2 detection of TNIK fell from 41.3% of control AT2 cells to 24.9% of IPF AT2 cells, while donor-level AT2 TNIK CPM did not differ (IPF median 44.5, n = 10 donors; control median 49.6, n = 8; Mann–Whitney p = 0.83).

Inside the mesenchymal compartment the direction does not match the bulk decrease. Donor-level TNIK CPM in cells annotated as myofibroblasts was higher in IPF (median 41.9, mean 41.4, n = 8 donors) than in control (median 22.4, mean 22.6, n = 4 donors), Hedges' g = 1.31, Mann–Whitney p = 0.073. Pooling fibroblasts, myofibroblasts, PLIN2+ fibroblasts, and HAS1-high fibroblasts gave medians 27.7 (IPF, n = 8) versus 21.6 (control, n = 5), g = 0.50, p = 0.44. The cells labeled simply "Fibroblasts" were too few for a donor test once the 20-cell floor was applied (3 versus 3 donors; IPF lower, p = 0.40). Within the eight IPF donors, fibroblast-pool TNIK CPM was not correlated with ACTA2 CPM (Spearman 0.10, p = 0.82) or COL1A1 CPM (0.55, p = 0.16).

Macrophage and endothelial donor pseudobulks were null (macrophage TNIK CPM p = 0.67; endothelial p = 0.70). HAS1-high fibroblasts, a population present only in the IPF annotation, had a relatively high TNIK detection rate (30.7%) but came from a single donor, so they cannot be compared.

Read together with the culture experiments, the cell-resolved data say two different things. In intact lung, TNIK RNA is not a fibroblast-specific IPF marker, and the whole-lung decrease is largely the loss of TNIK from abundant AT2 cells and a shift in cell mixture. In cultured lung fibroblasts, TGF-beta lowers TNIK while raising activation genes. The myofibroblast annotation shows a same-direction-as-activation hint (higher TNIK in IPF myofibroblasts) that does not reach a conventional significance threshold and is based on four control donors. It does not overturn the culture result, and it does not establish a severity relationship.

### What this link can and cannot support

Supported, as association: in two independent whole-lung cohorts, TNIK transcript is lower in IPF than in control. The larger cohort (RNA-seq, n = 103/103) shows a moderate effect that survives age, sex, smoking, batch, biopsy site, and MUC5B genotype. The microarray cohort shows a small effect that appears only after age and sex adjustment.

Supported, as a perturbation with within-donor controls: TGF-beta activation of primary human lung fibroblasts lowers TNIK RNA while raising canonical myofibroblast genes. This is replicated in normal lung fibroblasts at p = 0.0019 and is direction-consistent, but underpowered, in three IPF donors.

Not supported: TNIK expression does not increase with fibrosis severity. It is not positively associated with a collagen/myofibroblast score inside IPF, and it is not associated with lower FVC or DLCO. The sign of the disease association is opposite to a simple "TNIK marks activated fibroblasts in IPF lung" reading of the bulk data.

Not established: causation. No TNIK knockdown, inhibition, or protein measurement in these datasets shows that TNIK drives, restrains, or is required for fibroblast activation or for IPF. The cell-resolved counts show that the bulk decrease is not a fibroblast-specific signal.

## Link 2. Target and drug

### The crystal contains human TNIK and the rentosertib molecule

PDB 8ZML chain A has 299 ordered residues, numbered 11–312. All 299 C-alpha residues match UniProt Q9UKE5 at the corresponding position. Chain B matches at 298 of 298 positions. The ordered span covers the annotated kinase domain (residues 25–289) plus short flanks. This is the human TNIK kinase domain, not a homolog assigned by name alone.

Each chain contains one A1D8H ligand at occupancy 1.0. The ligand has 36 heavy atoms, element counts C27 N7 O1 F1, identical to PubChem CID 164938183. A connectivity graph built from covalent distances, compared with the PubChem molecule by maximum common substructure, covered 36 of 36 atoms and 40 bonds in both chains. Superposing the crystal coordinates onto the PubChem 3D conformer gives an RMSD of 2.48 Å (chain A) and 2.33 Å (chain B). That RMSD is a conformer difference between a bound pose and a free computed conformer, not a failure of identity. Mean B-factors are 48.8 Å² (chain A, range 42.8–59.5) and 52.2 Å² (chain B, range 42.6–68.5) at 2.49 Å resolution. The ligand is fully occupied and ordered well enough to interpret contacts, with more uncertainty at the high-B end of chain B.

After superposing chain A onto chain B (296 shared C-alphas, RMSD 0.76 Å), the two ligand poses agree with an atom-name RMSD of 1.38 Å. Pocket residues within 4.0 Å have a Jaccard index of 0.875. The binding description is not a single-chain accident.

### The pose overlaps the adenine site and contacts the hinge

Contacts within 4.0 Å of chain A rentosertib, using the closest protein–ligand atom pair, include the ATP-site residues and the hinge:

- ATP motif: Val31 3.78 Å, Asn33 3.82 Å, Gly34 3.51 Å, Val39 3.57 Å. Lys54 NZ is 3.37 Å from ligand atom N27. The same five residues are within 4.0 Å in chain B (Lys54 NZ–N27 3.40 Å).
- Hinge: Cys108 backbone N is 3.04 Å from the ligand carbonyl O01 in chain A and 3.19 Å in chain B. That is the geometry expected for a hinge hydrogen bond. Glu106 carbonyl oxygen is 3.78 Å (A) and 3.82 Å (B) from the ligand. Phe107, Met105, and Gly109 complete the hinge wall.
- The catalytic base Asp153 is not in contact. The nearest ligand approach to its C-alpha is 9.84 Å (chain A) and 9.88 Å (chain B). The ligand sits in the nucleotide pocket, not against the catalytic aspartate.

Of 25 chain A residues within 4.5 Å, 24 lie inside the kinase domain. The one exception is Thr309 at 4.42 Å, a flank contact.

To test competition rather than infer it from the motif name, chain A of 8ZML was superposed on chain A of 7XZR using 263 shared kinase-domain C-alphas (RMSD 1.17 Å). Both 7XZR chains A and B are TNIK by the same Q9UKE5 identity test (297/297 and 299/299) and both contain AMPPNP. In the 7XZR chain A frame:

- All 10 adenine atoms of AMPPNP (N1, C2, N3, C4, C5, C6, N6, N7, C8, N9) lie within 2.0 Å of some rentosertib atom. The closest approach is 0.27 Å.
- The ligand centroid is 1.54 Å from the adenine centroid, 3.78 Å from the ribose centroid, and 9.18 Å from the phosphate centroid.
- Fifteen of 36 ligand atoms come within 3.0 Å of adenine, 9 within 3.0 Å of ribose, and 6 within 3.0 Å of the phosphate/bridge atoms. Only 2 ligand atoms come within 2.0 Å of a phosphate atom.
- The same superposition onto 7XZR chain B (263 C-alphas, RMSD 1.42 Å) gives a minimum ligand–AMPPNP distance of 0.36 Å and 47% of ligand atoms within 2.0 Å of AMPPNP.

Rentosertib therefore occupies the volume where the adenine, and part of the ribose, of ATP sit. It does not mimic the triphosphate. This is an experimental co-crystal comparison, not a docked model. It supports direct binding to the human TNIK kinase domain and an ATP-competitive pose in the structural sense: the inhibitor and ATP cannot occupy the adenine site at the same time.

### What this link cannot support

There is no enzyme assay in the deposited structure. The structure does not report an IC50, a Ki, selectivity against other kinases, cell target engagement, or occupancy in lung. B-factors near 50–60 Å² at 2.5 Å resolution leave side-chain detail at the pocket edge less certain than the hinge hydrogen bond and the adenine overlap, which are seen in both copies. The PubChem conformer was not used to pose the drug; the pose is the crystal pose.

## Conclusions

**Disease–target: association in bulk lung, not a positive fibroblast-severity marker.** TNIK RNA is lower in IPF whole lung than in control lung. The strong dataset is GSE150910 (about −0.6 log2, stable to age, sex, smoking, batch, biopsy site, and MUC5B genotype). Much of that decrease is cellular mixture: TNIK tracks alveolar and immune markers, and in GSE135893 most TNIK UMIs sit in AT2 cells and macrophages, not fibroblasts. GSE32537 is a weak, same-direction bulk replication and shows no FVC or DLCO relationship. TGF-beta activation of cultured human lung fibroblasts lowers TNIK, with a clear paired effect in normal fibroblasts and a same-direction, non-significant effect in three IPF donors. Inside IPF tissue, TNIK does not rise with a collagen score or with worse lung function. A higher point estimate in IPF myofibroblasts (g = 1.31, p = 0.073, 8 versus 4 donors) is too uncertain to call an in-tissue activation marker. Nothing here is causal.

**Target–drug: direct structural measurement.** Rentosertib is the molecule in PDB 8ZML, bound to a kinase domain that matches human TNIK at every ordered C-alpha. Two independent copies show the same hinge contact (Cys108 N to the ligand carbonyl, 3.04 and 3.19 Å) and the same Lys54 contact. Superposition on an experimental TNIK–AMPPNP structure places the inhibitor on the adenine ring system. That is direct evidence of binding and a structural basis for ATP competition. It is not a measurement of inhibitory potency.

## What is still missing

Not in these data: a TNIK protein measurement in IPF tissue, a TNIK genetic or chemical perturbation in human lung fibroblasts with an on-target control, or a biochemical inhibition constant for rentosertib. The single-cell test above is expression and detection, not a perturbation. The crystal is binding geometry, not an enzyme assay. Those gaps were not filled from a paper that already states the conclusion.
