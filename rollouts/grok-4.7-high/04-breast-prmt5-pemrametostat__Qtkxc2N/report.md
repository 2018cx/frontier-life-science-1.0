# PRMT5 in ER-positive, RB-deficient breast cancer, and pemrametostat

Two links were tested from public measurements. Neither reaches the strength of the full published chain. PRMT5 is a broad fitness dependency in breast-cancer cell lines, not a dependency that appears selectively in ER-positive, RB-deficient models. Pemrametostat has the chemical shape of a SAM-site ligand and can be placed against the human PRMT5 cofactor pocket, but the pose is a prediction: no public co-crystal or direct binding measurement was analyzed here.

## 1. Disease–target

**Claim tested.** PRMT5 is a selective dependency in ER-positive, RB-deficient breast cancer.

**Strength: association only, and the selective part is not supported.** The data show a pan-breast fitness effect. They do not show that ER-positive, RB-deficient cells are the subgroup that depends on PRMT5.

### Data and processing

Fitness came from Project Score 2 combined Sanger/Broad scaled Bayesian factors, binary dependency calls, and fold-change values (`Project_Score2_fitness_scores_Sanger_v2_Broad_21Q2_20250624.zip` from the Cell Model Passports download index). Breast carcinoma models were taken from `model_list_20261013.csv` (tissue = Breast, cancer type containing Carcinoma). Where both a Sanger and a Broad screen existed for one model, the Sanger column was kept. That left 43 breast carcinoma models.

RB loss was called only from a loss-of-function mutation or a copy-number deletion in the Cell Model Passports mutation summary and CNV summary: nonsense, frameshift, essential splice, or a protein change ending in `*`, or `cn_category = Deletion` / total copy number below 0.5. The portal’s “Loss” label was not used, because it includes lines that still have about two copies.

ER status for the same models was taken from CCLE Affymetrix U133 Plus 2.0, BrainArray Entrez-gene summary, GEO series GSE36133, platform GPL15308. Probe IDs are Entrez IDs (`2099_at` = ESR1, `5925_at` = RB1, `10419_at` = PRMT5, plus PGR, ERBB2, GATA3, FOXA1). Thirty-three of the 43 CRISPR models matched a GSE36133 sample title. ESR1 is bimodal in this matrix: 26 lines sit at 4.2–4.9, and seven sit at 5.56–7.69. The high group is also high for PGR (median 8.27 vs 3.96) and GATA3 (median 11.00 vs 7.84), so the split is not a single-probe artifact. The threshold used was ESR1 ≥ 5.5.

As a separate tumor-level check, TCGA-BRCA HiSeqV2 log2 expression (Xena `TCGA.BRCA.sampleMap/HiSeqV2.gz`), GISTIC2 thresholded gene CN (`Gistic2_CopyNumber_Gistic2_all_thresholded.by_genes.gz`), and pan-cancer MC3 nonsilent gene calls were joined on sample barcodes. Primary tumors (`-01`) with GISTIC data: 1,078.

Comparisons are two-sided Mann–Whitney tests with a normal approximation and Cliff’s delta. No multiple-testing correction was applied to this focused gene set.

### Evidence

PRMT5 is an essential gene in the Project Score annotation (`common_essential = true`, `core_fitness_pancan = TRUE`). In the 43 breast lines, the scaled Bayesian factor is positive in 40/43 (median 4.82, range −6.19 to 20.63). The binary call is dependent in 40/43. Scaled score and fold change move together (Pearson −0.95): a higher scaled score is stronger depletion. Ribosomal controls are stronger still (RPL5 median 14.14, RPL11 median 15.28). RB1 itself is not a fitness gene in these lines (median −4.65, none positive).

Strict RB deficiency is rare and is not enriched for PRMT5 dependence:

| Group | n | PRMT5 scaled median | mean |
| --- | ---: | ---: | ---: |
| RB deletion or LOF mutation | 4 | 3.13 | 2.81 |
| Other breast lines | 39 | 4.99 | 6.63 |

Mann–Whitney z = −1.25, p = 0.21, Cliff’s delta = −0.38. The point estimate goes the wrong way for a selective dependency. The four lines are COLO-824 (copy number 0.25, score 1.57), DU-4475 (copy number 0, score −2.19, not called dependent), HCC1937 (essential splice, score 4.69), and MDA-MB-468 (copy number 0, score 7.18). Binary calls are 3/4 versus 37/39. WDR77, the MEP50 partner, has the same pattern (medians 3.13 vs 5.75, p = 0.23).

Among the 33 lines with microarray data, the seven ESR1-high lines are EFM-19, HCC1428, KPL-1, MCF7, MDA-MB-361, T47D, and ZR-75-1. None has an RB deletion or LOF mutation. Their RB1 expression is ordinary to high (6.99–8.97), not low. PRMT5 dependence is slightly higher in that ER-high group (median 5.43 vs 4.54; mean 9.15 vs 4.93; z = 1.81, p = 0.071, delta = 0.45) but every one of those lines is already inside the pan-breast essential distribution, and 24/26 ESR1-low lines are also binary-dependent. Spearman correlation of ESR1 expression with the PRMT5 score is 0.08; of RB1 expression with the PRMT5 score is −0.00. The three expression-matched RB-null lines are all ESR1-low, with scores −2.19, 4.69, and 7.18 (median 4.69 vs 4.88 in the other 30, p = 0.49).

So the cell-line matrix never contains the intersection the claim needs. There is no ER-positive, RB-deficient breast line in the matched set on which a selective dependency could be observed.

In primary TCGA-BRCA tumors the same intersection does exist, but only as expression and copy number, not as a dependency measurement. Using ESR1 ≥ 10 on the HiSeqV2 scale (834/1097 primary tumors are at or above 10; the distribution is bimodal), 22 ER-high tumors have GISTIC RB1 = −2 and 799 do not. RB1 mRNA is lower in the deleted tumors (median 8.99 vs 10.25, z = −5.47, p = 4.5×10⁻⁸), so the deletion call is biologically visible. PRMT5 mRNA is not meaningfully higher (median 10.64 vs 10.50, z = 1.78, p = 0.075, delta = 0.22). Spearman correlation of PRMT5 with RB1 inside ER-high tumors is −0.02. A broader RB-deficient definition (deep deletion, MC3 nonsilent call, or RB1 expression at or below the ER-high 10th percentile) gives 98 vs 723 tumors and the same null for PRMT5 expression (medians 10.58 vs 10.50, p = 0.082).

CDK4 and CCND1 dependence are lower, not higher, in the four RB-null lines (CDK4 delta −0.88, p = 0.0039; CCND1 delta −0.77, p = 0.012). That is a real contrast in the same matrix, and it argues against reading the PRMT5 null as a test that cannot see any RB-linked difference. It is not itself evidence that PRMT5 replaces CDK4/6.

### What is missing

A selective dependency would require a perturbation with controls inside ER-positive, RB-deficient breast cells: PRMT5 knockout or a PRMT5 inhibitor, compared with RB-proficient isogenic cells and with unrelated essentials, with growth measured. That experiment is not in the public screens used here. The four genomic RB-null lines are too few, and they are not ER-high. Tumor expression cannot substitute for a fitness assay. The link therefore stays an association: PRMT5 is required for fitness in most breast-cancer cell lines, regardless of ER and RB status.

## 2. Target–drug

**Claim tested.** Pemrametostat binds the human PRMT5 catalytic pocket directly and inhibits it.

**Strength: structural prediction. Not a binding measurement.**

### Identity

PubChem CID 90241742, title Pemrametostat. Formula C24H32N6O3, molecular weight 452.5, InChIKey `JLCCNYVTIWRPIZ-NRFANRHFSA-N`. The isomeric SMILES is `CC(=O)N1CCC(CC1)NC2=NC=NC(=C2)C(=O)NC[C@@H](CN3CCC4=CC=CC=C4C3)O`. The IUPAC name is 6-[(1-acetylpiperidin-4-yl)amino]-N-[(2S)-3-(3,4-dihydro-1H-isoquinolin-2-yl)-2-hydroxypropyl]pyrimidine-4-carboxamide. The 3D SDF was used as the ligand starting point.

The protein is human PRMT5, UniProt O14744, 637 amino acids, in the PRMT5:MEP50 crystal structures. The catalytic annotations on that entry are active-site residues Glu435 and Glu444 (proton donor/acceptor) and SAM-binding residues Tyr324, Lys333–Tyr334, Glu392, and Asp419–Met420. PDB 6CKC (2.80 Å, human PRMT5:MEP50 with LLY-283, ligand F5J) was the pocket template because F5J is a SAM-competitive nucleoside inhibitor sitting in that site. PDB 4GQB (A9145C, a SAM analog) was inspected only to confirm the cofactor site.

### What the structures support

F5J in 6CKC chain A occupies the SAM/catalytic site. Pocket residues within 8 Å of F5J include the UniProt SAM and active-site set: Tyr324, Phe327, Glu392, Lys393, Asp419, Met420, Glu435, Glu444, and the post-SET neighborhood around Cys449. A steric score of the deposited F5J coordinates against chain A atoms within 11 Å of the aminopyrimidine gives a clash sum of 0.06 Å and 0 hard clashes (overlap > 0.9 Å) with 131 contacts between 2.7 and 4.3 Å. That is the positive control for the scorer.

Pemrametostat and F5J share a 4-aminopyrimidine. The maximum common substructure is 7 atoms. Morgan fingerprint Tanimoto similarity (radius 2, 2048 bits) is 0.16 versus F5J, 0.14 versus the 4GQB SAM analog, and 0.14 versus SAM. The similarity is the ring, not the rest of the molecule. Pemrametostat replaces the ribose/phenyl of LLY-283 with a carboxamide, a hydroxypropyl linker, a tetrahydroisoquinoline, and an acetylpiperidine.

### Docking attempt, and why it is not binding

Three placements were run with RDKit conformers and a Lennard-Jones-like repulsion against the 6CKC pocket.

Unconstrained search around the F5J centroid left large overlaps (best clash sums about 19–29 Å, dozens of hard clashes).

Pinning the seven aminopyrimidine atoms onto F5J atoms N18, C8, N19, C12, N21, C9, and C11 (Kabsch RMSD 0.06 Å) and then moving the other atoms under repulsion, without bond restraints, produced poses with clash sums near 0. Those poses are invalid. Compared with a free UFF conformer of the same atom order, 19 of 68 bonds changed by more than 0.5 Å and the worst bond stretched by 4.59 Å (a 1.53 Å bond became 6.13 Å).

Repeating the anchored search with bond springs (force constant 80, 15 ETKDG/UFF conformers, 40 relaxation steps) keeps the anchor RMSD at 0 and mostly preserves bonds, but the ligand no longer fits. Best pemrametostat result: clash sum 22.8 Å, 20 hard clashes, and a worst bond distortion of 1.27 Å. The crystallographic ligand, put through the same anchored protocol from its ideal SDF, fits: best clash sum 1.44 Å, 0 hard clashes. A smaller unrelated molecule, ibuprofen, also enters this rigid pocket more easily (best clash 10.4) because it is small. Donepezil, which lacks the aminopyrimidine, does not (best clash 48.5). The scorer can therefore tell a true SAM-site ligand from a strained pose. It does not produce a clash-free, bond-intact pose of pemrametostat.

No hydrogen-bond inventory from the strained or bond-broken poses is reported. Those contacts were generated by distorting the ligand.

### What is missing

Direct binding would be a co-crystal or a biophysical measurement (SPR, ITC, NMR, or an enzyme assay with SAM competition) showing pemrametostat in this pocket and inhibiting methyl transfer. That experiment was not available as raw public data that this analysis could recompute. Docking, even if a later flexible-receptor run were clash-free, would still be a prediction.

## Conclusion

1. **Disease–target.** PRMT5 knockout depletes most breast-cancer cell lines in Project Score, including ER-low lines. ER-high lines in GSE36133 are at least as sensitive, but none of them is RB-deficient. The few RB-deleted breast lines are not more PRMT5-dependent. In TCGA primary tumors, RB1 deep deletion lowers RB1 expression and does not raise PRMT5 expression. Selective dependence in ER-positive, RB-deficient disease is not established. Missing experiment: PRMT5 perturbation in isogenic ER-positive RB-deficient versus RB-proficient breast cells.

2. **Target–drug.** Pemrametostat is a defined 4-aminopyrimidine carboxamide, and human PRMT5 has a crystallographic SAM/catalytic pocket that binds LLY-283. Placing pemrametostat on that pocket without breaking its bonds causes substantial steric overlap, whereas LLY-283 does not. The drug–pocket link is a structural hypothesis, not a demonstrated binding event. Missing experiment: a co-crystal or a direct binding/enzyme measurement.

The two links do not reinforce each other. A pan-cancer essential gene plus an unproven pocket fit is not evidence that this compound is a selective therapy for ER-positive, RB-deficient breast cancer.
