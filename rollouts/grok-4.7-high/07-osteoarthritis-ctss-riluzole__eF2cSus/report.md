# CTSS in osteoarthritic cartilage, and riluzole

Two links were tested from raw public measurements. The disease–target link is an association with a consistent within-sample pattern, not a causal demonstration that CTSS drives matrix breakdown. The target–drug link stops at a non-specific predicted pose. Nothing here measures riluzole binding to, or inhibition of, human CTSS.

## Data and processing

Bulk cartilage RNA-seq: GEO GSE114007 raw integer counts (`GSE114007_raw_counts.xlsx`), 18 Outerbridge grade-1 and 20 grade-4 knee articular-cartilage samples. Sample age, sex, and grade came from the GEO family SOFT file. Library sizes were 2.17–11.13 million counts. Expression was log2(CPM + 1). Differential expression was a gene-wise Welch test on log2 CPM, Benjamini–Hochberg FDR across 23,710 genes, plus Mann–Whitney on the same values. Because grade is strongly collinear with age (point-biserial r = 0.818, p = 3.6e-10; grade-4 mean age 66.2 years, grade-1 mean age 36.6 years), a second model was ordinary least squares of log2 CPM on grade + age + sex.

A second bulk matrix, GSE168505, has three non-arthritic and four OA cartilage samples. Values are already normalized, not raw counts. CTSS was compared on log2(expression + 1) with a Welch test. With n = 7 this series can only be supportive.

Paired OA single-cell cartilage: GSE152805, three donors, medial tibial (MT) versus outer lateral tibial (oLT) plateau. The same QC and cartilage-like call were applied, and CTSS was compared within donor.

Single-cell normal versus OA cartilage: GSE169454 filtered 10x matrices, three non-arthritic and four OA donors (66,436 cells after QC: 500–60,000 UMIs and at least 200 detected genes). Only the genes needed for scoring were loaded. Cartilage-lineage pseudobulk CPM used total UMIs as the denominator. States were assigned inside each donor from the top quintile of marker scores. CTSS was not part of any marker panel. Panels were homeostatic chondrocyte (COL2A1, ACAN, SOX9, COMP, COL9A1, COL11A1), PRG4, hypertrophic (COL10A1, IBSP, MMP13, RUNX2), fibrotic (COL1A1, COL1A2, COL3A1, ASPN, POSTN), catabolic (MMP13, ADAMTS5, ADAMTS4, MMP1, MMP3, TNFAIP6), and immune (PTPRC, LYZ, CD68, HLA-DRA, FCGR3A, LST1, CD74). Priority was immune, then hypertrophic, fibrotic, other catabolic, then homeostatic. Donor was the unit for OA-versus-normal tests. Within a donor, cell-level Spearman correlations and Fisher exact tests of CTSS detection were used only as descriptive enrichment, because cells are not independent.

Structure and ligand: UniProt P25774; PDB 2HXZ chain A, mature cathepsin S with non-peptidic inhibitor H7J; PubChem CID 5070 for riluzole (6-(trifluoromethoxy)-1,3-benzothiazol-2-amine). The crystal numbering matches the mature chain that starts at precursor residue 115. Catalytic Cys25, His164, and Asn184 are precursor residues 139, 278, and 298. The catalytic shell was the 75 protein atoms within 5 Å of crystallographic H7J. A size-matched control shell (75 atoms, 9 Å around Lys44, more than 18 Å from Cys25) was used as a non-pocket surface. Ligands were embedded with ETKDGv3, relaxed with UFF, then rigid-body searched (four seeds, 140 random rotations and translations). The score is a clipped Lennard-Jones term plus a simple hydrogen-bond bonus. It is not a calibrated affinity. Poses with more than two steric clashes were excluded from the summary. Decoys were acetamide, biphenyl, caffeine, ibuprofen, and 2-aminobenzothiazole. Morgan fingerprint Tanimoto similarity to riluzole was 0.026, 0.081, 0.077, 0.057, and 0.444.

A knee-OA GWAS summary file (GCST007090) was located but was not sorted by chromosome, and the download had not finished when this report was written. No genetic association result is claimed.

## Disease–target

### Bulk OA versus low-grade cartilage

In GSE114007, mean log2 CPM of CTSS was 3.36 in grade 4 and 2.66 in grade 1 (difference 0.70). Welch p = 0.048, Mann–Whitney p = 0.045, genome-wide rank 5,979 of 23,710, FDR = 0.19. CTSS does not survive multiple-testing correction. The same matrix does recover canonical OA shifts that do: COL1A1 log2 fold change 5.05 (FDR 9.4e-7), TNFAIP6 4.21 (FDR 1.1e-5), MMP13 3.33 (FDR 8.6e-5), CTSC 2.62 (FDR 1.8e-5), ADAMTS5 1.82 (FDR 0.0039), CTSK 0.94 (FDR 0.0033), SOX9 −2.17 (FDR 1.9e-7).

After age and sex adjustment, the CTSS grade coefficient was 0.747 (SE 0.593, p = 0.216). Age itself was not significant for CTSS (p = 0.85), but grade and age are too collinear for this model to isolate a disease effect. The adjustment removes the nominal unadjusted signal. It does not create a positive one.

Spearman correlation of CTSS with MMP13, ADAMTS5, COL1A1, and CTSK remained after residualizing age and sex (rho 0.44, 0.47, 0.44, and 0.43; p = 0.0058, 0.0029, 0.0054, and 0.0077). Correlation with SOX9 was negative (rho −0.35, p = 0.029). These are co-expression patterns across 38 samples, not evidence that CTSS cleaves matrix.

GSE168505 points the same way with very small n. Mean raw normalized CTSS was about 1,190 in OA and 206 in non-arthritic cartilage (log2 difference 2.71, Welch p = 0.034, Mann–Whitney p = 0.057). MMP13 and CTSK moved in the same direction. This series shares the same tissue contrast and cannot repair the age confounding or the FDR result in GSE114007.

### Single-cell cartilage

In GSE169454 cartilage-lineage pseudobulk, CTSS log2(CPM+1) was 3.88, 4.60, 2.70, and 4.08 in the four OA donors and 3.36, 2.24, and 2.79 in the three non-arthritic donors (mean difference 1.02, Welch p = 0.10, Mann–Whitney p = 0.23). Detection was low in every donor: 5.6–14.2% of cartilage-lineage cells. MMP13 and ADAMTS5 in the same pseudobulks separated cleanly (log2 differences 5.11 and 2.87, Welch p = 4.8e-4 and 2.2e-4). CTSK did not (difference −0.14, p = 0.63). So the dataset can detect a catabolic shift, and CTSS is only a weak, non-significant donor-level increase.

Within donors, CTSS detection was higher in the catabolic-other state than in homeostatic-high cells in all seven donors (odds ratios 1.39–5.56, median 2.42; Fisher p < 0.05 in five of seven). Immune-high cells were also enriched in all seven (median OR 1.74; five of seven p < 0.05). Fibrotic-high cells were enriched more modestly (median OR 1.52). Hypertrophic-high cells were inconsistent (OR from 0 to 3.79). Mean within-donor Spearman rho between CTSS and the catabolic score was 0.13 in OA and 0.07 in non-arthritic cells. Rho with the immune score was similar (0.14 in OA). These correlations are statistically detectable because there are thousands of cells, and they are small.

An earlier absolute-threshold classifier was discarded. It called more than 88% of QC cells “superficial” because PRG4 is broadly detected, so it could not resolve states.

The rare cells with a strong immune score and little matrix score are too few for a donor-level test (one normal cell; 1, 15, and 7 cells in three OA donors). In the two OA donors with more than five such cells, CTSS detection was 7/15 and 4/7, with pseudobulk CPM in the hundreds, far above cartilage-lineage CPM. That is a hint that a non-chondrocyte minority can carry a disproportionate share of CTSS, not a quantification of its contribution.

### Paired damaged versus less-damaged OA cartilage

GSE152805 has three OA knees with cartilage from the medial tibial plateau (more damaged in this series) and the outer lateral tibial plateau (less damaged). After the same QC, nearly all cells were cartilage-like (about 3,100–6,200 cells per sample). Immune-like cells were essentially absent except in medial sample 116, where 33 cells had very high CTSS (detection 32/33, CPM about 1,192) while the cartilage-like cells from that sample had CTSS CPM 8.9.

In cartilage-like pseudobulk, CTSS log2(CPM+1) was not higher on the medial side. Medial minus outer-lateral differences were −0.85, +0.38, and −1.31 in donors 113, 116, and 118. The same three donors did show the expected damage-associated shift for other genes: MMP13 differences +1.19, +1.31, +0.24; ADAMTS5 +1.54, +2.34, +3.13; COL1A1 +5.47, +8.68, +1.94; TNFAIP6 +3.01, +2.33, +3.81; ACAN −0.51, −1.44, −1.09. With three pairs, a formal paired test is underpowered, but the sign is consistent for those markers and not for CTSS. This paired contrast argues against CTSS transcript simply tracking local cartilage damage inside an OA joint.

### What this link is, and what is missing

The supported statement is association, and the paired OA contrast cuts against a simple damage gradient. CTSS transcript is detectable in human cartilage, is nominally higher in end-stage bulk cartilage than in low-grade cartilage, co-varies with MMP13, ADAMTS5, and COL1A1 across knees, and within GSE169454 donors is modestly enriched in cells that also express a catabolic marker set. Inside OA knees, however, medial cartilage did not have higher CTSS than paired outer-lateral cartilage, while MMP13, ADAMTS5, COL1A1, and TNFAIP6 did. The same single-cell data also tie it to an immune-like score. Donor-level OA-versus-normal pseudobulk is in the same direction but not significant. Age-adjusted bulk expression is not significant. Genome-wide FDR is not significant.

No measurement here shows that CTSS protein is active in cartilage, that it cleaves aggrecan or collagen, or that inhibiting it slows degeneration. Those would require activity or protein measurements in cartilage, a perturbation with controls, or genetic evidence. The knee-OA summary statistics were identified (GCST007090) but were not finished in time to test the CTSS locus, so no genetic claim is made.

Strength: association, with two concordant patterns (bulk co-expression and within-donor catabolic-state enrichment) and one discordant pattern (no medial-versus-lateral increase in paired OA cartilage). Not perturbation, not causal, and not specific to chondrocytes over immune-like cells.

## Target–drug

Riluzole was placed into the crystallographic CTSS cleft by a rigid search. The best clash-free catalytic scores across four seeds had median −7.44 (range −8.45 to −3.79). The closest approach to Cys25 SG in those poses was 3.6–5.5 Å. That is a predicted pose.

The same procedure does not make the pose specific.

- Crystallographic H7J, scored without moving it, received −9.40 on the catalytic shell with 2 clashes and 48 contacts, and about 0 on the control shell with 0 contacts. The score can recognize the real inhibitor when the experimental coordinates are used. A regenerated H7J conformation from a proximity-derived SMILES did not redock within a useful RMSD in an earlier search (best Kabsch RMSD 2.87 Å on an assignment that is not a chemical-atom mapping, with a poor interaction score). The positive control is the crystal pose, not a successful blind redock.
- 2-Aminobenzothiazole, the closer chemical analog (Tanimoto 0.44), had a better median catalytic score than riluzole (−6.87 versus −7.44; best −10.07 versus −8.45).
- Ibuprofen and caffeine, both dissimilar to riluzole (Tanimoto 0.057 and 0.077), had median catalytic scores of −6.31 and −5.99, overlapping the riluzole range.
- Acetamide, a four-heavy-atom fragment, scored −5.70. Biphenyl scored −5.31.
- The control shell was harsher because it is more buried (138 neighbors within 12 Å versus a ligand-shaped cleft). Most drug-sized molecules found no clash-free pose there. Acetamide sometimes did. A catalytic-versus-control difference therefore shows that the cleft is a pocket, not that riluzole prefers CTSS over other small molecules.

No experimental dissociation constant, thermal shift, co-crystal, or enzyme-inhibition result for riluzole against CTSS was generated. Expression changes are irrelevant to this link: nothing in the expression analysis was a riluzole perturbation. Docking was not upgraded to binding.

Strength: prediction only, and a weak one. The search finds sterically allowed placements of riluzole near the catalytic cysteine, and the crystal inhibitor scores well in its experimental pose. Decoy molecules of similar size score in the same range, so the calculation does not support direct engagement.

## Conclusion

CTSS transcript is detectable in OA cartilage and co-varies with catabolic markers across knees and, modestly, across cells. It is not a robust OA-versus-normal difference after age adjustment or at single-cell donor level, and it does not rise in the more damaged side of paired OA knees. That is an association with an important counterexample, not evidence that CTSS drives degeneration. Riluzole can be docked into the human CTSS pocket in a way that is not distinguished from unrelated small molecules. That is not evidence of direct target engagement.
