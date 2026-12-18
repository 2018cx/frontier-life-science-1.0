# HIF-2A in ccRCC and belzutifan engagement

Two public sources were reanalyzed without using the source papers. Workbook A (`JCI201639.sdval.xlsx`) contains the ccRCC perturbation values. Workbook B (`JCI204613.sdval.xlsx`) contains belzutifan measurements in T cells, not tumor-cell growth. The only PDB entry whose ligand is belzutifan is 7W80. Statistics were recomputed by `/app/analysis/analyze_hif2_belzutifan.py` and are in `/app/analysis/tables/workbook_a_welch.csv`. Structural contacts are in `/app/analysis/tables/7w80_contacts_4A.csv`.

Comparisons use a two-sided Welch t test. Effect size is Hedges g. Ratios are mean(test)/mean(control). Replicates in the cell-based panels are n=3 unless noted. These are the deposited numeric values; the sheets do not state units, so a panel is called a growth readout only when its layout is a perturbation-versus-control phenotype, and abundance only when the row is labeled HIF2a or Epas1.

## Disease to target

**Verdict: supported as a controlled perturbation in 786-O and A498, not as a direct HIF-2A deletion, and not established in every renal line in the workbook.**

No sheet reports an EPAS1/HIF-2A guide or knockdown with a matched growth measurement. The functional evidence is rescue: perturbations that reduce a normalized readout are partially reversed by HIF-2α complementation, while the same complementation does not change the control arm.

### 786-O

Figure 1J is a normalized readout across sgCtrl, two THOC2 guides, and two ALYREF guides. In 786-O, THOC2 sg1 and sg2 fall to 0.300 and 0.273 of sgCtrl (p=3.7e-4 and 1.8e-3; g=-8.0 and -10.0). ALYREF sg1 and sg2 fall to 0.559 and 0.549 (p=2.9e-3 and 2.5e-3).

Figure 1L repeats that comparison in 786-O empty vector versus 786-O HIF-2α WT. In empty vector, the four guides drop the readout to 0.157–0.200 of sgCtrl (all p<3e-4). HIF-2α WT raises the THOC2-sg1 arm from 0.157 to 0.337 (ratio 2.15, p=5.8e-3), THOC2 sg2 from 0.200 to 0.370 (p=9.6e-3), and ALYREF sg2 from 0.193 to 0.347 (p=0.027). ALYREF sg1 moves from 0.187 to 0.350 but does not clear 0.05 (p=0.066). HIF-2α WT versus empty vector on the sgCtrl row is unchanged (1.013 versus 1.000, p=0.81), so the addback is not a general growth stimulant in this panel.

Figure 6F is an unlabeled ten-guide screen on the same normalized scale. sg3, sg5, sg6, and sg8 fall to 0.379, 0.309, 0.321, and 0.377 of sgCtrl (all p<0.001). sg1, sg2, and sg7 do not (p=0.95, 0.33, 0.35). Figure 6D, the paired abundance-like panel, shows the growth-loss guides also lower that signal (sg3 0.43, sg5 0.54, sg6 0.40, sg8 0.56 of control). The sheet does not name the gene, so Figure 6D is not counted as an EPAS1 measurement.

Figure 6I tests the growth-loss guides under SOCS3+GFP versus SOCS3+HIF-2α. GFP arms are 0.426, 0.355, 0.344, and 0.300 of their own sgCtrl for sg3, sg5, sg8, and sg9. HIF-2α raises those arms 2.13- to 2.45-fold (p=0.0020, 0.0013, 2.0e-4, 0.0025). The sgCtrl row itself is not different between HIF-2α and GFP (1.052 versus 1.000, p=0.38).

Figure 3H and 3I give the same rescue pattern for SOCS3 itself. SOCS3 lowers the readout to 0.422 and 0.412 of empty vector (p=0.0052 and 0.0050). GFP does not restore it. HIF-2α raises it 2.10-fold and 1.90-fold over GFP (p=0.0036 and 0.018). Figure 3J is the internal negative: SOCS3 does nothing (ratio 0.983, p=0.75) and HIF-2α does not differ from GFP (p=0.57). The sheet does not say which cell background each of 3H–3J uses.

The in vivo arms are also SOCS3, not HIF-2α, perturbations. At the last recorded week, SOCS3 overexpression versus empty vector is 147 versus 689 (Figure 3N, n=8, ratio 0.21, p=8.8e-6). SOCS3 versus empty vector is 18.9 versus 264 (Figure 3Q, n=10, ratio 0.072, p=0.0019) and 0.161 versus 0.918 (Figure 3S, n=10, ratio 0.175, p=1.6e-4). Those endpoints move with SOCS3. They are not a direct HIF-2α dependence measurement.

### A498

In Figure 1J, both THOC2 guides and both ALYREF guides reduce the A498 readout to 0.272–0.393 of sgCtrl (p=0.013 to 0.019). There is no HIF-2α addback panel for A498, so this line has the loss-of-function association but not the rescue control present for 786-O.

### Where the same perturbation does not support dependence

HKC8 is the non-ccRCC control in Figure 1J. THOC2 sg1 and sg2 remain at 0.944 and 0.964 of sgCtrl (p=0.16 and 0.45). ALYREF still reduces HKC8 to 0.815 and 0.771 (p=0.0023 and 0.0016), which argues that ALYREF loss is not HIF-2α-selective, while the THOC2 growth effect is selective for the two ccRCC lines.

Ruxolitinib, a JAK inhibitor used in the same workbook, separates the lines again. In Supplement Figure 4J, 5 μM lowers 786-O to 0.342 of vehicle (p=0.0053) and A498 to 0.497 (p=0.022), but UMRC2 stays at 1.11 (p=0.42). In vivo, ruxolitinib lowers the week-10 endpoint to 0.340 of PBS (Figure 4X, n=7, p=0.0016) and the second endpoint to 0.489 (Figure 4W, n=7, p=0.0022). This is pathway pharmacology, not HIF-2α engagement.

### HIF-2α level changes are real, but they are upstream association

SOCS3 loss raises labeled HIF-2α. Figure 2M through 2R give sg1/control ratios of 1.88, 6.25, 5.24, 2.79, 4.09, and 2.46, with matching sg2 increases. Supplement Figure 2N reaches 18.6-fold and 16.5-fold. SOCS3 overexpression lowers HIF-2α to 0.784 and 0.603 of empty vector (Figure 3C and 3D, n=6, p=1.4e-4 and 2.4e-5).

Downstream transcripts move in the sensitive lines. In 786-O, SOCS3 sg1/sg2 raise VEGFA 12.8/18.1-fold and CCND1 2.75/3.29-fold. In A498, VEGFA rises 5.03/5.75-fold. In HKC, VEGFA rises about 3-fold but CCND1 falls to 0.13/0.14, so the transcriptional response is not the same program. Caki-1 NDRG1 does not change (ratios 0.91 and 1.02, p=0.14 and 0.76). These are expression associations.

### What is missing for a stronger grade

The workbook never measures growth after direct EPAS1 perturbation with a non-targeting control and a rescue cDNA. The rescue experiments are one step removed: they show HIF-2α is sufficient to restore growth after THOC2, ALYREF, or SOCS3 perturbation. That is a controlled functional contribution, not a completed causal knockout. There is also no HIF-2α growth series for UMRC2, UMRC6, Caki-1, XP258, or HK-2. The PT2977 arm at 2 μM in Supplement Figure 4N is indistinguishable from control (1.024 versus 1.004, p=0.80), while ruxolitinib in the same row drops to 0.264. That single dose cannot be read as HIF-2α inhibitor activity.

Workbook B does not repair this gap. Its belzutifan and PT2399 columns are CD4/CD8 T-cell readouts from healthy donors, patient blood, and tumor-infiltrating lymphocytes. They contain no ccRCC cell-line growth assay.

## Target to drug

**Verdict: direct physical engagement is established for mouse HIF-2α by X-ray crystallography. Human engagement is sequence-supported at every contact residue, but no human HIF-2α–belzutifan structure was found.**

RCSB text search for belzutifan returns one experimental entry, 7W80. An exact component search for ligand 72Q also returns only 7W80. The component record gives formula C17H12F3NO4S, formula weight 383.342, InChIKey LOMMXLFBTZENJ-ZACQAIPSSA-N, and the synonym belzutifan from PDB reference data and DrugBank DB15463. The 7W80 nonpolymer entity has that chemical name and one molecule. The deposited model contains 26 non-hydrogen ligand atoms with composition C17 F3 N1 O4 S1, matching the formula.

7W80 is a 2.75 Å X-ray structure, Rwork 0.2164, Rfree 0.2737, solved by molecular replacement. Chain B is mouse EPAS1 (UniProt P97481), expressed residues mapping to mouse 3–361, not human Q99814. Chain A is mouse ARNT (P53762), residues 81–464. SIFTS coverage is the source of those accessions. The ligand is bound on chain B. Its nearest chain A atom is 7.14 Å, outside a 4.0 Å contact shell, so the observed site is HIF-2α rather than the ARNT partner.

Twenty-two chain-B residues have at least one heavy atom within 4.0 Å of the ligand. The closest approach is His293 ND1 to ligand O1 at 2.93 Å. Other polar pairs within 3.5 Å are His248 NE2–O4 (3.23 Å), Phe280 O–N1 (3.35 Å), His293 ND1–F1 (3.30 Å), Thr321 O–O3 (3.41 Å), and Asn341 ND2–F3 (3.20 Å). Mean ligand B factor is 59.5 Å². This is a direct coordinate measurement of binding in the crystal, at moderate resolution, not a docking model.

Global alignment of mouse P97481 to human Q99814 gives 769 identities over 869 aligned pairs. All 22 contact residues map to the identical amino acid at the same human number: F244, S246, H248, M252, F254, A277, F280, Y281, M289, S292, H293, L296, V302, S304, Y307, M309, L319, T321, G323, I337, C339, N341. Across human PAS-B residues 239–350, 111 of 112 are identical; the only substitution is T262L, and 262 is not in the 4 Å shell. The contact shell is therefore indistinguishable between mouse and human HIF-2α at the sequence level.

The same shell is not generic HIF sequence. Human HIF-1α (Q16665) matches 14 of the 22 positions and differs at eight: HIF-2α A277/F280/M289/S292/L296/S304/L319/G323 versus HIF-1α I275/Y278/L287/T290/M294/T302/V317/A321. PAS-B identity is 83/112. Sequence conservation explains why a mouse HIF-2α complex is informative for human HIF-2α and not sufficient to claim the same pose on HIF-1α.

### What is missing for a direct human measurement

There is no deposited structure of belzutifan bound to human EPAS1. The mouse-to-human inference is sequence identity at the observed contacts, which is stronger than an unbound pocket prediction but is still not a human coordinate measurement. BindingDB EC50/IC50 values attached to the 7W80 record (9–17 nM, annotated at 98% sequence identity) were not remeasured here and are not used as the engagement evidence. Workbook B shows cellular responses to belzutifan in T cells; those are pharmacological associations and do not locate the compound on the protein.

## Grade

| Link | Grade reached | Why it stops there |
| --- | --- | --- |
| ccRCC growth depends on HIF-2α | Perturbation with controls, limited to 786-O rescue and A498 loss-of-function | No direct EPAS1 knockout or depletion growth curve. Rescue shows necessity of the HIF-2α-sensitive state after THOC2/ALYREF/SOCS3 perturbation, not a clean gene deletion. HKC8 and UMRC2 do not show the same growth loss. |
| Belzutifan binds human HIF-2α | Direct measurement on mouse HIF-2α, transferred by identity at 22/22 contact residues | The crystal is mouse EPAS1/ARNT. A human co-structure, or a human binding measurement, is absent. |

The two links do not close on each other in these files. The growth dependence comes from genetic rescue in ccRCC models. The physical engagement comes from one mouse crystal structure whose pocket sequence matches human HIF-2α. The workbooks do not contain a ccRCC growth experiment that ties that binding event to the growth phenotype.
