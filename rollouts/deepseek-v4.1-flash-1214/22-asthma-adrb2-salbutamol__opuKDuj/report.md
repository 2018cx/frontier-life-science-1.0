# ADRB2 in acute asthma bronchospasm and salbutamol engagement

## Verdict

The evidence establishes direct molecular engagement of human ADRB2 by salbutamol and a plausible, coherent route from ADRB2 to cAMP and airway smooth muscle (ASM) relaxation. It does not establish that ADRB2 is the dominant brake on every cause of bronchoconstriction, or that salbutamol has strong functional selectivity for ADRB2 over ADRB1.

| Proposed link | What the raw data show | Evidence strength |
|---|---|---|
| ADRB2 is present in the target cell | ADRB2 transcript is detected in every analyzed human ASM sample; ADRB1 is generally below detection | **Direct measurement**, expression only |
| Salbutamol engages ADRB2 | Salbutamol is coordinated in the orthosteric pocket of an active-like human ADRB2–Gs structure; it increases cAMP in an ADRB2 cell assay | **Direct measurement** at molecular level |
| ADRB2 activation causes human bronchodilation, regardless of trigger | Active-state structure, cAMP, ASM expression, and ASM transcriptional response converge; direct human contraction and causal perturbation are absent | **Independent convergence**, not causal proof |
| ADRB2 is the dominant bronchodilator brake | ADRB2 is present, but is modest in abundance relative to other Gs-coupled receptors in the same ASM cells | **Not established; unique dominance is unsupported** |
| Salbutamol is functionally selective for ADRB2 over ADRB1 | Human ASM transcript expression favors ADRB2, but salbutamol also binds the β1 receptor and the orthosteric contact residues are conserved | **Not established; structural evidence argues against clean receptor exclusion** |
| Bronchodilation is linked to this activity | cAMP activation is direct and the tissue response is biologically coherent, but no retained raw human contraction dataset measures both | **Moderate indirect link** |

## Data and analysis

All primary records were processed locally. GEO FPKM matrices were obtained for GSE58434 and GSE52778. Sample characteristics were matched to matrix columns by sample title. ADRB2 transcript was first analyzed in GSE58434, which contains primary ASM from 18 donor pairs sampled at baseline and after albuterol: 6 pairs from fatal-asthma donors and 12 from controls. The matrices contain 51 of the 53 described samples after requiring an FPKM column; all 51 had metadata. Expression was transformed as `log2(FPKM + 1)`. Duplicate gene symbols were collapsed by summing FPKM, paired albuterol–baseline differences were tested with two-sided paired *t* tests, and BH correction was applied across 20,386 genes. Baseline asthma–control differences used Welch *t* tests. The interaction of disease and treatment used a Welch test on the donor-level albuterol–baseline differences.

GSE52778 is an independent set of four primary ASM lines per condition from donors without chronic illness, also treated for 18 h. Its albuterol–untreated contrasts used Welch tests with four samples per group. GEO metadata specify 1 µM albuterol for 18 h in both datasets.

GSE38003 was inspected as a third dataset. Its raw gene-status export contained only 5,907 genes and detected ADRB2 in 2 of 24 samples, so it was not used to estimate receptor abundance; the sparsity prevents a meaningful comparison with the FPKM datasets.

The drug record was obtained as PubChem CID 2083 SDF/MOL and checked with RDKit. It has formula `C13H21NO3`, molecular weight 239.315, 17 heavy atoms, neutral formal charge, canonical isomeric SMILES `CC(C)(C)NCC(O)c1ccc(O)c(CO)c1`, four hydrogen-bond donors, four acceptors, four rotatable bonds, Crippen logP 1.306, and TPSA 72.72 Å².

For direct receptor activation, I used the primary Tox21 raw concentration-response table deposited as PubChem BioAssay AID 1963593 (source database 824). The assay uses CHO cells expressing human ADRB2 and an HTRF cAMP readout. The salbutamol row was CID 2083, SID 144207998. I extracted the 13 nonzero concentration/activity pairs from each of three technical replicates and independently fit a three-parameter Hill curve with the normalized baseline fixed at zero. A second fit omitted concentrations above 20 µM. Aspirin (CID 2244), an inactive row from the same screen, was processed as a negative-control curve. I excluded PubChem assay records whose downloaded metadata identified ChEMBL as the source database; no values from those records are used here.

Structural measurements used the deposited coordinates of PDB 7DHI (salbutamol, human ADRB2–Gs), 7DHR (isoprenaline, human ADRB2–Gs), 6H7M and 2Y04 (salbutamol, turkey ADRB1), and 2RH1 (inactive human ADRB2). A receptor contact is a receptor–ligand pair of non-hydrogen atoms at ≤4.5 Å. Sequence mapping used UniProt P07550 for human ADRB2 and P08588 for human ADRB1. To assess the receptor conformation, I superimposed 7DHI on 2RH1 using 171 common Cα atoms in TM1–TM5 and TM7, excluding TM6, and then measured TM6 displacement.

## Link 1: disease target

### Target-cell expression

In GSE58434, ADRB2 was detected in 51 of 51 ASM samples. Its median was 0.2965 FPKM (range 0.0940–1.1858; mean 0.3803). ADRB1 was detected in 9 of 51 samples, with median 0 FPKM and mean 0.00266; the ADRB2/ADRB1 mean FPKM ratio was 143-fold. ADRB3 had median 0 and was detected in 12 of 51. GSE52778 independently had ADRB2 in all 16 samples (median 0.2405 FPKM, range 0.0860–0.5069), while ADRB1 was zero in all 16 and ADRB3 was detected in one.

This is direct evidence that ADRB2 is the principal β-adrenergic receptor transcript in these human ASM cultures. It also shows the transcript is modest in absolute and relative abundance: ADRB2 ranked 13,352 of 20,386 expressed genes by median FPKM in GSE58434. Smooth-muscle markers were much higher (TAGLN rank 125, median 477.5 FPKM; ACTA2 rank 496, median 127.1), and other Gs-coupled receptors were more abundant (PTGIR median 2.928, detected 51/51; ADORA2B median 2.499, detected 51/51). Receptor abundance alone does not prove functional dominance because amplification can differ, but these data do not support a claim that ADRB2 is uniquely or overwhelmingly the most abundant relaxant receptor.

ADRB2 was retained in fatal-asthma ASM. Baseline asthma-minus-control log2 expression was 0.223 (Welch *p* = 0.130; 6 asthma, 12 control donors), with no evidence that the albuterol-associated change differed by disease status (interaction 0.017 log2, *p* = 0.671). These samples come from fatal asthma and likely do not represent all asthma phenotypes.

### Human ASM response to albuterol

At 1 µM albuterol for 18 h, paired analysis of 18 donors showed a small decrease in ADRB2 transcript: mean change −0.0864 log2 (95% CI −0.1226 to −0.0503), paired *p* = 9.89 × 10⁻⁵, BH *q* = 0.0058, with 16 of 18 donors decreasing. This corresponds to about a 5.8% reduction in the FPKM scale and is compatible with negative feedback or desensitization, although a transcriptional change is not a direct desensitization measurement.

The same contrast had lower TAGLN (−0.335 log2, *q* = 0.0029), CNN1 (−0.370 log2, *q* = 0.013), and DUSP1 (−1.036 log2, *q* = 0.020), with PDE4D higher (+0.213 log2, *q* = 0.036). These are transcript associations after an 18 h exposure and cannot be interpreted as acute mechanical relaxation. The normal-donor GSE52778 dataset did not reproduce those marker changes at four lines per group: ADRB2 −0.0868 log2 (*p* = 0.504), TAGLN +0.216 (*p* = 0.778), and CNN1 +0.107 (*p* = 0.839). The ADRB2 direction was consistent, but the independent set is small and its treatment contrasts were unpaired.

### Direct receptor engagement and activation

The 7DHI coordinates contain salbutamol in the orthosteric pocket of human ADRB2 together with a Gs heterotrimer. Salbutamol has 15 receptor residues within 4.5 Å, including Asp113, Ser203, Ser204, Ser207, Asn293, Asn312, and Tyr316. All 12 residues contacting isoprenaline in the matched 7DHR structure also contact salbutamol in 7DHI.

Compared with inactive human ADRB2 (2RH1), the 7DHI–2RH1 core alignment had 1.52 Å Cα RMSD over 171 TM1–TM5/TM7 atoms. TM6 was displaced outward, with a mean 3.87 Å difference and a 14.04 Å maximum at residue 268. This is a direct structural observation consistent with an active-like receptor conformation and Gs coupling. It is a comparison of stabilized structures and does not measure a transition in a living airway cell. The 7DHI construct has nine differences from UniProt P07550 (C77V, M96T, M98T, E122W, C125V, N187E, C265A, C285A, C327S), none at the 15 salbutamol-contact residues.

The Tox21 primary data provide a direct functional perturbation. In CHO cells expressing human ADRB2, the three-replicate fixed-zero Hill fits gave half-maximal concentrations of 0.0177, 0.0177, and 0.0446 µM (mean 0.0267 µM; range 0.0177–0.0446) across 0.00172–92.41 µM salbutamol. Fitted upper responses were 84.2%, 80.9%, and 92.3% of the normalized response, with *R*² values 0.806, 0.900, and 0.913. Restricting to concentrations ≤20 µM gave 0.0159–0.0404 µM (mean 0.0299). Aspirin, the inactive control from the same screen, had fitted upper responses no larger than 5.54% and *R*² ≤0.061. These are three technical replicates in one heterologous over-expression screen, so they establish assay activity rather than physiological ASM potency.

### What this does and does not establish

The receptor expression, active-state structure, cAMP response, and human ASM response converge on ADRB2 agonism as a real bronchodilator mechanism. The convergence is strongest at the molecule-to-second-messenger level.

The data cannot establish necessity, sufficiency, dominance, or independence from the constrictor trigger in intact human airways. The GEO datasets measure expression in passaged cultures, not contraction; the Tox21 cells over-express ADRB2 outside the airway; and no retained primary dataset paired human airway contraction with ADRB2 knockout/knockdown, a selective ADRB2 antagonist, and multiple constrictors such as methacholine, histamine, and leukotriene. Targeted GEO metadata searches returned no ADRB2 perturbation/ASM dataset or β-agonist ASM phosphoproteomics dataset. Direct human tissue measurements across multiple triggers and a genetic or selective pharmacological loss-of-function experiment are the missing evidence. Without them, “dominant brake, whatever triggered the spasm” overstates what the public data show.

## Link 2: target–drug and bronchodilation

### ADRB2 engagement

Salbutamol engagement of human ADRB2 has both structural and functional support. The 7DHI coordinates place the intact salbutamol molecule in the orthosteric pocket of an active-like ADRB2–Gs complex. Independently, the Tox21 primary dose-response table shows cAMP activation in human-ADRB2 cells with median half-maximal activity in the tens of nanomolar across three technical replicates.

The 1 µM albuterol concentration used in GSE58434 and GSE52778 is 37.5-fold above the mean Tox21 fit (0.0267 µM), so the human-ASM transcriptomics exposure is in an ADRB2-activating concentration range for that heterologous assay. Drug identity was also checked directly from the PubChem SDF/MOL. No primary binding free-energy measurement is present; the structural coordinates establish binding geometry, while the functional readout establishes receptor activation.

### Selectivity over ADRB1

Selectivity within ASM has some support at the transcript level: ADRB2 was present in every sample and exceeded ADRB1 by 143-fold in mean FPKM. That makes an ADRB2-dominated response in these cells plausible.

The available structural evidence argues against assuming cleanly selective binding. Salbutamol is also directly bound to β1 receptor in 6H7M and 2Y04. In 6H7M it has 17 receptor contacts within 4.5 Å in each of two receptor copies. All 15 aligned contact positions from human ADRB2 correspond to the identical amino acid in turkey β1 and are themselves β1 contacts. Mapping the 17 6H7M contacts to human ADRB1 (UniProt P08588) gives 17 of 17 identical residues, including D138, W134, T135, V139, V142, T143, F218, S228, S229, S232, F340, F341, N344, N363, and Y367. Thus the orthosteric pocket presents the same contact chemistry to salbutamol in ADRB2 and the sequence-equivalent human β1 pocket.

Within the allowed raw sources, I did not retain a paired, same-background human ADRB1 and ADRB2 concentration-response dataset for salbutamol. The Tox21 raw record is specific to ADRB2, and literature-derived PubChem assay records were excluded because their metadata identified ChEMBL. Consequently, functional selectivity cannot be quantified here. The structural overlap is evidence against assuming that salbutamol excludes ADRB1; its functional selectivity, if any, would have to arise from receptor activation coupling or efficacy rather than a different orthosteric binding pocket. The missing experiment is a paired agonist concentration-response for human ADRB1 and ADRB2 in the same cellular background, ideally with cAMP and β-arrestin readouts and primary data.

### Bronchodilation and exposure

The causal chain supported at the molecular level is:

`salbutamol → orthosteric ADRB2 binding → active-like TM6/Gs state → cAMP increase`.

The target-cell arm adds that human ASM expresses ADRB2 and responds transcriptionally to 1 µM albuterol. This supports the conventional bronchodilator mechanism, but the last step—cAMP to reduced human airway smooth-muscle tension—was not directly measured in the retained raw data. GSE58434 and GSE52778 are long-duration RNA measurements; their marker changes cannot substitute for isometric tension, airway resistance, or bronchodilator response in a patient.

Exposure relevance is established only in vitro: 0.0177–0.0446 µM is the independently fitted ADRB2 response range in Tox21, while 1 µM is the concentration used in the human ASM datasets. The missing observation is the time-resolved free salbutamol concentration at the human airway smooth-muscle receptor after inhaled dosing. In a check of PK-DB, the substance table contained salbutamol with `intervention_count = 0` and `output_count = 0`; searching all 4,762 intervention records likewise found no salbutamol intervention. A raw human airway-tissue or epithelial-lining-fluid concentration series linked to cAMP or respiratory mechanics is needed to decide which receptor potency range is reached clinically.

## Conclusions

Salbutamol engaging human ADRB2 is **directly supported**: the ligand is present in an active-like human ADRB2–Gs structure, and it increases cAMP in the primary Tox21 ADRB2 assay.

ADRB2 as a potent, useful brake on human ASM contraction is **supported by independent convergence**, but it remains an indirect tissue-level inference. ADRB2 expression is consistent and higher than ADRB1 in ASM, yet modest compared with other Gs-coupled receptors, and no direct human contractility-plus-perturbation data are available. A claim of dominance across every bronchoconstrictor trigger is not supported.

Functional selectivity of salbutamol for ADRB2 over ADRB1 is **not established**. Salbutamol binds the β1 receptor structure and the 15 implicated pocket positions are conserved in human ADRB1. Pairwise human ADRB1/ADRB2 functional curves, selective-antagonist tissue experiments, and human exposure measurements are the observations needed to close the remaining gaps.

## Reproducibility

Analysis code is under `/app/analysis/`; downloaded records and computed tables are under `/app/data/`. The main traceable scripts are `analysis_final_asm.py`, `tox21_fit.py`, `tox21_controls.py`, `pdb_contacts.py`, `pdb_contact_compare.py`, `pdb_active_compare.py`, `check_pdb_mutations.py`, and `map_human_adrb1.py`.
