# ADRB2 in acute asthma bronchospasm and salbutamol engagement

## Executive conclusion

The public raw evidence supports a narrower chain than the full proposition.

| Question | Conclusion | Highest evidence reached |
|---|---|---|
| Is ADRB2 signalling in airway smooth muscle the dominant brake on bronchoconstriction? | **Plausible, but not established as dominant.** ADRB2 is present in cultured primary airway smooth muscle and salbutamol perturbs those cells, but two normal-lung single-cell datasets do not show ADRB2 mRNA enrichment in airway smooth muscle. Human asthma genetics at ADRB2 is null. | Association for localization; paired perturbation with an unrelated treatment control; null human genetics. No target-specific airway-relaxation experiment. |
| Does ADRB2 agonism relax the airway whatever triggered the spasm? | **Not established.** Salbutamol increases FEV1 in stable asthma, acute exacerbations, and placebo-controlled trials, but the available raw data do not test several distinct bronchoconstrictor triggers in the same human airway tissue with ADRB2 blockade. | Drug perturbation with placebo and dose controls, but not trigger-specific or ADRB2-specific. |
| Does salbutamol activate ADRB2? | **Yes, with strong direct evidence.** Salbutamol produces concentration-dependent cAMP responses in human ADRB2-expressing cells and is directly resolved in an ADRB2–Gs complex. | Direct functional measurement plus direct structural measurement and independent convergence. |
| Is salbutamol functionally selective over ADRB1? | **Unresolved.** Experimental structures show salbutamol bound to ADRB1 in a nearly identical pose and a completely conserved mapped pocket. No allowed matched human ADRB1/ADRB2 concentration-response dataset was found. | Direct ADRB1 binding; no functional potency/efficacy comparison. |
| Is bronchodilation linked to ADRB2 activity? | **Salbutamol bronchodilation is strong; its ADRB2 mediation is convergent rather than causal.** Placebo-controlled FEV1 effects agree with the receptor data, but no clinical ADRB2 antagonist, knockdown, or genotype-stratified experiment was available. | Randomized perturbation for the drug; independent convergence for the target. |
| Is the receptor effect demonstrated at a relevant exposure? | **Systemic exposure is measured; airway exposure is missing.** Standard inhaled doses give total-plasma Cmax values below the cellular ADRB2 EC50, but local airway concentrations, unbound exposure, and receptor occupancy were not measured. | Direct clinical pharmacokinetics, with an incomplete exposure bridge. |

The strongest defensible statement is: **salbutamol directly engages and activates human ADRB2 in experimental systems and produces placebo-controlled bronchodilation in asthma. The data do not establish that ADRB2 is the dominant, trigger-independent airway-smooth-muscle brake, or that salbutamol is functionally selective over human ADRB1 at airway-relevant exposure.**

## Scope and evidence rules

I used raw or near-raw measurements from PubChem BioAssay, RCSB PDB, UniProt, CELLxGENE, GEO, GWAS summary-statistics files, and ClinicalTrials.gov posted outcome tables. I did not use drug labels, pharmacopoeias, reviews, Wikipedia, DrugBank, Open Targets, DGIdb, STRING, KEGG, Reactome, ChEMBL, BindingDB, PubMed/Europe PMC, or a chat assistant to obtain a conclusion. GWAS Catalog was used only to locate summary-statistics files; no curated association conclusion is used. ChEMBL-, BindingDB-, and IUPHAR-sourced PubChem assay records were explicitly excluded.

No docking was used. Structural claims below come from experimental coordinates. Clinical trial results are aggregate posted outcomes rather than individual participant data; source-reported model estimates are labelled as such.

## Data and processing

| Evidence stream | Data | Processing and controls |
|---|---|---|
| Chemical identity | PubChem CID 2083 SDF; RCSB ligand 68H SDF | RDKit formula, molecular weight, SMILES, and InChIKey comparison. CID 2083 is stereochemically unspecified; 68H is one stereoisomer. |
| ADRB2 function | PubChem AID 1963593, human ADRB2-overexpressing CHO Gs/cAMP HTRF assay; AID 1963592 antagonist mode; AID 485366 β-arrestin TANGO assay | Extracted raw concentration-response rows. Refit normalized ratio responses with constrained and unconstrained log-logistic models. Isoproterenol and DMSO were assay controls; antagonist mode supplied an internal direction control. |
| Receptor structure | PDB 7DHI, 2Y04, and 6H7M; UniProt P07550 and P08588 sequences | Heavy-atom contacts at 4.0 Å; sequence alignment to map contacts; Kabsch alignment on shared pocket Cα atoms; ligand pose RMSD. No binding affinity was inferred from coordinates. |
| Human airway cells | CELLxGENE Krasnow normal-lung 10x data, 65,662 cells, and Smart-seq2 data, 9,409 cells | Used raw counts and author cell labels, checked labels with ACTA2, TAGLN, MYH11/CNN1, DES, and ACTG2, and calculated cell detection plus donor-by-cell-type pseudobulk abundance. |
| Cultured primary airway smooth muscle | GEO GSE52778, four donors; GSE58434, 18 donors with paired baseline and albuterol samples | Mapped matrix columns to GEO/SRA metadata. Used paired log2(FPKM+0.1) changes, paired t-tests, and a sign test for ADRB2. Vitamin D was an unrelated active-treatment control in GSE58434. |
| Human genetics | Asthma meta-analysis GCST010043, N=536,345; UK Biobank exome gene-burden files for asthma and FEV1 | Extracted the ADRB2 ±50 kb and ±1 Mb windows, inspected coding markers, and compared gene-burden P values with the number of tests. |
| Clinical bronchodilation and exposure | ClinicalTrials.gov NCT03364608, NCT01424813, NCT03371459, NCT00940927, NCT05363670, NCT01196377, and five pharmacokinetic studies | Parsed posted arm-level outcomes. Converted salbutamol plasma Cmax to nM using MW 239.315 g/mol. Did not invent crossover covariance or individual-level P values. |

Key file hashes are in `analysis/results/key_data_manifest.tsv`.

## Link 1: disease to ADRB2

### What supports ADRB2 in airway smooth muscle

Primary cultured human airway smooth muscle contains ADRB2, although at low abundance. In GSE52778, mean untreated ADRB2 abundance was 0.318 FPKM across four donors. ADRB1 was zero in all 16 samples; ADRB3 was zero in 15 and 0.0152 FPKM in one. GSE58434 replicated the subtype pattern: baseline mean ADRB2 was 0.574 FPKM in six asthma donors and 0.330 FPKM in 12 controls, whereas ADRB1 was 0 and 0.00063 FPKM and ADRB3 was 0.00191 and 0.00238 FPKM, respectively. This is an association at the transcript level, not a receptor-protein measurement.

Albuterol produced a reproducible feedback signature in the same cell type. In GSE58434, 1 µM albuterol for 18 hours reduced ADRB2 by a mean log2 fold-change of -0.283 across 18 paired donors (paired P=1.75×10^-4); 16 of 18 donors decreased (two-sided sign-test P=0.00131). The effect was -0.200 in asthma donors (P=0.0473) and -0.324 in controls (P=0.00183). In the 15 donors with paired vitamin D samples, the mean ADRB2 change was +0.0011 (P=0.995). The smaller GSE52778 study had the same direction, -0.351 log2 fold-change, but only four donors (P=0.0976).

This is useful perturbation evidence in the relevant cell: an albuterol-associated change, absent after the unrelated vitamin D treatment, and directionally replicated. It is compatible with agonist-induced receptor feedback, but it does not prove that ADRB2 caused a contractile response because there was no antagonist, receptor knockdown, cAMP measurement, or contraction measurement in these experiments.

The GSE58434 FPKM matrix contains condition-specific exact zeros for genes that should be broadly expressed (for example, ACTG1 is zero in every control sample and ITGB1 is zero in control baseline and albuterol samples). I therefore did not rely on its broad transcriptome or disease-interaction calls. ADRB2 itself is nonzero in every paired sample, so its paired analysis is less exposed to that artifact, but the matrix remains processed FPKM rather than a uniformly requantified raw-count dataset.

### What argues against “dominant” localization

The tissue single-cell results do not show ADRB2 enrichment in airway smooth muscle.

In the 10x dataset, the 693 cells labelled airway smooth muscle had strong smooth-muscle markers but only four ADRB2-positive cells (0.58%), with 1.27 pooled counts per million and a rank of 53rd among 57 cell types. ADRB1 was detected in 22 cells (3.17%) at 9.19 pooled counts per million. ADRB2 was much more broadly detected in alveolar type 1, basal, mast, natural-killer, endothelial, ciliated, and club populations.

The full-length Smart-seq2 dataset independently gave an even sparser result: one of 346 airway-smooth-muscle cells was ADRB2-positive (0.29%), with 0.716 counts per million reads and a rank of 42nd among 44 cell types by mean normalized expression. ADRB1 was detected in 49 cells (14.2%) at 28.5 counts per million reads. The two platforms therefore agree that ADRB2 mRNA is not enriched in normal airway smooth muscle and that transcript detection alone cannot establish dominance.

Important qualifications are that both datasets contain only three normal donors, neither samples acute asthma, 10x 3′ data have dropout, and receptor protein can persist despite low mRNA. The discrepancy with cultured cells, where ADRB1 was essentially absent, could reflect culture selection or tissue annotation. It remains a real limitation rather than a result to average away.

### Human genetic evidence is null

The large asthma meta-analysis does not implicate common variation at ADRB2. Within ADRB2 ±50 kb there were 318 variants; the smallest P value was 0.00607, none reached P<10^-5, and none reached P<5×10^-8. The common coding markers rs1042713, rs1042714, and rs1800888 had P=0.646, 0.152, and 0.436. In the wider ±1 Mb window, the minimum was P=2.81×10^-7 among 6,195 variants, still without a genome-wide significant marker.

Exome burden testing also did not support ADRB2 as an asthma-risk gene. Across the ten ADRB2 gene-mask rows, the smallest P value was 0.472 for asthma and 0.136 for strict asthma. For FEV1 Z-score, one singleton mask had P=1.66×10^-4, but the file contained 184,375 tests (Bonferroni threshold 2.71×10^-7), the other masks did not approach that threshold, and the corresponding raw-FEV1 result was P=0.0538. I therefore treat the FEV1 signal as nominal and weak, not as human causal evidence.

This null result does not refute an acute pharmacodynamic target. A drug can act on a receptor without that receptor carrying common asthma-risk alleles. It does mean that the public genetic data do not support the stronger claim that ADRB2 is a dominant causal brake in asthma.

### Clinical airway relaxation is clear, but not target-specific

Posted clinical outcomes show that inhaled albuterol/salbutamol increases FEV1:

- In randomized crossover NCT03364608, the Proventil 90 and 180 µg least-squares mean changes in FEV1 AUC0-6 were 0.240 L (95% CI 0.193–0.288) and 0.282 L (0.234–0.329), versus 0.070 L (0.022–0.117) for placebo. Peak FEV1 changes were 0.472 and 0.516 L versus 0.233 L. The posted record did not provide a treatment-versus-placebo covariance or P value, so I report the arm estimates and intervals without inventing one.
- In parallel-group NCT01424813, baseline-adjusted FEV1 AUC0-6 over 12 weeks was 1.11 L·h with albuterol and 0.28 L·h with placebo. The posted mixed-model difference was 0.83 L·h (95% CI 0.57–1.08; P<0.0001).
- In NCT03371459, Proventil produced a monotonic cumulative-dose response in 45 asthma participants: baseline-adjusted FEV1 rose from 0.488 L after 90 µg to 0.586, 0.647, 0.690, and 0.805 L after cumulative doses of 180, 360, 720, and 1,440 µg.
- NCT00940927 reported an albuterol ED50 of 141 µg and a maximum effect of 24 percentage points of predicted FEV1 in 81 participants.
- In small crossover NCT05363670, mean one-hour FEV1 AUC was 0.378 L·h with albuterol and -0.002 L·h with placebo (18 participants per posted period; SD 0.265 and 0.118). No paired covariance was posted.
- In acute-exacerbation pilot NCT01196377, all four albuterol regimens increased mean percent-predicted FEV1 at two hours: 20→41, 34→47, 26→67, and 31→44, with four participants per arm and no placebo.

These are perturbation-with-control data for the drug. They show bronchodilation in stable and acute asthma, but they do not identify ADRB2 as the cause and do not compare distinct spasm triggers under controlled conditions.

### Link 1 verdict

**Overall strength: moderate for “ADRB2 is a plausible functional airway-smooth-muscle target,” weak for “dominant brake,” and insufficient for “whatever triggered the spasm.”**

The evidence reaches paired perturbation in human airway smooth muscle and placebo-controlled clinical bronchodilation. It does not reach target-specific causality. The most important missing observation is a human airway-smooth-muscle or precision-cut-lung-slice experiment in which several bronchoconstrictors are applied separately, followed by salbutamol concentration-response curves with vehicle, an ADRB2-selective antagonist or ADRB2 knockdown, and ADRB1/ADRB3 controls. Quantitative ADRB2 protein localization in asthmatic smooth muscle is also missing.

## Link 2: ADRB2 to salbutamol

### Direct ADRB2 activation

The PubChem/Tox21 AID 1963593 assay used CHO cells stably overexpressing human ADRB2 and measured Gs/cAMP with HTRF. It included isoproterenol as a positive control and DMSO as the negative-control basis. Salbutamol was represented by two chemical samples, each with three concentration-response replicates. All six curves were active.

The provider’s six potency calls had median 0.0641 µM (range 0.0192–0.1333), median efficacy 93.4%, and median curve R² 0.909. My constrained fit, fixing normalized bottom at 0 and top at 100, gave median EC50 0.0689 µM (range 0.0442–0.2224) and median R² 0.852. An unconstrained four-parameter fit gave median 0.0396 µM but a much wider 0.0025–0.0849 µM range because of noisy low-dose points. The positive-control isoproterenol constrained median was 0.280 µM. That unusual rank order is a reason to use the assay as evidence of activation, not as a precise clinical potency estimate.

The matched antagonist-mode assay, which stimulated cells with 1 nM isoproterenol, did not classify salbutamol as an inhibitor: four of six replicate curves were labelled activator and two inconclusive. This is directionally consistent with agonism.

A separate NCGC TANGO assay did not show robust β-arrestin recruitment. Both salbutamol samples were inactive through 46.1 µM, with top-concentration responses of 21.1% and 23.4% but no fitted curve, while the isoproterenol control produced a partial curve. This demonstrates pathway dependence in these assays; it does not negate the Gs/cAMP result or establish receptor-subtype selectivity.

The structural evidence independently confirms engagement. PDB 7DHI is a 3.26 Å cryo-EM structure containing salbutamol, ADRB2, and heterotrimeric Gs. The coordinate receptor sequence was 96.9% identical to human UniProt ADRB2 over the aligned coordinate sequence. My contact analysis found 12 ADRB2 residues within 4 Å of salbutamol and 69 receptor–Gsα residue contacts involving 29 receptor residues. The ligand in this structure is stereochemically specified, whereas PubChem CID 2083 is unspecified; the structural and cellular experiments therefore do not use exactly the same stereochemical description.

Together, the cAMP assay and ADRB2–Gs structure provide **direct measurement plus independent convergence** that salbutamol engages and activates ADRB2. The main limitations are receptor overexpression, nominal assay concentrations, the engineered cell background, and the absence of a matched human ADRB1 functional assay.

### Selectivity over ADRB1 is not demonstrated

The experimental structures provide direct counterevidence to any claim that salbutamol is ADRB2-exclusive.

PDB 2Y04 (3.05 Å) and 6H7M (2.76 Å) contain salbutamol bound to turkey β1-adrenergic receptor. The coordinate sequences were 79.0% and 78.4% identical to human ADRB1, respectively, and the constructs were engineered/stabilized. Across all 15 mapped contact positions, human ADRB2 and human ADRB1 have the same amino acid. After aligning shared pocket Cα atoms to 7DHI, the salbutamol heavy-atom pose RMSD was 0.399 and 0.415 Å for the two 6H7M copies and 1.20 and 1.27 Å for the two 2Y04 copies.

These coordinates directly show binding to ADRB1 and a very similar pose, including in the 6H7M nanobody complex. They do not measure affinity, Gs coupling efficacy, or functional selectivity. The ADRB1 structures are also not human and 6H7M uses a nanobody rather than Gs. Thus, they weaken a structural explanation for strong selectivity but cannot determine the ADRB2/ADRB1 potency or efficacy ratio.

No allowed raw matched human ADRB1/ADRB2 functional dataset was found. A direct test would require the same cell background, quantified receptor expression, the same Gs/cAMP readout, matched salbutamol concentration ranges, and receptor-specific antagonists or knockout controls. Without that experiment, functional selectivity over ADRB1 remains **unresolved**.

### Exposure bridge

The clinical pharmacokinetic records give total-plasma Cmax values in healthy volunteers. Converting with molecular weight 239.315 g/mol gives:

| Inhaled dose | Total-plasma Cmax across posted formulations/studies |
|---|---|
| 180 µg | 2.51–4.09 nM |
| 200 µg | 2.17–2.67 nM |
| 800 µg | 7.01–9.86 nM |

Relative to the 68.9 nM constrained cellular ADRB2 EC50, the standard 180 µg systemic Cmax values are 17–27-fold lower, and the 800 µg values are 7–10-fold lower. This is only a concentration-scale comparison: the cellular value is nominal in an overexpressing CHO assay, while the clinical values are total plasma in healthy volunteers. Local airway concentration, epithelial-lining-fluid concentration, unbound plasma concentration, receptor occupancy, and a same-participant PK/PD relationship were not available.

The comparison shows why systemic Cmax cannot be used to claim receptor engagement at the airway. It does not argue against local airway action, because inhaled drug is delivered directly to the airway and the relevant local exposure is unmeasured.

### Bronchodilation and ADRB2 activity

The clinical trials establish salbutamol → bronchodilation with placebo, dose, and parallel/crossover controls. The cellular cAMP data and ADRB2–Gs structure establish salbutamol → ADRB2 activation. These are independent streams that converge on a coherent mechanism.

They do not constitute a causal ADRB2 → FEV1 test. None of the clinical datasets included an ADRB2-selective antagonist, ADRB2 knockdown, measured airway receptor occupancy, or a pre-specified ADRB2 genotype interaction. The correct strength is therefore:

- **Salbutamol → bronchodilation:** strong randomized perturbation evidence.
- **Salbutamol → ADRB2 activation:** strong direct functional and structural evidence.
- **ADRB2 activation → clinical bronchodilation:** moderate independent convergence, not target-specific clinical causality.
- **Selectivity over ADRB1 at airway-relevant exposure:** not established.

## Integrated assessment

The chain supported by the data is:

1. Salbutamol is a small-molecule β-adrenergic ligand with direct experimental binding to ADRB2 and ADRB1.
2. In human ADRB2-overexpressing cells, salbutamol produces a concentration-dependent Gs/cAMP response; in a separate assay it does not produce a robust β-arrestin curve.
3. A salbutamol-bound ADRB2–Gs complex is directly resolved.
4. In primary cultured human airway smooth muscle, albuterol causes a small, replicated reduction in ADRB2 mRNA that is absent after vitamin D treatment.
5. In asthma trials, inhaled albuterol/salbutamol increases FEV1 relative to placebo and with increasing cumulative dose.
6. The clinical and receptor evidence are mechanistically convergent, but no raw experiment blocks ADRB2 during bronchodilation.

The chain is not strong enough to add either of the following claims:

- ADRB2 is the dominant brake in airway smooth muscle, because transcript localization is not enriched, human genetics is null, and no direct target-specific relaxation experiment was available.
- Salbutamol is functionally selective over ADRB1 at relevant exposure, because salbutamol directly binds a conserved ADRB1 pocket, no matched functional comparison was available, and airway exposure was not measured.

## Remaining uncertainty and what would resolve it

1. **Dominant airway-smooth-muscle target:** quantitative ADRB2 protein measurements in asthmatic and control airway smooth muscle, with cell-resolved imaging or proteomics.
2. **Trigger independence:** human airway tissue contracted separately with methacholine, histamine, leukotrienes, and an exercise/cold-air proxy, followed by matched salbutamol relaxation curves.
3. **Causal ADRB2 dependence of relaxation:** ADRB2-selective antagonist, ADRB2 knockdown/knockout, and ADRB1/ADRB3 controls in the same tissue.
4. **Functional ADRB1 selectivity:** matched human ADRB1 and ADRB2 concentration-response assays with equal receptor expression, the same Gs/cAMP readout, quantified efficacy, and receptor-specific antagonists.
5. **Relevant exposure:** airway or epithelial-lining-fluid salbutamol concentrations and unbound exposure paired with FEV1 and receptor occupancy in the same participants.
6. **Clinical target mediation:** individual-level exposure-response data with a pre-specified ADRB2 genetic perturbation or another ethically acceptable target-specific intervention.

## Reproducibility

The main analyses and outputs are under `analysis/`:

- `analysis/scripts/fit_pubchem_adrb2_constrained.py` and `analysis/results/adrb2_assay_summary.txt`
- `analysis/scripts/analyze_salbutamol_structures.py` and `analysis/results/salbutamol_structure_analysis.txt`
- `analysis/scripts/analyze_gs_coupling.py` and `analysis/results/ADRB2_Gs_coupling_analysis.txt`
- `analysis/scripts/analyze_krasnow_lung.py` and `analysis/results/krasnow_lung_10x_analysis.txt`
- `analysis/scripts/analyze_krasnow_smartseq.py` and `analysis/results/krasnow_lung_smartseq2_analysis.txt`
- `analysis/scripts/analyze_GSE58434_ADRB2.py` and `analysis/results/GSE58434_ADRB2_analysis.txt`
- `analysis/scripts/analyze_gwas_adrb2.py` and `analysis/results/GCST010043_ADRB2_analysis.txt`
- `analysis/scripts/analyze_gene_burden.py` and `analysis/results/ADRB2_gene_burden_analysis.txt`
- `analysis/scripts/analyze_clinicaltrials.py` and `analysis/results/clinicaltrials_analysis.txt`
- `analysis/results/adrb2_functional_assays.png`
- `analysis/results/clinical_exposure_bronchodilation.png`
- `analysis/results/key_data_manifest.tsv`
- `analysis/scripts/verify_report_claims.py` and `analysis/results/report_claim_checks.txt` (16/16 numerical audit checks passed)

The report’s quantitative claims are taken from these executed outputs; no claim is based on docking or on a curated drug-target conclusion.
