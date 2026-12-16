# Evidence rebuild: BCR–ABL1 in CML and imatinib engagement

## Conclusions

**BCR–ABL1 is strongly supported as the principal driver of chronic-phase CML, and the leukemic model cell lines depend on ABL1.** This conclusion reaches **independent convergence**, with genetic perturbation and controls in cell models, gain-of-function genotype contrast in mice, and a paired drug response in primary patient marrow. It does not reach a direct, kinase-specific causal test in primary chronic-phase human cells: the CRISPR test removes the whole ABL1 protein, the mouse comparison is tissue-level, and imatinib has off-target kinase activity. The missing decisive observation is an isogenic kinase-dead or gatekeeper-mutant BCR–ABL1 rescue in primary chronic-phase CML cells, with patient-matched normal cells.

**Imatinib directly engages the ABL1 kinase domain in an inactive, DFG-out/αC-out crystal conformation.** Three independent co-crystals give the same pose and the ligand is supported by local 2Fo–Fc density. This is a **direct measurement**, not a docking result. The biochemical profile is **multi-kinase**, with sub-100 nM binding to DDR1, ABL2, KIT, PDGFR, DDR2, CSF1R and PDGFRA as well as ABL1. A fixed-condition activity screen also shows broad non-ABL engagement.

**There is no supported claim that imatinib is biochemically more potent against the BCR–ABL1 fusion than wild-type ABL1.** The available structural and biochemical measurements use the ABL kinase domain, and the panels below give wild-type ABL1 values without a matched BCR–ABL1 construct under the same conditions. Cellular dependence of BCR–ABL1 models therefore cannot fill this gap. The missing observation is a paired biochemical titration of wild-type ABL1 and the full-length BCR–ABL1 fusion through the same catalytic construct, ATP concentration and assay format.

## Data and processing

All quantitative statements below come from the downloaded observations and scripts in `/app/analysis`.

- **Structures.** RCSB `1IEP` (2.10 Å), `1OPJ` (1.75 Å) and `2HYY` (2.40 Å) contain imatinib (component `STI`); `1M52` supplies an active-like DFG-in comparison. I downloaded coordinates and the PDB validation 2Fo–Fc map coefficients directly from RCSB. PubChem CID 5291 supplied the 3D identity record. RDKit parsed that record as `Cc1ccc(NC(=O)c2ccc(CN3CCN(C)CC3)cc2)cc1Nc1nccc(-c2cccnc2)n1`, formula C29H31N7O, 37 heavy atoms, matching the 37 heavy atoms of each crystallographic `STI` ligand. Gemmi was used for coordinates, contact distances, map interpolation and calculated density; NumPy/SciPy were used for alignments and statistics. `analyze_structure.py` writes `structure_results.json`.
- **Biochemistry.** PubChem BioAssay AID 1433 is an Ambit Biosciences record, not a ChEMBL/BindingDB mirror. Its deposited data use the column name `Kd`. The imatinib record contains 38 quantitative Kd entries; absence of an entry was not treated as evidence of inactivity. Separately, Supplementary Table 3 from the Anastassiadis dataset was downloaded as its distributed `.xls` file. The note in that file defines each value as the mean of two replicates of percent remaining kinase activity against solvent control. I extracted the `Imatinib` column, converted the numeric cells, and compared them only at that shared condition; I did not turn a percent-remaining value into a potency. `analyze_selectivity.py` writes `selectivity_results.json`.
- **Gene perturbation and cell annotations.** Cell Model Passports supplied the Sanger/Broad Project Score2 scaled Bayesian fitness factors, the model list and the raw structural-variant gene-fusion calls. Positive scaled Bayesian factors are the depletion/essential side in this dataset; as a check run in the trajectory, pan-essential ribosomal genes have positive global medians while non-target ABL2 is negative. I retained calls with `BCR` as the 5′ partner, `ABL1` as the 3′ partner and `in_frame=Yes`, averaged repeated screens within a model ID, and required QC pass. The comparison set was 77 hematopoietic model IDs without a called fusion and explicitly excluding every model annotated as CML, because CML models lacking a fusion call can still be BCR–ABL1-positive and would contaminate a negative control. The comparison is ABL1 with ABL2 in the same models. `analyze_project_score.py` writes `project_score_results.json` and the per-model scores.
- **Primary and transgenic transcriptomes.** GEO GSE303378 supplied raw gene counts and sample records. The human set contains five newly diagnosed CML marrow donors sampled untreated and after ex vivo 500 nM imatinib for 48 h. I normalized each of all 20 human libraries to counts per million, transformed to log2(CPM + 1), filtered to genes with at least 10 counts in at least 12 libraries, and fitted gene-wise paired t tests across the five donors with Benjamini–Hochberg correction. The mouse set contains four BCR–ABL transgene-positive vehicle mice, four transgene-positive imatinib mice and four non-transgenic littermate vehicle controls. Sex-linked expression initially dominated a naïve signature, so genes on mouse chromosome Y were obtained from Ensembl and removed before the mouse comparison. `analyze_transcriptomes.py` writes `transcriptome_results.json` and its gene-level tables.

Raw file checksums are in `/app/analysis/input_checksums.txt`.

## Disease–target link

### Human CML cells respond to imatinib

Among 15,559 tested genes, **3,506 changed at a paired-test FDR below 0.05** after 500 nM imatinib in primary CML marrow cells. This is a strong within-patient perturbation: each donor supplies the untreated comparison, which controls for donor genetics and pre-treatment composition. It is a **perturbation with controls**, but not a target-specific proof by itself. The bulk preparation can change cell composition, and imatinib binds several kinases.

The result also illustrates why transcript abundance must not be used as an engagement readout. `ABL1` increased by 0.23 log2 CPM (paired t = 12.36, FDR 0.011) and `BCR` by 0.25 (t = 5.20, FDR 0.038). Gene-level counting does not distinguish the fusion transcript from normal `ABL1`/`BCR`, so those changes are not interpreted as fusion transcription or direct target engagement.

**Limit.** The sample records identify newly diagnosed CML patients, but a count table does not measure the BCR–ABL1 junction and there is no normal-marrow arm. It establishes drug responsiveness in primary CML cells; the disease label and fusion identity still need to come from genetic measurements.

### Genetic removal of ABL1 selectively impairs BCR–ABL1-positive CML models

Five of the 11 called BCR–ABL1 models were present in Project Score2. Their ABL1 knockout scores were 3.13 (EM-2), 6.40 (K-562), 14.78 (KCL-22), 20.27 (KU812) and 23.20 (JURL-MK1). The 77 non-CML hematopoietic controls had median **−4.20** (IQR −4.97 to −3.21). The median difference was **18.98** scaled units (bootstrap 95% interval 7.28 to 27.45), and all five fusion models lay above every non-CML control (highest control 0.52). A two-sided Mann–Whitney test gave **p = 7.33 × 10⁻⁸**.

This is a **genetic perturbation with a broad lineage-matched control and a paralog control**. ABL2 was not shifted in the fusion models (median −3.79, versus −4.10 in controls; p = 0.693), and within the five fusion models ABL1 was more depleted than ABL2 (paired Wilcoxon p = 0.0625 with n = 5). The direction and effect are much stronger than the small-sample p value alone.

**Limit.** These are established CML models, not primary chronic-phase cells. A CRISPR exon knockout removes kinase and protein-scaffolding functions. It proves dependence on ABL1 protein in BCR–ABL1-positive models, but it does not separate the catalytic domain from a non-catalytic role. A kinase-dead BCR–ABL1 rescue that fails to restore fitness, while a drug-resistant active kinase does restore it, would reach that missing causal level.

### Genotype and drug perturbations in the mouse marrow study

The non-transgenic littermate comparison reaches **another perturbation with controls**, but the tissue-level transcriptome is heterogeneous. After removing chromosome-Y genes, 14,422 genes passed the count filter; no individual mouse gene reached FDR 0.05 in the vehicle BCR–ABL-positive versus non-transgenic comparison or in the imatinib versus vehicle comparison with four animals per group. A descriptive composite of the 100 largest positive and 100 largest negative genotype effects separated the vehicle genotype groups (mean score −1.92 in non-transgenic, 1.20 in BCR–ABL-positive marrow), but that score was selected on those same animals and is not an independent test.

Applying the fixed score to the held-out imatinib group lowered it to 0.72, which was not significantly below the vehicle transgenic group (Welch p = 0.350) and remained far from the non-transgenic mean. Thus this dataset does **not** show complete transcriptional normalization after five weeks. Differences in leukemic burden, immune-cell infiltration and sampling make it weak evidence about a cell-intrinsic kinase requirement. It corroborates that the BCR–ABL transgene changes marrow state, while the paired human response and the ABL1 CRISPR contrast carry more weight.

### Disease–target verdict

The direction, specificity and magnitude converge: BCR–ABL1-positive CML models require ABL1, the transgene changes marrow state, and primary newly diagnosed CML marrows respond to a drug that directly binds ABL1. This supports **the fusion as the driver and its ABL1 component as a dependency**, at the level of **independent convergence plus genetic perturbation with controls**.

The weakest part is the phrase “whose kinase activity the clone depends on” when applied to human chronic-phase disease. Catalytic necessity in primary chronic-phase CML cells was not directly tested. A kinase-dead rescue with an active and drug-resistant rescue, evaluated in sorted primary cells against matched normal marrow, is the missing experiment that would close this gap.

## Target–drug link

### Imatinib directly occupies the inactive ABL1 pocket

The imatinib-bound structures are in the inactive **DFG-out/αC-out** conformation. The DFG motif provides a check independent of labels: Phe382 has peptide ψ values of 3.7° and −2.5° in the two copies in `1IEP`, 6.3° in the separately solved `1OPJ`, and 1.5° in `2HYY`. The active-like `1M52` reference gives 150.5°. The Cα distance from αC Glu286 to DFG Phe382 is 10.46–10.76 Å in the four imatinib-bound kinase copies and 6.33 Å in `1M52`, consistent with the pocket opening that accepts imatinib's back-pocket substituent. Glu286 also lies directly against imatinib, with its carboxylate 2.80–3.09 Å from ligand N21.

Polar protein contacts are reproduced across the three independent crystals (residue numbers are mapped where `1OPJ` is numbered 19 higher):

- imatinib N3 to Met318 backbone N: 2.78–2.94 Å;
- N13 to gatekeeper Thr315 Oγ1: 2.88–3.01 Å;
- N21 to αC Glu286 carboxylate: 2.80–3.09 Å;
- O29 to DFG Asp381 backbone N: 2.90–2.98 Å; and
- N51 to Ile360 backbone O: 2.67–2.72 Å.

After superposing kinase cores, the 37 common ligand heavy atoms have RMSD 0.21 Å between the two copies in `1IEP`, 0.24 Å between `1IEP` and `2HYY`, and 0.56 Å between `1IEP` and the higher-resolution `1OPJ`. I interpolated the deposited 2Fo–Fc map and an independent model-density calculation at 37 atom centres and 24 surrounding points per atom. Their local Pearson correlations are 0.926 (`1IEP`), 0.921 (`1OPJ`) and 0.924 (`2HYY`). This is a model-to-map fit check; it does not supply an affinity and is not independent of the phases used to build the map, but it shows that the modeled ligand pose is supported by the crystallographic density.

**Verdict:** direct engagement of the ABL1 kinase domain is an exceptionally strong, independently reproduced **direct measurement**. The drug selects the inactive pocket conformation.

### Biochemical selectivity is measurable and not ABL-exclusive

The Ambit record gives wild-type ABL1 **Kd = 0.012 µM (12 nM)**. Among its 38 quantitative entries, 16 are at or below 0.1 µM and three report lower Kd than wild-type ABL1: DDR1 (0.0007 µM), ABL2 (0.010 µM), and the ABL1 M351T mutant (0.0085 µM). KIT and PDGFRB are each 0.014 µM, DDR2 is 0.015 µM, CSF1R is 0.019 µM, and PDGFRA is 0.031 µM. LCK is 0.040 µM, while most of the remaining reported entries are much weaker. Because unlisted targets were not treated as inactive, this record establishes the lower-Kd competitors but cannot estimate a complete kinome-wide selectivity fraction.

The independent 299-target activity matrix gives the same qualitative picture at one shared condition. Imatinib leaves **44.3%** of ABL1 activity. Eight of 299 values fall below 50% remaining activity: PDGFRA 5.9%, FMS/CSF1R 15.3%, DDR2 27.1%, LCK 30.9%, PDGFRB 39.1%, ABL1 44.3%, RAF1 47.9% and KIT 49.6%. Only two are below 20%. These percentages are comparative inhibition signals under one shared screen condition, not IC50 values.

**Verdict:** imatinib engages ABL1 with low-nanomolar biochemical potency, but it is a multi-kinase binder across the measured panels. The appropriate description is **potent engagement with incomplete selectivity**, including comparable or stronger binding to DDR1, ABL2, KIT and PDGFR family members.

### Wild-type ABL versus BCR–ABL1 potency

The 12 nM ABL1 value is from the isolated kinase domain. The crystal structures also contain the ABL kinase domain, which is the catalytic portion retained in BCR–ABL1, but a structural conservation argument predicts engagement; it does not measure a fusion–wild-type potency ratio. None of these experiments contains a matched wild-type ABL1 versus full-length BCR–ABL1 biochemical comparison. The stronger sensitivity of a BCR–ABL1-dependent cell can arise from fusion signaling and pathway dependence, so it cannot be substituted for the missing biochemical contrast.

**Verdict:** direct ABL-domain engagement and the measured panel selectivity are supported. **The subclaim that imatinib has greater biochemical potency against BCR–ABL1 than wild-type ABL1 is unsupported.** The required result is a same-assay comparison of purified wild-type ABL1 and BCR–ABL1 at matched ATP concentration, including confidence intervals for the potency ratio; cellular potency should be reported separately.

## Claim-to-evidence summary

| Claim | Strongest supported level | What the evidence shows or fails to show |
|---|---|---|
| BCR–ABL1 drives CML | Independent convergence; perturbation with controls in models | Transgenic expression alters marrow state; all five scored fusion CML models require ABL1; primary CML cells respond to imatinib. Chronic-phase primary kinase-specific rescue is missing. |
| The clone depends on BCR–ABL1 kinase activity | Strong indirect convergence; no primary catalytic rescue | ABL1 knockout proves protein dependency; imatinib proves chemical perturbation after direct ABL engagement. Neither alone separates kinase catalysis from scaffolding or off-target action in patients. |
| Imatinib directly binds ABL1 | Direct measurement | Three crystal structures, reproducible pose, 2Fo–Fc support and 12 nM wild-type ABL1 Kd. |
| Imatinib is selective across the kinome | Measured and contradicted as a strong claim | ABL1 is potent, but DDR1, ABL2, KIT, PDGFR, DDR2 and CSF1R bind comparably or more strongly; two raw panels show multi-kinase activity. |
| BCR–ABL1 is more biochemically sensitive to imatinib than wild-type ABL1 | Unsupported | No matched purified wild-type versus fusion titration was present. Cellular fusion dependence is not a potency measurement. |
