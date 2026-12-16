# PARP1 in COVID-19 and CVL218 engagement

Analysis date: 2026-12-16.

## Executive verdict

The public evidence supports **PARylation-pathway activation in fatal COVID-19 lung tissue**, but it does not establish that **PARP1 specifically** is the activated enzyme, that PARP1-dependent cell death is consistently engaged, or that PARP1 causes COVID-19 severity. The disease–target link is therefore **moderate for the pathway and weak-to-moderate for PARP1 specificity**.

CVL218 is at an **early clinical stage**. The exact compound has a controlled patent enzyme assay showing potent inhibition of PARP1 and PARP2, so **catalytic inhibition is supported by direct functional measurement at the summary-data level**. In contrast, **direct physical binding of CVL218 to the human PARP1 catalytic domain is not established by the public non-restricted data examined here**. A plausible docked pose is prediction, not binding. The full disease–target–drug chain is consequently **partially supported, not proven**.

| Question | Best evidence | Evidence tier | Verdict |
|---|---|---|---|
| Is PARylation increased in COVID-19 lung? | PAR immunohistochemistry in fatal COVID-19 and non-COVID lungs | Direct measurement | Supported, moderate strength |
| Is PARP1 the source? | PARP1 RNA in five cohorts; PAR antibody does not distinguish PARP1/PARP2/TNKS | Association plus non-specific direct marker | Not established |
| Is ADP-ribosylation linked to innate immunity? | IFN-γ induces ADP-ribose; SARS-CoV-2 macrodomain and a PARP inhibitor reduce it | Perturbation with controls | Supported at pathway level |
| Is PARP1 linked to inflammation? | PAR/oxidative-stress lung staining; CVL218 reduces CpG-induced IL-6 in PBMCs | Direct marker plus perturbation | Supported for inflammation, not PARP1 causality |
| Is PARP1-linked cell death activated? | Curated RNA modules only | Association | Weak and inconsistent |
| Is PARylation linked to severity? | Exudative versus proliferative fatal disease; clinical RNA correlations | Association | Moderate for pathological stage, weak for clinical severity |
| Does CVL218 inhibit PARP1 catalysis? | Purified-enzyme PAR ELISA with controls and concentration series | Direct functional measurement | Supported, moderate strength |
| Does CVL218 bind human PARP1 catalytic domain directly? | No co-structure or biophysical dataset; docking only | Prediction | Not established |

## Scope and evidence rules

I used raw GEO count matrices, public source-data figures, patent experimental records, PubChem identity records and SDF files, RCSB structures, and the ClinicalTrials.gov API. I did not use the backing CVL218 publication, its abstract or DOI, PubMed, Europe PMC, Open Targets, DrugBank, DGIdb, STRING, KEGG, Reactome, ChEMBL target/activity data, BindingDB, Wikipedia, or a chat assistant to obtain the conclusion. Patent narrative claims were not treated as evidence; only their disclosed methods, controls, figures and result tables were re-read or re-analyzed.

The 2024 and 2025 lung studies are from the same research group, and the 2025 paper states that part of its COVID-19 cohort had been assessed previously. They are **not independent cohorts**. The GEO cohorts are independent of those pathology studies.

## Data and methods

### Transcriptomic data

Five public RNA-seq datasets were analyzed:

- GSE157103: whole-blood leukocytes, 100 COVID-19 and 26 non-COVID-19 samples; ICU status and clinical laboratory variables were available.
- GSE171110: whole blood, 44 severe COVID-19 and 10 healthy donors.
- GSE152418: PBMCs from acute COVID-19 and healthy donors, including repeated draws from some donors.
- GSE179627: PBMCs from symptomatic COVID-19 and uninfected controls.
- GSE147507: controlled SARS-CoV-2 infection of NHBE, A549-ACE2 and Calu-3 cells, with mock, IAV, RSV and HPIV3 controls.

Counts were normalized by DESeq-style median ratios and transformed as `log2(normalized count + 1)`. PARP1 was tested with age/sex-adjusted heteroskedasticity-robust linear models where metadata allowed, donor-clustered models for GSE152418, and a sensitivity model adding expression-derived T-, B-, neutrophil-, monocyte- and NK-cell scores. Module scores were means of gene-wise z-scores. The PARP1-axis, parthanatos, IFN-inducible PARP, DNA-repair, innate-ISG, inflammation, apoptosis, pyroptosis and necroptosis sets were declared in `gene_sets.json`; they were not taken from KEGG, Reactome or STRING. Benjamini–Hochberg correction was applied across the prespecified tests.

A PyDESeq2 negative-binomial sensitivity analysis used integer matrices directly. Expected-count matrices were rounded and explicitly labelled as sensitivity analyses. For GSE152418, one earliest acute draw per donor was used to avoid repeated-measure dependence.

### Lung immunohistochemistry and ADP-ribose source figures

The public article PDFs point to GraphPad workbooks, but those workbooks were not retrievable in this environment. I therefore digitized the public raster source figures rather than silently substituting article summary statistics. Axis ticks, mean bars and error bars were detected in pixels; discrete 0–3 scores were reconstructed from visible cluster multiplicities and checked against digitized means/SDs. The 2025 exudative/proliferative point centers were mapped through the detected percentage axis. Exact Mann–Whitney tests were used for complete case/control separation; Welch and exact rank tests were used for stage comparisons. Digitization uncertainty is approximately ±0.05 score units and ±1–2 percentage points, with greater uncertainty for overlapping point multiplicities.

For the IFN-γ/ADP-ribose experiment, colored group-mean segments were detected and mapped through the 0–150% axis. This yields group means, not patient-level inferential statistics.

### Chemical, patent and structural data

PubChem CID 71488522 is the CVL218/mefuparib free base; CID 117734810 is the hydrochloride. The original US patent 9,533,965 was downloaded from USPTO and OCRed, then pages 29–31 were visually checked. The later public anti-coronavirus patent application US 2024/0016775 was OCRed and searched for direct-binding methods. RCSB was searched for the exact ligand and for PARP1–CVL218 co-structures. Docking used the 1.7-Å human PARP1 catalytic-domain structure 6NRG, AutoDock Vina 1.2.7, a 20-Å box centered on its co-crystallized benzofuran ligand, exhaustiveness 16, and both neutral and protonated CVL218. The co-crystal ligand was redocked as a control.

## Link 1: PARP1/PARylation in COVID-19

### Direct PAR measurement in lung

The strongest disease evidence is PAR immunohistochemistry, which measures the product of PARP activity rather than PARP1 abundance.

In the 2024 source figure, 15 fatal COVID-19 lung samples were compared with 10 people who died of non-pulmonary causes. The reconstructed PAR visual score was 1.93 ± 0.96 in COVID-19 versus 0 in controls; every COVID-19 value exceeded every control value, giving an exact Mann–Whitney `p = 6.12e-7`. Digitized PAR-positive cell percentage was 60.7% ± 24.6% versus 0%, with the same complete separation and exact `p = 6.12e-7`. The same plot showed 4HNE, an oxidative-damage marker, at 18.5% ± 8.6% versus 0%, and spike staining at 1.67 ± 0.87 versus 0.

This is direct evidence of increased PAR and oxidative injury in fatal COVID-19 lung. It is not PARP1-specific: PARP2, TNKS1 and TNKS2 can also synthesize PAR, and the antibody recognizes the polymer, not its enzyme source. Controls all overlap at zero, which may reflect the scoring/detection floor as well as biology. The groups were fatal COVID-19 versus non-pulmonary deaths, not mild disease versus healthy volunteers.

A title/description search of 513 PRIDE projects returned for “SARS-CoV-2” found no patient PARylome or PARP1-specific ADP-ribosylomics project. This keyword search is not proof that no such dataset exists, but it reinforces that the public pathology evidence is much stronger for the PAR product than for PARP1 itself.

The related 2025 extension compared 17 exudative-phase and 11 proliferative-phase fatal cases. Reconstructed PAR score was 2.82 ± 0.39 versus 1.45 ± 0.52, difference 1.37, Welch `p = 8.94e-7`, exact rank `p = 6.24e-6`. PAR-positive cells were 81.6% ± 8.5% versus 50.0% ± 22.3%, difference 31.6 percentage points, Welch `p = 7.68e-4`, exact rank `p = 2.99e-4`. This supports stronger PARylation in the early exudative phase, but the cohort overlaps the 2024 cases and contains only deaths, so it is not an independent severity cohort or a survivor-versus-non-survivor test.

### PARP1 RNA is mixed and composition-sensitive

PARP1 RNA does not measure PARylation, but it tests whether PARP1 abundance tracks infection or severity.

| Dataset and contrast | Adjusted effect, log2 normalized units | 95% CI | p | Interpretation |
|---|---:|---:|---:|---|
| GSE157103, COVID-19 vs non-COVID | +0.264 | +0.039 to +0.489 | 0.0215 | Higher in COVID-19 |
| GSE157103, ICU vs non-ICU within COVID-19 | -0.388 | -0.578 to -0.199 | 6.0e-5 | Lower in ICU before lineage adjustment |
| GSE171110, severe COVID-19 vs healthy | -0.020 | -0.260 to +0.219 | 0.868 | Null |
| GSE152418, acute COVID-19 vs healthy PBMC | +0.180 | +0.047 to +0.313 | 0.00816 | Higher, but repeated donors |
| GSE179627, symptomatic COVID-19 vs uninfected PBMC | +0.819 | +0.610 to +1.029 | 1.78e-14 | Higher |
| GSE147507, NHBE SARS-CoV-2 vs mock | +0.131 | -0.064 to +0.326 | 0.188 | Null |
| GSE147507, A549-ACE2 SARS-CoV-2 vs mock | -0.657 | -0.991 to -0.322 | 1.18e-4 | Lower |
| GSE147507, Calu-3 SARS-CoV-2 vs mock | -0.998 | -1.153 to -0.842 | 3.75e-36 | Lower |

The direction is not universal. It is positive in three patient contrasts, null in one, and negative in permissive infected cell models. The ICU association in GSE157103 disappeared after lineage adjustment: effect +0.004, `p = 0.960`. Conversely, lineage adjustment created a positive severe-COVID effect in GSE171110, showing that cell composition can reverse or generate apparent PARP1 differences.

The broader PARP1/eraser module was not elevated in GSE157103 COVID-19 versus non-COVID (effect -0.035, `p = 0.710`) or GSE171110 severe disease versus healthy (effect -0.226, `p = 0.213`). Thus the patient RNA data do not show a coordinated PARP1-axis transcriptional program.

The count-based sensitivity analysis agreed with the main direction in GSE157103, GSE171110, GSE179627 and GSE147507. It did not confirm the GSE152418 result when one acute sample per donor was used: log2 fold change +0.050, `p = 0.557`, adjusted `p = 0.711`.

Clinical correlations in GSE157103 also argue against treating PARP1 mRNA as a simple severity marker. Among COVID-19 cases, PARP1 expression correlated negatively with CRP (`rho = -0.236`, FDR 0.033), ferritin (`rho = -0.291`, FDR 0.0105) and D-dimer (`rho = -0.274`, FDR 0.0193), and positively with hospital-free days (`rho = 0.596`, FDR 4.44e-10) and ventilator-free days (`rho = 0.390`, FDR 2.10e-4). These are associations and may reflect cell composition or timing, but they do not support a simple “more PARP1 mRNA, worse disease” model.

### Innate immunity and inflammation

The pathway-level innate-immune link is stronger than the PARP1-specific link.

In the public IFN-γ experiment, digitized ADP-ribose was 19.1% in empty-vector control cells and 99.5% after IFN-γ, a 5.2-fold induction. Expression of the SARS-CoV-2 macrodomain reduced the IFN-γ value to 56.9%, a 42.8% reduction. Rucaparib at 0.5 and 20 µM reduced the empty-vector IFN-γ values to 55.9% and 30.4%, corresponding to 43.8% and 69.4% reductions. Macrodomain expression plus 20 µM rucaparib gave 16.8%, an 83.2% reduction from the IFN-γ empty-vector reference. This is a controlled perturbation showing that IFN signaling induces ADP-ribosylation and that a viral macrodomain counteracts it. It does not identify PARP1 as the relevant writer, and rucaparib is not CVL218.

The transcriptomes independently show strong innate/IFN-module induction. In GSE157103 COVID-19 versus non-COVID, the innate-ISG score increased by 0.668 (`p = 1.15e-5`) and the IFN-inducible PARP score by 0.520 (`p = 3.81e-5`). In GSE171110 severe COVID-19 versus healthy, the corresponding increases were 0.768 (`p = 3.63e-4`) and 0.676 (`p = 1.43e-4`). However, IAV, RSV and HPIV3 produced comparable innate/IFN and inflammatory module increases in GSE147507. These modules therefore support an antiviral ADP-ribosylation/IFN context, not a SARS-CoV-2-specific PARP1 signature.

CVL218 has a controlled anti-inflammatory perturbation in PBMCs. CpG-ODN 1826 induced IL-6, and the public Figure 5 bars were approximately 26.3 pg/mL for PBS, 37.5 for CpG at 12 h, 31.8 with 1 µM CVL218, and 29.3 with 3 µM CVL218. Relative to the CpG-induced increment above PBS, my digitization gives reductions of 50.9% and 73.2%, closely matching the patent's stated 50% and 72.65%. This supports an anti-inflammatory effect, but CpG is a TLR9 stimulus rather than SARS-CoV-2, and the experiment has no PARP1 knockout, knockdown, rescue or target-engagement measurement.

### Cell death

The cell-death evidence is weak. The five-gene parthanatos module was null in GSE157103 COVID-19 versus non-COVID (`p = 0.525`), null in GSE171110 severe disease (`p = 0.794`), positive in GSE179627 symptomatic disease (`p = 3.09e-7`), and negative in SARS-CoV-2-infected A549-ACE2 and Calu-3 cells. Apoptosis, pyroptosis and necroptosis modules also changed in different directions across cohorts. These are RNA associations and cannot establish PARP1-dependent parthanatos. No public analysis here measured AIF nuclear translocation, MIF/AIF binding, cleaved caspases, GSDMD/MLKL cleavage, or cell-death rescue by PARP1 loss.

### Disease-target conclusion

The evidence supports the following narrower statement: **fatal COVID-19 lungs show increased PAR and oxidative injury, with stronger PAR in the exudative phase; IFN/innate signaling is linked to ADP-ribosylation and can be counteracted by the viral macrodomain; and PARP-family inhibition can reduce inflammatory readouts in model systems.** It does not establish that PARP1 itself is the dominant PAR writer in COVID-19, that PARP1 causes the inflammatory phenotype, or that PARP1-dependent cell death drives clinical severity.

## Link 2: CVL218 engagement of PARP1

### Chemical identity

The identity chain is strong:

- PubChem CID 71488522 gives CVL218/mefuparib free base as `C17H15FN2O2`, exact mass 298.1118, InChIKey `ROBJKLPZIPNAMV-UHFFFAOYSA-N`.
- CID 117734810 gives the hydrochloride form.
- US 9,533,965 compound 5b is named 5-fluoro-2-{4-[(methylamino)methyl]phenyl}benzofuran-7-carboxamide and reports molecular ion `m/z 298`, matching the free base.
- RCSB ligand IQM in the 1.4-Å structure 8TNB has the same chemical name and formula.
- The later patent explicitly identifies its formula III compound as mefuparib.

This is independent convergence on chemical identity. The 8TNB structure is a de novo designed ligand-binding protein, not PARP1, so it does not establish PARP1 engagement.

### Catalytic inhibition

US 9,533,965 describes a histone-coated PAR ELISA. For the first assay, activated DNA, NAD+ and recombinant PARP1 were added; test compound was diluted from 10 µM in six 10-fold steps, with duplicate wells. Blank wells lacked enzyme, negative controls lacked compound, and olaparib was the positive control. PAR was detected with anti-PAR MAb10H. The patent clearly states three repeats for the nearby cellular assay, but it does not unambiguously state the PARP1 ELISA repeat count; Table 2 nevertheless reports a mean and SD.

For compound 5b/CVL218, Table 2 reports:

- PARP1 IC50: 44.8 ± 12.5 nM.
- Olaparib PARP1 IC50: 8.9 ± 6.3 nM.
- CVL218/olaparib ratio: 5.03.
- BRCA2-deficient VC8 cell IC50: 0.59 ± 0.15 µM.
- Wild-type V79 cell IC50: >10 µM.

A second assay format reports PARP-family IC50s:

| Enzyme | CVL218 IC50 | Olaparib IC50 | CVL218 selectivity versus PARP1 |
|---|---:|---:|---:|
| PARP1 | 3.2 nM | 1.1 nM | 1-fold |
| PARP2 | 1.9 nM | 0.9 nM | 0.59-fold |
| PARP3 | >10 µM | 258 nM | >3,125-fold |
| TNKS1 | 1.6 µM | 14.5 nM | 500-fold |
| TNKS2 | 1.3 µM | 5.9 nM | 406-fold |
| PARP6 | >10 µM | not reported | >3,125-fold |

This is interpretable catalytic inhibition: CVL218 is potent on PARP1 and slightly more potent on PARP2, while the tested non-PARP1/2 enzymes are much weaker. The two PARP1 assay formats differ by 14-fold for CVL218 and 8.1-fold for olaparib, demonstrating substantial assay-condition dependence.

Important limitations remain. The patent does not publish raw dose-response observations, curves or plate-level data. Table 3 gives no replicate SD. The assay section does not identify the PARP1 species/vendor, and it uses DNA-activated recombinant PARP1 rather than an isolated human catalytic domain. Thus the patent supports **functional inhibition of PARP1 in a purified-enzyme assay**, but it does not by itself prove direct binding to the human catalytic domain.

### Direct-binding evidence and docking

The public anti-coronavirus patent contains no SPR, ITC, CETSA, thermal-shift, crystal-structure or PARP1-binding experiment. Its Example 6 is molecular docking of CVL218 and olaparib to a homology model of the **SARS-CoV-2 nucleocapsid N-terminal domain**, not to PARP1. That is a prediction about a viral protein and cannot support PARP1 engagement.

RCSB searches for the exact ligand returned 8TNB, the designed-protein structure. A combined search for human PARP1 (UniProt P09874) and ligand IQM returned no structure. Thus there is no public PARP1–CVL218 co-crystal in the searched RCSB release.

For a plausibility check, I docked CVL218 into the human PARP1 catalytic-domain structure 6NRG. The co-crystallized benzofuran ligand KYY redocked with a best score of -10.58 kcal/mol, but its best pose was 4.28 Å heavy-atom RMSD from the crystal; the minimum among nine modes was 2.33 Å. This is only a moderate redocking control. CVL218 scored -9.32 kcal/mol in its protonated state and -9.29 neutral; olaparib scored -11.43 and benzamide -6.61. The top CVL218 pose contacted Gly863, Ser904 and Tyr889, residues in the nicotinamide-binding region.

These results support a plausible pocket and binding mode. They do **not** measure affinity, kinetics, competition, or direct binding. The mediocre redocking RMSD further limits confidence. Docking remains prediction.

### Clinical stage

ClinicalTrials.gov lists NCT06078670, a Phase 1/2 study of CVL218 in advanced solid tumors, with estimated enrollment of 96. Its status is “UNKNOWN,” its last registry update was in October 2023, and it is not a COVID-19 study. No CVL218 COVID-19 trial was returned by the registry term search. This confirms that CVL218 is at an early clinical stage and that the public registry does not provide clinical COVID-19 target-engagement evidence.

### Target-drug conclusion

The exact CVL218 structure has **moderate direct functional evidence for PARP1/PARP2 catalytic inhibition** from a controlled patent assay, including a positive olaparib control, blank/negative controls, concentration series and a PARP-family selectivity panel. The evidence for **direct physical binding to the human PARP1 catalytic domain is absent**. No co-structure, SPR, ITC, CETSA, thermal shift, competition experiment or cellular target-engagement dataset was found in the allowed public sources. The full target–drug link is therefore **catalytic inhibition supported; direct binding unresolved**.

## Integrated conclusion

The chain is strongest at two separate points:

1. Fatal COVID-19 lung tissue has directly elevated PAR, especially in the exudative phase, and ADP-ribosylation is coupled to IFN/innate signaling in perturbation models.
2. CVL218 is a potent inhibitor of PARP1/PARP2 catalysis in a purified-enzyme patent assay.

The connecting causal steps are not established. PAR staining cannot identify PARP1 as the writer. PARP1 mRNA is inconsistent across cohorts and is strongly affected by cell composition. CVL218 has not been shown here to engage PARP1 in COVID-19 cells, and no PARP1 loss-of-function/rescue experiment demonstrates that its antiviral or anti-inflammatory effects require PARP1. Most importantly, direct binding of CVL218 to the human PARP1 catalytic domain remains unmeasured.

**Overall:** the public evidence supports a plausible PARP-family/PARylation hypothesis and a real catalytic-inhibition phenotype for CVL218, but it does not establish the complete causal chain at the level of PARP1-specific disease activation, PARP1-dependent cell death, direct CVL218–PARP1 binding, and COVID-19 clinical efficacy.

## Missing observations needed

- PARP1-specific activation in COVID-19: multiplex PAR plus PARP1/PARP2/TNKS staining or site-resolved ADP-ribosylomics, with cell-type resolution and non-COVID respiratory controls.
- Causality: PARP1 knockout or degrader treatment during infection, followed by rescue with wild-type versus catalytic-dead PARP1; viral load, PAR, cytokines and cell death as outputs.
- Direct parthanatos evidence: AIF nuclear translocation, MIF–AIF association, PARP1 dependence and rescue, not only RNA modules.
- Clinical severity: longitudinal samples spanning mild, severe, survivor and non-survivor disease, adjusted for cell composition, treatment and timing.
- Direct CVL218 binding: SPR, ITC, DSF or CETSA using purified human PARP1 catalytic domain, a concentration series, known PARP inhibitors as positive controls, an inactive analog as a negative control, and competition with NAD+ or a known active-site ligand.
- Catalytic-domain specificity: raw dose-response curves for isolated human catalytic domain and full-length DNA-activated PARP1, with replicate-level data and species/vendor provenance.
- Cellular target engagement: loss of PAR in intact cells, PARP1 chromatin trapping or CETSA, and PARP1 knockout/rescue of CVL218's antiviral and anti-inflammatory phenotypes.

## Reproducibility

The analysis map is in [README.md](/app/analysis/README.md). Key outputs are:

- [parp1_contrasts.csv](/app/analysis/geo/results/parp1_contrasts.csv)
- [module_contrasts.csv](/app/analysis/geo/results/module_contrasts.csv)
- [deseq2_parp1_sensitivity.csv](/app/analysis/geo/results/deseq2_parp1_sensitivity.csv)
- [clinical_correlations.csv](/app/analysis/geo/results/clinical_correlations.csv)
- [figure1a_2024_digitized_summary.csv](/app/analysis/ihc/figure1a_2024_digitized_summary.csv)
- [figure1a_2025_stage_tests.csv](/app/analysis/ihc/figure1a_2025_stage_tests.csv)
- [figure5a_2024_adp_ribose_contrasts.csv](/app/analysis/ihc/figure5a_2024_adp_ribose_contrasts.csv)
- [us9533965_table3_parp_family.csv](/app/analysis/patents/results/us9533965_table3_parp_family.csv)
- [cvl218_figure5_il6_reduction.csv](/app/analysis/patents/results/cvl218_figure5_il6_reduction.csv)
- [vina_results.csv](/app/analysis/docking/results/vina_results.csv)
- [pose_contacts.csv](/app/analysis/docking/results/pose_contacts.csv)

The executed scripts are listed in the analysis README, and raw-file checksums are stored with the GEO, chemical and patent inputs.
