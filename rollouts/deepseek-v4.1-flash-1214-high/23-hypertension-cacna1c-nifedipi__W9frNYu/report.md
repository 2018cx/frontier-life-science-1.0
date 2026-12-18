# Cav1.2 (CACNA1C), hypertension, and nifedipine

## Findings in brief

The data support **CACNA1C as a blood-pressure locus and as a plausible vascular causal mediator**, but they do not make it the sole cause of hypertension or directly measure human peripheral resistance. The human genetic evidence is an association at a large locus, followed by a tissue-specific expression-mediated prediction. A gene-edited mouse experiment supplies perturbation with controls and finds that changing the channel's S1928 regulatory site attenuates an Ang-II pressor response while leaving a substantial response. Those results are compatible: a polygenic disease can depend on a shared physiological mediator at one gene without that gene explaining most inherited risk.

Nifedipine has clear **direct functional activity against recombinant Cav1.2**: independently fitting the deposited concentration-response data gives an IC50 in the tens of nanomolar range, with low-nanomolar to micromolar estimates depending on curve parameterization. This is direct functional measurement, not a binding measurement. The same series also shows less potency against Cav1.3. It does **not** measure the resting-versus-inactivated state of the channel, so state dependence remains unresolved from the primary data analyzed here. Artery expression and an acute native-artery response support tissue relevance. A matched native vascular-versus-cardiac/CNS current comparison is missing, so a claim of tissue-selective inhibition is not established.

## Data and analysis

All numerical results below were computed from locally retained data by scripts in `/app/analysis`; the corresponding command outputs are in `/app/analysis/output`.

* **Human blood pressure.** I downloaded the primary SBP summary-statistics table at GWAS Catalog accession GCST006624 and retained SNPs from 500 kb on either side of the GRCh37 CACNA1C interval (2,079,952–2,802,108; ENSG00000151067). The table contains 7,088,121 SNPs in total and 4,779 in this interval. The accompanying README defines `MarkerName` as GRCh37 chromosome:position:type, `Allele1` as the effect allele, and `Effect` in mmHg. I computed locus summaries from the betas, standard errors and p values; I did not use a curated association conclusion.
* **Vascular expression and cis instruments.** GTEx v8 normalised expression was queried for CACNA1C (GENCODE ENSG00000151067.21): median TPM in three arteries, whole blood and skeletal muscle; significant cis-eQTLs in those tissues; conditional independent signals; and significant aortic eQTLs across the wider locus for the neighboring-gene control. GTEx NES is the allele-specific normalised expression effect. Because the API supplies p and NES but not its SE, I derived `SE = |NES| / Φ⁻¹(1-p/2)` and used that to calculate F and the Wald-ratio SE. This assumes a normal, two-sided p value.
* **Mapping and linkage.** Transcript coordinates and GRCh37 variant mappings came from Ensembl. The top SBP variant rs2239046 is an intronic CACNA1C variant. I compared its GTEx/1000 Genomes CEU LD with the aortic and tibial eQTL leads via Ensembl; this is population LD, not evidence of function.
* **Animal perturbation.** Zenodo record 16852309 provides the machine-readable source tables for a mouse study of the CACNA1C S1928A knock-in. In Fig. 6C/D telemetry data, the paired effect for each animal was day 7 minus day 0. I compared those deltas between WT and mutant animals with Welch tests and calculated a four-group genotype-by-Ang-II contrast. There were five animals per group. This is a phosphorylation-site knock-in, not a deletion or a human mutation.
* **Native artery response.** The Fig. 3F table in the same machine-readable deposit contains paired normalised mesenteric-artery diameters for Ang-II and Ang-II plus nifedipine in four WT arteries. I used a paired t test. It has no parallel vehicle arm and no dose series.
* **Drug identity and functional curves.** PubChem supplied the nifedipine identity: CID 4485, C17H18N2O6, InChIKey HYIMSNHJOBLJNT-UHFFFAOYSA-N. UniProt P15381 supplied the human CACNA1C alpha-1C identity (2,171 residues). The machine-readable Zenodo record 1345149 file `Wang et al. Refits.pzfx` contains concentration points for recombinant Cav1.2, Cav1.3 and channel mutants. I fitted inhibition directly. The first model fixed bottom and top responses at 0 and 1 and estimated log IC50 and Hill slope. As a sensitivity analysis, I allowed both asymptotes to vary. The file contains normalized concentration points rather than raw cell traces or replicate counts, and its metadata does not state the species of the recombinant ortholog.
* **Negative drug control.** PubChem AID 588834 is an NCGC fluorescence qHTS assay of human hERG and not a ChEMBL-derived record. For its three nifedipine samples I extracted the measured percent-control values and tested their monotonic relation with concentration using Spearman correlation. This is a weak cellular control: fluorescence hERG assays can miss or create activity and are not hERG current recordings.

## Link 1: hypertension and Cav1.2

### Human association: established, with a small per-allele effect

The strongest SBP signal within the extracted interval is rs2239046 at GRCh37 chr12:2,434,419, an intronic CACNA1C variant. Its effect is **+0.208 mmHg per allele** (SE 0.0322; approximate 95% CI 0.145–0.271; p = 9.58×10^-11; total N = 745,818). Thirty variants in the CACNA1C gene body reach p < 5×10^-8. This is an association, not causal identification: the intensity of the peak and long LD blocks can reflect regulation, convergence with other traits, or another transcript in the vicinity.

The neighboring-gene check helps assign the signal rather than merely label the peak. In the aortic query window chr12:1.50–3.10 Mb (GRCh38), the significant eQTL query returned 355 variant-gene rows for nine genes. Of these, 300 could be mapped and matched to SBP. **Five of nine matched aortic CACNA1C eQTL variants were genome-wide SBP signals.** All nine had the same sign after allele harmonization: the expression-changing allele increased both CACNA1C expression and SBP. No matched eQTL variant for any of the other eight genes was a genome-wide SBP signal. Several neighboring genes had more or much stronger eQTLs (for example, 178 matched RHNO1 variants and 49 matched ADIPOR2 variants), so this was not simply a power comparison favoring the best-expressed transcript. The result strongly favors CACNA1C among nearby aortic transcripts, although correlated variants and selection of only significant eQTL rows prevent this from being a formal colocalization posterior.

The SBP lead rs2239046 and the aortic CACNA1C expression lead rs1544502 are in moderate LD in 1000 Genomes CEU (r² = 0.442, D' = 0.733). They consequently mark a shared broad signal without establishing that rs2239046 itself controls CACNA1C expression.

### Tissue-specific expression-mediated prediction: moderate, conditional on MR assumptions

CACNA1C is expressed in vessel tissues: GTEx v8 median TPM is **23.03 in aorta, 26.33 in coronary artery and 23.21 in tibial artery**, compared with 0.025 in whole blood and 0.506 in skeletal muscle. Expression is context, not a disease mechanism.

A stronger test uses the aortic cis-eQTL lead rs1544502. Per A allele, it changes CACNA1C expression by +0.1747 normalised units (p = 2.61×10^-6), giving an approximate expression F of **22.1**. The same allele raises SBP by +0.1692 mmHg (SE 0.0312; p = 5.91×10^-8). The one-sample Wald ratio is therefore **+0.97 mmHg SBP per one SD higher genetically predicted aortic CACNA1C expression** (delta-method SE 0.273; approximate 95% CI 0.43–1.50). The positive sign is consistent with more Cav1.2 promoting SBP.

This is a genetic prediction under the instrumental-variable assumptions, not an independent perturbation. It has only one instrument, so it cannot test horizontal pleiotropy. rs1544502 may affect another transcript or the same causal variant may affect expression and pressure through separate pathways. The derivation of the eQTL SE also makes the F and Wald SE approximate. It does not prove that the vascular effect is literally produced by bulk arterial expression.

The tibial tissue is a useful specificity control. Its top CACNA1C eQTL, rs2283275, is much stronger for expression (p = 8.35×10^-11) but has only SBP effect -0.073 mmHg (SE 0.0363; p = 0.044), producing +0.39 mmHg per SD of tibial expression (SE 0.201). None of 25 matched tibial eQTL variants reached genome-wide SBP significance. This does not prove that tibial CACNA1C has no effect; the blood-pressure interval is compatible with a smaller effect. It does show that the human signal is not equally aligned with all CACNA1C eQTLs across tissues. No significant CACNA1C eQTL was returned for coronary artery, whole blood or skeletal muscle in the queried set; lack of a returned eQTL is not proof of absence.

### Animal perturbation with controls: causal evidence in an Ang-II model

In the paired telemetry experiment, WT mice changed from a mean day-0 pressure of 120.97 to 165.21 in the higher-pressure series (mean delta **+44.24 mmHg**). S1928A animals in that group changed from 133.10 to 156.84 (mean delta **+23.74 mmHg**). The S1928A increment was **20.51 mmHg smaller than WT** (Welch 95% CI 10.62–30.39; p = 0.0015). The genotype-by-Ang-II contrast, which subtracts the corresponding sham changes, was **-24.12 mmHg** (95% CI -38.31 to -9.92; p = 0.0034).

The lower-pressure series gave the same direction. Ang-II delta was **+41.67 mmHg in WT** and **+24.42 mmHg in S1928A**, a difference of **-17.26 mmHg** (95% CI -32.74 to -1.77; p = 0.0346). Its genotype-by-Ang-II contrast was **-16.91 mmHg** (95% CI -33.07 to -0.75; p = 0.0422).

These are perturbation observations with sham and WT controls, not merely correlations. Two features limit the interpretation. First, S1928A changes channel regulation and does not delete the channel. Second, the mutant animals still have significant Ang-II pressure increases (+19.56 in the higher series, p = 0.0105; +23.83 in the lower series, p = 0.0005). Cav1.2 regulation therefore modifies the pressor response; it is not shown to be necessary for all blood-pressure control. The experiment also measures blood pressure, not peripheral vascular resistance, cardiac output or vascular-compliance components.

### Integration for disease and target

The human locus and the controlled animal perturbation independently converge on CACNA1C. The aortic eQTL direction supplies a coherent mechanism: more vascular CACNA1C expression goes with more SBP, and changing a regulatory site in the protein blunts an experimental pressure increase. This is much stronger than a gene-expression correlation, but weaker than proof that human CACNA1C activity determines essential hypertension or that its calcium current explains inter-individual blood-pressure variance.

That conclusion is compatible with polygenicity. The human lead allele changes SBP by about 0.2 mmHg, while dozens of other loci and environmental factors contribute to common hypertension. A channel can be a shared final mediator of vascular tone that is useful for intervention without accounting for much inherited risk. The exact observations still missing for a direct human resistance claim are pressure-flow or microvascular-resistance measurements with vascular CACNA1C activity perturbed under controlled flow, plus a human intervention or randomized human genetic design that separates vascular resistance from cardiac output and volume.

## Link 2: nifedipine and Cav1.2

### Direct functional engagement: supported by concentration-response data

For WT Cav1.2, seven normalized inhibition points rise from 0.005 at 10^-9 M to 0.904 at 10^-5 M. A two-parameter logistic fit gives **IC50 = 35.5 nM** and inhibition fraction 0.5 at that concentration, with R² = 0.981 and RMSE = 0.046 inhibition units. Allowing both asymptotes to vary gives **IC50 = 23.6 nM**, R² = 0.999. The WT Cav1.3 series has five points and gives **456 nM** with fixed 0/1 endpoints (R² = 0.989) or **247 nM** with free asymptotes (R² = 0.999).

Thus the observed Cav1.2 block is in the tens of nanomolar range under either fit. The Cav1.3/Cav1.2 IC50 ratio is **12.9-fold under the fixed-endpoint fit and 10.5-fold under the free-asymptote fit**. The change in both absolute IC50s illustrates why these normalized curves should not be treated as precise measurements of affinity. With only four to seven points and no supplied replicate variance, the fits quantify the displayed functional data but cannot provide a robust confidence interval for binding affinity.

This is direct functional evidence because nifedipine changes the response of cells expressing the named channel in a concentration-dependent way. It is not direct proof of physical binding: no radioligand displacement, purified-channel interaction or ligand density was analyzed. The assays also use a recombinant ortholog; the deposited machine-readable files do not identify its species. These facts keep the result at **functional measurement of Cav1.2 inhibition**, rather than an atomic binding claim.

In the WT mesenteric-artery table, nifedipine changed normalized diameter after Ang-II from mean **0.448 to 0.122** in four paired arteries, a change of **-0.325 units** (paired p = 0.00037). This shows that the channel blocker has a large functional effect in an intact vascular preparation. With no parallel vehicle arm, fixed dose or matched concentration-response, it does not by itself isolate the fraction mediated by CACNA1C.

### State dependence: not measured here

Every nifedipine curve used above is a concentration series. The deposited table has no holding potential, prepulse voltage, pulse frequency, steady-state inactivation measurement, recovery protocol or within-cell resting-versus-inactivated comparison. The vascular table likewise has no voltage protocol. The hERG control has no CACNA1C state comparison. Therefore these data cannot distinguish resting block, inactivated-state preference, tonic block or use dependence, and they cannot quantify how quickly block accumulates or recovers.

The missing experiment is a matched patch-clamp comparison in the same Cav1.2 construct: validated resting and inactivated populations at different holding potentials or prepulses, the same free nifedipine concentrations with vehicle and washout, and repeated trains plus recovery. Raw current traces or peak/steady-state values for each cell/protocol would allow an independent model of state occupancy and use-dependent inhibition. A structure model or docking pose cannot substitute for those measurements.

### Tissue selectivity: subtype preference is supported; tissue selectivity is not

The paired recombinant curves show about an order-of-magnitude preference for Cav1.2 over Cav1.3 in the displayed protocol. GTEx establishes substantial arterial CACNA1C expression, and the mesenteric-artery experiment establishes a response in intact vascular tissue. These observations converge on vascular relevance and a molecular subtype preference.

They do not establish tissue-selective drug action in patients. Expression does not determine free tissue concentration, and receptor occupancy depends on membrane potential, co-subunits, calcium load and post-translational state. The NCGC hERG control adds only weak support: across the three nifedipine samples, concentration-response Spearman correlations were rho = 0.051 (p = 0.86), rho = 0.018 (p = 0.95), and rho = -0.64 (p = 0.12); tested maxima were 92.17, 46.08 and 46.08 µM. There was no consistent monotonic response, but this fluorescence assay is not a direct hERG-current measurement and cannot rule out cardiac effects.

The missing tissue-selectivity observation is a matched native-cell or tissue experiment using human vascular, cardiac and CNS cells, common free nifedipine exposure and direct measurement of CACNA1C current, with validated CACNA1C and Cav1.3 expression and tissue free-drug concentrations. Such data, rather than gene expression or docking, are needed to claim that nifedipine selects one tissue over another.

## Conclusion and evidence grades

| Claim | Evidence grade | What the data establish | Principal limitation |
|---|---|---|---|
| CACNA1C variation associates with SBP | **Association** | 30 genome-wide signals in the CACNA1C locus; lead p 9.58×10^-11 | Intronic locus, LD and possible pleiotropy |
| Aortic CACNA1C expression genetically predicts SBP | **Genetic prediction** | Positive one-SNP Wald ratio, ~+0.97 mmHg/SD; aortic locus signal favors CACNA1C over nearby transcripts | One instrument, derived SE, no full-summary colocalization or pleiotropy test |
| Cav1.2 regulation affects experimental blood pressure | **Perturbation with controls** | S1928A reduces Ang-II increments by ~17–21 mmHg with sham/WT controls | Mouse phosphosite knock-in; residual pressor response remains; no resistance measurement |
| CACNA1C is the only or main genetic cause of common hypertension | **Not supported** | Per-allele effect ~0.2 mmHg and many other contributors can coexist with a causal mediator | Would require comprehensive genetic architecture and human mediation experiments |
| Nifedipine inhibits recombinant Cav1.2 | **Direct functional measurement** | Concentration-dependent block with tens-of-nM fitted IC50 | Normalized points, ortholog species unstated, no binding assay or replicate variance |
| Nifedipine prefers Cav1.2 to Cav1.3 in this protocol | **Direct comparative functional measurement** | About 10–13-fold lower fitted IC50 for Cav1.2 | Protocol-specific; no state series |
| Nifedipine has state-dependent action | **Unresolved** | No resting/inactivated or use-dependence data in the analyzed primary tables | Needs matched voltage protocols and raw current measurements |
| Nifedipine acts selectively in vascular tissue | **Plausible association/context, not established as selectivity** | Arterial expression, artery response and weak hERG screen | No matched native-tissue current comparison or free tissue concentrations |
| Nifedipine binds the Cav1.2 pore | **Unresolved** | Functional response and subtype contrast support target engagement | No direct physical binding measurement |

Taken together, CACNA1C is well supported as a vascular blood-pressure modifier and physiological causal mediator in controlled model data. Nifedipine is directly active against the channel in functional data, with a subtype preference that persisted across curve parameterizations in the deposited series. The strongest limits are specific and addressable: a voltage-state experiment is absent, native human tissue selectivity is absent, the human blood-pressure claim lacks full-summary colocalization and a pleiotropy test, and peripheral resistance itself was not measured.

## Reproduction

The main scripts are `extract_bp_locus.py`, `analyze_human_genetics.py`, `analyze_aorta_locus_genes.py`, `analyze_mouse_perturbation.py`, `analyze_nifedipine_curves.py`, `analyze_nifedipine_artery.py` and `analyze_herg_control.py` in `/app/analysis`. Their tabular results and terminal summaries are in `/app/analysis/output`; the downloaded primary records used above are in `/app/analysis/raw`.
