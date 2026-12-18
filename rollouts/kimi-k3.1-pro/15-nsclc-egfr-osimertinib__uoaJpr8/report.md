# EGFR-mutant lung cancer dependency and osimertinib engagement
## A rebuild from deposited data, with explicit limits

Date of analysis: 2026-12-16 (UTC)
## Executive conclusion
The evidence supports three different conclusions, not one uniformly strong “causal chain”:
| Link | Conclusion from this analysis | Evidence grade |
|---|---|---|
| Activating EGFR alteration -> requirement for EGFR in lung adenocarcinoma | **Dependency is enriched, but absent in some activation-positive models and also occurs in a few noncanonical models.** The strict-lung-adenocarcinoma comparison is small and its conventional 95% interval crosses zero. | **Controlled genetic perturbation with cross-source convergence; moderate disease-target support.** Not proof that introducing either mutation is sufficient to create addiction, nor proof of universal EGFR-only dependence. |
| Osimertinib -> EGFR protein | **Direct engagement is established.** Native crystallographic coordinates contain osimertinib at the EGFR kinase site; L858R and wild-type constructs have an explicitly annotated sulfur-carbon covalent bond from Cys797 to the drug. | **Strong direct physical measurement, with independent mutant and WT coordinate observations.** |
| Osimertinib -> activating-mutant over WT/noncanonical cellular response | **Strong enrichment in cell response is independently reproduced.** This is functional selectivity at the cellular level, not an absolute mutant/WT biochemical affinity ratio. Paired purified-protein potency measurements were not obtained. | **Strong controlled chemical perturbation and independent convergence; selectivity remains prediction/bounded evidence at the biochemical-affinity level.** |
In particular, **binding is not synonymous with mutant-selective binding**. The WT structure is affirmative evidence against absolute WT exclusion. Likewise, viability results support a drug perturbation having cellular consequences but are not direct affinity measurements.
![Individual model responses and coordinate measurements](evidence_overview.png)
Figure source: `analysis/finalize_controls.py`; numerical inputs are the outputs cited below.
## Scope and definitions
I used deposited data, chemical/structural coordinates, and processing documentation to derive conclusions. I did not use a review, target-mechanism database, activity table, or literature conclusion to label a relationship. Plain labels in downloaded files were identifiers only; chemistry was checked by InChIKey and molecular formula. For genetic calls, **noncanonical** means no annotated canonical activating call in the available somatic WES/WGS calls. It does **not** guarantee germline-like or completely WT EGFR, because the tested panel can be incomplete and these tumours carry other alterations.
Two often-interchanged questions were kept separate:
- *Does current disease dependence differ between models?* Measured with CRISPR-derived loss-of-fitness perturbation.
- *Does an activating alteration itself cause that dependence?* Not directly tested by observational genotype comparisons; clonal oncogene introduction and rescue are proper sufficiency tests.
## Inputs and processing
- **DepMap 24Q2 (Figshare article 25880521):** `CRISPRGeneEffect.csv` (419,330,454 bytes), somatic MAF by profile, profile-model linkage, and model metadata. File IDs and hashes: `46489063`, `46500373`, `46500358`, `46489732`; see `analysis/raw/depmap_manifest.json`.
- The local data README defines gene effects as **post-Chronos; copy-number-corrected, scaled and screen-quality-corrected**. This is an analysed readout of guide-screen data, not a claim that I re-fitted library counts for this group comparison.
- **GDSC:** drug-1919 records from the original `GDSC2_fitted_dose_response_27Oct23.xlsx`; raw fluorescence from `GDSC2_public_raw_data_27Oct23.zip`. Drug IDs were matched by the download's exact InChIKey, not by its target field. Sanger-model mutations/model metadata were matched by ID. URLs, byte counts and hashes are in `analysis/raw/additional_manifest.json`.
- **PRISM 20Q2 (Figshare article 20564034):** secondary MFI matrix (`36794562`), replicate-treatment metadata (`36794622`), cell-info (`36794589`), readme (`36794613`). I selected `MTS010`, exact batch `BRD-K42805893-001-04-9`, and its three `PR500_120H` detection plates; eight doses and three drug wells per line/dose.
- **Sanger Project Score combined fitness:** gene-by-screen fold changes with per-screen `source`/`qc_pass`, restricted as specified below. Alternative-pipeline corroboration; not a de novo count model.
- **Coordinates and chemistry:** native mmCIF for `4ZAU`, `6JWL`, `6JXT`, `6LUD`, `6Z4B` from RCSB (`https://files.rcsb.org/download/<ID>.cif`) and chemical-component `YY3`. PubChem CID 71496458 supplied the SDF/JSON for chemical identity. No affinity was read from these archives.
Genotypes came from EGFR protein-level calls. `exon19` required an in-frame deletion beginning at codons 744-761; `L858R` required precisely p.L858R. Calls were audited against alleles (`analysis/genotypes.py`, `analysis/stable_final.py`). Models with noncanonical EGFR calls but no canonical activation were excluded where stated. Derivatives, including `HCC827-GR5`, were not allowed to act as independent parental biological replicates. No matched-germline subtraction certified all controls as WT.
I compared the **mean of each genotype group**, used one-sided Mann-Whitney tests in the pre-specified direction (greater depletion or lower IC50), and resampled mean differences (20,000 bootstrap replicates, seed 20261216; 10,000 for CRISPR; strict-LUAD analysis in `analysis/finalize_controls.py`). Individual wells are not independent biological repeats. P values are exploratory in this small, targeted group comparison and do not remove genotype confounding or prove allele-specific causality. L858R-only p values are sample-size-limited, not robust allele-level population estimates.
## 1 Disease-target: EGFR dependency in activation-positive LUAD
### Measure and controls
The dependent variable is EGFR loss-of-fitness as summarised by DepMap gene effects. More negative means more depletion, using the supplied common-essential/nonessential scaling (approximately -1/0 medians) as a reference. `RPL7` was a tempting-essential positive control readout. Other driver effects, e.g. KRAS, indicate that these are genetically complex tumour models but cannot replace canonical genetic rescue.
The primary comparison is **DepMap `Lung Adenocarcinoma`**, primary/parent models, not unrestricted “lung cancer”: 45 eligible models, of which three had canonical EGFR activation and a CRISPR measurement. Forty-two controls lacked canonical and noncanonical-other EGFR calls.
| Model | Available canonical call(s) | EGFR Chronos gene effect |
|---|---|---:|
| HCC-827 | p.E746_A750del | -0.168927 |
| PC-14 | p.E746_A750del | -1.431569 |
| NCI-H1975 | p.L858R, p.T790M | -2.947589 |
All three carriers gave mean **-1.516028**, versus **-0.317338** for 42 controls. Difference: **-1.198690 Chronos units**. One-sided Mann-Whitney p=**0.073362**; Welch p=**0.273933**; empirical 95% mean-difference interval **[-2.607, +0.115]**. The all-NSCLC comparison (five carriers, 84 controls) gives difference **-0.953675**, p=**0.017500**, bootstrap interval **[-1.828, -0.130]**, but includes different histologies and cannot silently replace the main LUAD result.
Allele-specific results are **limited**:
- Exon-19 deletion, two LUAD models: difference **-0.482910**, p=**0.270613**, interval **[-1.172, +0.210]**.
- L858R, one LUAD model: difference **-2.630251**, p=**0.023256**, exactly 1/(42+1), the smallest attainable two-group Mann-Whitney p at these group sizes. One L858R/T790M co-altered model cannot support a general statement about isolated L858R; its drug-response group cannot repair the genetic-screen sample size.
`PC9` and `HCC4006` had qualifying exon-19 calls but no eligible integrated gene-effect entry; they cannot be counted as either nondependent or dependent. Non-primary/derivative screens were not mixed into this genotype test.
### Independent convergence
The separate Sanger-derived processed fitness estimate provides a small second comparison, restricting `source == Sanger`, `qc_pass == TRUE`, tissue Lung, and parental lines. Two strict LUAD carriers were PC-14, **-2.70793**, and NCI-H1975, **-3.01775**, versus 17 noncanonical/other-EGFR-excluded LUAD controls with mean **-0.362156**. Difference **-2.500684**; one-sided Mann-Whitney p=**0.048258**. Non-LUAD controls were not used to inflate this comparison.
In `A549`, EGFR effect **-0.03761** co-occurs with KRAS **-1.67896** and RPL3 **-3.48932**, an example of gene-selective rather than generic depletion. Canonical Sanger models also have RPL3 and low-variation genes (`A1BG`, `A1CF`, `A2M`) in the exact table below. This is source convergence, **not three independent clonal repeats**: PC-14 and NCI-H1975 appear in the other analyses too. Neither matrix is a bespoke isogenic experiment, so this is controlled genetic perturbation plus convergence, not causally proven addiction.
### Evidence against a universal link
- **HCC-827 is activation-positive yet barely EGFR-depleted in DepMap (-0.168927)** despite RPL7 **-1.365226**. PC14 and H1975 have strong depletion alongside effective RPL7 scores.
- **NCI-H1650** has p.E746_A750del but DepMap EGFR effect **-0.259778** and Sanger fitness **+0.33137**. Its subtype differs (broader DepMap NSCLC and CMP bronchiolo-alveolar carcinoma). Excluding it from strict LUAD avoids inconsistent labels but does not erase biological resistance.
- **LOU-NH91**, lung squamous, has a qualifying deletion by start position but additional p.A755D; EGFR effects are DepMap **-1.527511**, Sanger **-1.49003**. This is not a pure canonical exon-19-deletion example.
- Among 42 noncanonical LUAD controls, **NCI-H1666 has EGFR -1.600513**; one of 42 is below -1 and eight of 42 below -0.5. Sanger NCI-H1568 has **-3.65163**. This rules out “only activated EGFR can be required” in this sample.
Some discrepancies may reflect co-mutations, amplification, lineage, assay sensitivity, or clone drift; they cannot be assumed away. The data do not establish that WT EGFR can never support tumour growth. They show less consistent dependency, not impossibility.
**Disease-target judgement:** current evidence supports association between canonical activating alterations and greater EGFR requirement in cellular loss-of-fitness experiments, with exceptions and processed-screen convergence. It does not establish that deletion/L858R *creates* dependence in every LUAD. It also does not directly address whether these mutations initiate human lung tumours, which I do not claim.
## 2 Target-drug: direct engagement
### Chemical identity
PubChem CID 71496458 SDF generated InChIKey **DUYJMQONPNNFPI-UHFFFAOYSA-N** and formula **C28H33N7O2**. RCSB `YY3` has exactly that InChIKey. GDSC ID 1919, and PRISM batch **BRD-K42805893-001-04-9** from its SMILES, independently generate the same key. Structural and chemical-screen observations are therefore the same molecular identity, rather than matching by name or a curated target field.
### Coordinate evidence
`analysis/structure_analysis.py` parsed each mmCIF with Biopython and measured coordinates in the deposited model. It also read explicit `_struct_conn` covalent records. Terminal and sequence differences were checked rather than accepting only the file title.
| PDB / chain | Protein context from deposited sequence-difference records | Ligand | Resolution | Cys797-SG to relevant drug atom | Explicit Cys797-SG--drug bond? |
|---|---|---|---:|---:|---|
| 6JWL/A | L858R construct | YY3 | 2.551 A | C9 1.801383 A | Yes, Cys797-SG--C9, annotated 1.801 A |
| 6JXT/A | WT hotspot position, crystallisation E865A/E866A/K867A | YY3 | 2.307 A | C9 1.800590 A | Yes, Cys797-SG--C9, annotated 1.801 A |
| 4ZAU/A | WT hotspot position; Cys797 modelled | YY3 | 2.800 A | C9 3.350198 A | No covalent record detected |
| 6LUD/A | L858R/T790M/C797S | YY3 | 2.050 A | Serine has no SG; C9 to Ser797-OG 4.164259 A | No; reversible/unbonded model of bound drug |
The neighboring acrylamide-contact distances are 4.390898 A in 4ZAU versus 2.726072 A in 6JWL and 2.744424 A in 6JXT. These are coordinate measurements, not docking. The `6Z4B` related analog (Q6K rather than YY3) has analogous records but **is not osimertinib** and is not the main engagement proof.
The C797S observation is chemically useful: ligand can remain in the kinase pocket without the cysteine adduct. It is **not** a C797S assay showing loss of binding or cellular activity, nor an unbound negative control. WT crystallographic constructs have caveats; the E865A/E866A/K867A changes are documented, and no structure is a whole-cell measurement.
**Target-engagement judgement:** this is **direct measurement**, with independent osimertinib-EGFR coordinate observations and explicit Cys797-to-drug covalent adducts in mutant and WT backgrounds. It is decisive for physical engagement in purified crystallographic constructs; it does not estimate occupancy in human tumours.
## 3 Target-drug: cellular response and selectivity
### GDSC dose-response fits checked against raw wells
The 957 GDSC drug-1919 cell lines were left-joined to mutation definitions before selecting the download's NSCLC label. Of those 88 lines, six carried canonical activation. No canonical carrier was mislabelled as other-EGFR-only; controls excluded other EGFR calls. All six canonical carriers are retained, including the least-sensitive model, rather than selecting only clear responders.
For six carriers versus 82 noncanonical controls:
- mean ln(IC50) **-2.481205** versus **+1.997216**;
- difference **-4.478421**, geometric-mean IC50 ratio **exp(delta) = 0.0113513**, about **88.1-fold lower** in carriers;
- Mann-Whitney-less p **2.30657e-7** and bootstrap 95% interval for delta **[-5.388875, -3.227010]**.
Exon-19-only four carriers had delta **-4.270154**, ratio **0.0139796**, p **4.42654e-5**. L858R-only two carriers had delta **-4.894955**, ratio **0.00748425**, p **0.000286862**; n=4 and n=2 constrain those estimates. Five strict LUAD carriers versus 48 controls give delta **-5.080722**, p **3.48470e-7**, bootstrap 95% delta interval **[-5.566369, -4.582029]**.
| Model | Canonical call | ln(IC50, uM) | exp(ln(IC50)) in uM | Model AUC |
|---|---|---:|---:|---:|
| NCI-H1650 | p.E746_A750delELREA | +0.407872 | 1.503615 | 0.844857 |
| PC-14 | p.E746_A750delELREA | -3.304365 | 0.036723 | 0.518041 |
| NCI-H1975 | p.L858R, p.T790M | -3.272124 | 0.037926 | 0.521202 |
| HCC-827 | p.E746_A750delELREA plus p.E746K | -3.590724 | 0.027578 | 0.485425 |
| PC-3 [JPC-3] | p.L747_E749delLRE plus p.A750P | -2.604536 | 0.073937 | 0.591882 |
| H3255 | p.L858R | -2.523354 | 0.080190 | 0.594091 |
Exon-19 H1650 is a counterexample to uniform exquisite sensitivity. Raw locus VAFs include PC14 0.7317, H1975 L858R 0.7432, HCC827 0.9013, H1650 0.5593. These confirm genotype records but are not a copy-number or clonality model. H1975's T790M, HCC827's E746K and PC-3's A750P additional calls preclude treating these as isolated exon-19-deletion or isolated-L858R experiments. Their inclusion under the prespecified canonical-event rule stays unchanged, but limits allelic interpretation.
For raw-well confirmation, every selected drug plate used `NC-0` wells with the same barcode as matched vehicle controls; the program used exactly **six wells per plate**. Intensity / same-plate median vehicle at nominal 0.1 uM:
| Model | Comparison | Median normalized raw intensity | Drug wells |
|---|---|---:|---:|
| PC-14 | canonical exon-19 del | 0.401836 | 34 |
| HCC-827 | canonical exon-19 del | 0.390656 | 2 |
| NCI-H1975 | L858R/T790M | 0.410262 | 1 |
| A549 | noncanonical EGFR control | 0.861239 | 17 |
| NCI-H1650 | canonical exon-19 del, partial sensitivity | 0.786549 | 1 |
The differing numbers of drug wells are why wells cannot stand in for biological n. Exact lines/screens are in `analysis/results/GDSC2_raw_plate_normalized.tsv`. These raw-scale examples confirm response direction; morphology/readout intensity is not a purified-EGFR affinity.
### Independent PRISM viability response
I plate-normalised MFI directly: log2((drug+1)/(same-line, same-detection-plate median vehicle+1)). All **477 lines x 8 doses x 3 replicates** in the selected PR500 series were validated (**3,816 line-dose summaries**, all with three replicates). Comparisons use independent cell lines, not technical wells as n. At 0.625 uM, four strict LUAD canonical carriers versus 38 noncanonical controls have mean response **-2.465926 vs -0.051961 log2FC**, one-sided p **6.25391e-5**.
| Model | Canonical call | log2 viability at 0.625 uM | Replicate SD | n wells |
|---|---|---:|---:|---:|
| HCC-827 | p.E746_A750del | -4.574819 | 0.295435 | 3 |
| PC-14 | p.E746_A750del | -0.856675 | 0.389141 | 3 |
| HCC4006 | p.L747_E749del plus p.A750P | -3.440876 | 0.133447 | 3 |
| NCI-H1975 | p.L858R plus p.T790M | -0.991333 | 0.244243 | 3 |
At 2.5 uM group means are **-2.262277 vs -0.174797**, p **0.004601**. NCI-H1650 (excluded by final strict model classification, while PRISM's tertiary metadata says lung_adenocarcinoma) has **-0.481856** at 0.625 uM. HCC4006 has extra A750P beside its deletion, so is not a perfectly isolated exon-19-deletion example.
The two systems converge despite different readouts and plate designs. Even within canonical carriers there is nonuniform response; individual models must accompany the group means and p values, as above.
### What kind of selectivity is supported?
These genotype comparisons are **functional cellular selectivity**: canonical-activating-EGFR-positive cells are preferentially killed or left less viable under drug. They satisfy chemical perturbation-plus-control and cross-dataset convergence criteria. They do not measure biochemical Kd/Ki/effective intracellular concentrations and are not isogenic. EGFR abundance/amplification, ATP competition, transport/metabolism, irreversibility, lineage, off-target exposure, and other tumour mutations remain possible modifiers.
Critically, **WT binding is directly observed in 6JXT**. Mutant-only binding, no WT effects, or a mutant/WT Kd ratio from cellular IC50 are unwarranted. Comparative binding selectivity remains an experiment, not an inference forced from the group mean.
## Missing observations and what would close them
1. **Mutation-sufficiency and specificity in disease:** introduce isolated L858R or canonical exon-19 deletion into an EGFR-naive lung epithelial background; measure phospho-EGFR and clonogenic growth with untreated/empty-vector controls; then knock out or inhibit EGFR. Rescue with resistant WT EGFR, kinase-dead EGFR, and WT-revertant lines separates pathway requirement from transfection/CRISPR effects. Include exposure-matched lineage controls. Cross-line gene-effect matrices do not provide this.
2. **Canonical exceptions:** copy-number/expression, broader genetics and proliferation/cell-state covariates could explain residual EGFR effects, but would not by themselves prove molecular sufficiency. A full residual copy-number adjustment was not claimed here. Copy-number correction in the supplied gene-effect pipeline is not the same as an amplification-specific sensitivity analysis, and neither substitutes for rescue.
3. **Direct comparative binding:** paired independent biochemical measurements on identically prepared purified WT, isolated L858R and one canonical exon-19 deletion, with matched construct/ATP conditions and time-resolved reversible/covalent controls. Measure kinetic irreversible inhibition (kobs/Ki or kinact/KI) together with direct occupancy or binding; a single end-point IC50 at arbitrary ATP is not a binding constant. Include C797S as covalent-mechanism control and untagged/mock protein controls. That missing measurement is needed for absolute mutant-vs-WT biochemical selectivity.
4. **In-cell direct target engagement:** quantify EGFR occupancy/phosphorylation and rescue at drug doses with matched WT and activation-positive isogenic cells. Crystal structures do not establish tumour exposure or occupancy.
5. **More independent models:** the strict DepMap test has n=3 carriers (deletion n=2, isolated L858R n=0). Enlarged isogenic panels or independent loss-of-function screens are needed for allele-specific population estimates.
## Reproducibility and interpretation audit
| Result / field | Code or raw-derived output |
|---|---|
| Identity and coordinate bonds | `analysis/structure_analysis.py`; `analysis/results/native_egfr_osimertinib.csv`; `analysis/results/native_covalent_bonds.json`; `analysis/results/native_structure_variants.json`; `analysis/results/drug_identity.json` |
| Somatic genotype matching | `analysis/genotypes.py`; `analysis/results/depmap_egfr_genotypes.tsv` |
| DepMap group comparisons | `analysis/analyze_dependency_gdsc.py`; `analysis/results/CRISPR_comparisons.tsv`; `analysis/results/CRISPR_lung_model_level.tsv` |
| Drug fits, raw controls and PRISM normalisation | `analysis/stable_final.py`; `analysis/results/stable_final_stdout.txt`; `analysis/results/validated_drug_statistics.json`; `analysis/prism_analysis.py`; `analysis/gdsc_raw_controls.py`; `analysis/results/GDSC2_raw_plate_normalized.tsv`; `analysis/results/PRISM_validated_line_doses.tsv` |
| Alternative Sanger processing and subtype/specificity checks | `analysis/extra_controls.py`; `analysis/results/Sanger_only_lung_fitness_controls.tsv`; `analysis/finalize_controls.py`; `analysis/results/final_controls.txt`; `analysis/results/strict_luad_test.json` |
Principal outputs retain source IDs in TSV/JSON/CSV. Source downloads and metadata are retained. Exploratory intermediates were not used to resolve conflicting conclusions; use the listed validated scripts/tables, not obsolete comparison files.
## Final assessment
The chain is **strong for direct EGFR engagement**, and **quantitatively supported but heterogeneous for cell dependency and disease-relevant drug response**. Dependency is neither universal nor exclusive to canonical EGFR activation in the public cell-line sample. Osimertinib directly binds L858R-carrying and WT constructs; independent GDSC and PRISM perturbation-with-controls assays show strongly preferential responses in activating-EGFR-positive lines. This supports **functional mutant-versus-noncanonical cellular selectivity**, not a directly measured WT/mutant biochemical affinity ratio. The data as analysed cannot prove mutation-introduction sufficiency, universal genotype determinism, or absolute molecular binding selectivity; none has been promoted to causal/direct by an incompatible measurement.
