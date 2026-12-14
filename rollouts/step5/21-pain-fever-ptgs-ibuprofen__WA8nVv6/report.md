# PTGS1/PTGS2 in acute pain and fever, and ibuprofen engagement

## Bottom line

| Link | Strongest evidence obtained | Strength | What is not established |
|---|---|---|---|
| Inducible COX-2/PTGS2 contribution to LPS fever | Mouse Ptgs1 coding-sequence knock-in at the Ptgs2 locus, vehicle/LPS controls, plus an independent hypothalamic expression dataset | **Controlled perturbation with independent convergence** | A direct prostaglandin-E2 (PGE2) → EP-receptor → hypothalamic defended-temperature/set-point mechanism was not measured |
| COX/prostaglandin contribution to acute-pain sensitization | Nav1.8-positive nociceptor input and translating-ribosome IP TPMs | **Association / mechanistic prediction only** | No nociceptor-specific COX perturbation, PGE2 measurement, sensitization electrophysiology, or acute-pain behavioral test was analyzed |
| Ibuprofen occupancy of COX-1 and COX-2 | Ibuprofen in experimental COX-1 and COX-2 crystal structures, with coordinate contacts and electron-density support | **Direct experimental measurement of binding/occupancy** | No human ibuprofen–COX co-complex and no affinity or kinetic constants |
| Ibuprofen functional inhibition of human COX readouts | Placebo-controlled postoperative whole-blood TxB2 and LPS-induced PGE2 measurements | **Controlled but aggregate/descriptive** | No individual observations, significance test, dose-response, or matched enzyme IC50 comparison |
| Ibuprofen isoform selectivity | None quantitative | **Unsupported** | Relative human COX-1/COX-2 potency, binding affinity, and clinically relevant selectivity remain unknown |

No docking was used. No curated mechanism/target/activity database, label, review, or article conclusion was used as evidence. Article text was consulted only for study design, assay methods, and archived column/group labels; every numerical result below was recomputed from archived raw or near-raw measurements.

## Data and processing

### Fever perturbation

- **Raw file:** `analysis/data/pone.0166153.s001.pzfx`, archived at BioStudies **S-EPMC5115700**.
- **Design:** wild-type and homozygous Ptgs1-under-Ptgs2-regulatory-elements mice (`Ptgs2tm2.1(Ptgs1)Fun`, called COX-1>COX-2), each given saline vehicle or LPS. This is an isoform knock-in, not a clean Ptgs2 deletion and not a hypothalamus- or brain-endothelial-specific manipulation.
- **Archived observations:** 241 temperature rows per animal; group sizes were **10 WT vehicle, 10 WT LPS, 4 mutant vehicle, 4 mutant LPS**. The small archived mutant groups are an important limitation.
- **Processing:** rows 0–13 defined the pre-injection baseline; transition/missing rows 14–16 were excluded; rows 17–240 were averaged per animal after subtracting that animal's baseline. One non-transition missing value (mutant vehicle, animal 4, observation 182) was linearly interpolated. Repeated readings were therefore not treated as independent animals.
- **Statistics:** animal-level exact two-sided Mann–Whitney tests were primary; Welch t tests were a parametric sensitivity analysis. Holm adjustment covered the three primary LPS-effect/DID comparisons. A 100,000-replicate percentile bootstrap (seed 20261210) resampled animals within groups for the difference-in-differences (DID).
- **Time limitation:** no sampling interval or absolute time axis is deposited, so the post-baseline average is observation-weighted rather than time-weighted.

### Hypothalamic expression

- **Dataset:** ArrayExpress/E-GEOD **E-GEOD-34673**, 22 author-normalized RMA sample matrices from mouse hypothalamus: WT saline n=4, WT LPS n=7, IL-6-knockout saline n=4, IL-6-knockout LPS n=7.
- **Processing:** probesets were mapped with Bioconductor `mogene10sttranscriptcluster.db` and `org.Mm.eg.db`; multiple probes for a gene were collapsed by median. Selected-gene LPS-minus-saline differences were tested by Welch t tests and Benjamini–Hochberg adjustment.
- **Scale:** these RMA values are centered/nonstandard, so results are reported as **RMA-unit differences**, not fold changes. Each selected PTGS gene mapped to one transcript cluster: Ptgs1 10471721/Entrez 19224, Ptgs2 10350516/19225, Ptges 10481518/64292, and Ptger3 10497079/19218.

### Acute-pain nociceptor expression/translation

- **Raw file:** `analysis/data/NIHMS1634961-supplement-2.xlsx`, BioStudies **S-EPMC8019688** / ENA project PRJNA655205. Sheets `Suppl table S1A` and `S2A` contain gene TPMs for bulk DRG INPUT and Nav1.8 translating-ribosome IP from four female and four male pooled biological replicates.
- **Processing:** duplicate gene symbols were averaged. Translation efficiency was `log2((IP + 0.1)/(INPUT + 0.1))`; sex comparisons used Welch tests with BH correction across selected genes. Each replicate is a pool, not an individual mouse.
- **QC:** INPUT/IP Spearman correlations across 15,022 common genes were **0.885752–0.951692** across the eight samples, supporting broad agreement between the two measurements.

### Ibuprofen–cyclooxygenase structures

- **Structures:** RCSB PDB **1EQG** (ovine COX-1, 2.61 Å), **4PH9** (murine COX-2, 1.81 Å), **4RS0** (murine H90W COX-2, 2.807 Å), and **8ET0** (murine COX-2 with alpaca nanobody F9, 2.15 Å). Raw mmCIF coordinate files were analyzed directly with Gemmi.
- **Analysis:** all protein–ligand contacts within 4.5 Å were enumerated; key Arg/Tyr distances were measured to the ibuprofen carboxylate oxygens. CCP4 experimental maps for 1EQG and 4PH9 were sampled at ligand and local protein atoms. These map values have arbitrary units and were used only to check whether ligand placement was density-supported, not as affinity or sigma estimates.
- **Sequence control:** human PTGS1/PTGS2 sequences came from UniProt **P23219/P35354** and were globally aligned to the PDB entities. Ovine 1EQG is **92.5862%** identical to human PTGS1 over the aligned ovine sequence; murine 4PH9 is **88.0218%** identical to human PTGS2. Human PTGS1 versus PTGS2 identity is **62.6043%**. The 4RS0 H90W mutation and 8ET0 nanobody are additional reasons not to treat every structure as an identical wild-type system.

### Human functional COX readouts

- **Raw/near-raw file:** `analysis/data/CPT-106-632-s008.pdf`, Supplementary Table S1, BioStudies **S-EPMC6753944**. This is a randomized third-molar-extraction study with ibuprofen and matching placebo.
- **Assays:** serum TxB2 after whole-blood clotting was used as the COX-1-dominated functional readout. Plasma PGE2 after LPS stimulation of aspirin-pretreated whole blood was used as the COX-2 readout.
- **Processing:** the table supplies group medians and quartiles, not individual observations. The medians were transcribed and percent changes and placebo ratio-of-ratios were recomputed. No inferential p value or selectivity IC50 can be validly calculated from these aggregates. Partial/complete responder strata are post-treatment response groups, not randomized treatment arms, and TxB2/PGE2 are functional whole-blood proxies rather than isoform-pure enzyme measurements.

## Disease–target link 1: fever

### Evidence for

WT LPS raised mean post-baseline body temperature by **+0.743128 °C**, versus **−0.125838 °C** after WT saline. The WT LPS effect was therefore **+0.868966 °C** (exact Mann–Whitney **p=0.006841**, Holm **p=0.020524**). Baseline WT temperatures did not differ between LPS and saline groups (**p=0.795936**).

In the Ptgs1-at-Ptgs2 mutant, LPS and vehicle effects were nearly identical: **+0.217820 °C** versus **+0.208932 °C**, an effect of **+0.008888 °C** (exact **p=0.885714**). Baseline mutant temperatures also did not differ (**p=0.685714**). The DID was **+0.860078 °C**, with bootstrap 95% CI **0.260850 to 1.450821 °C**. The exact DID Mann–Whitney test gave **p=0.035964**, but Holm-adjusted **p=0.071928** across the three primary comparisons.

An independent dataset supplies tissue-level convergence. Hypothalamic Ptgs2 mRNA increased after LPS in WT mice by **+1.551762 RMA units** (Welch **p=0.000046**, BH **q=0.000824**) and in IL-6-knockout mice by **+1.349055 RMA units** (**p=0.000215**, **q=0.003872**). Ptgs1 did not significantly increase (WT **−0.090347**, **p=0.138762**; knockout **−0.035210**, **p=0.356520**). Ptges also increased in WT hypothalamus (**+0.358501**, **p=0.008657**, **q=0.031164**), consistent with inducible prostaglandin-synthesis capacity, but this remains expression evidence.

### Evidence against and limitations

- Both LPS groups showed an early temperature rise; the WT-versus-mutant early handling-response comparison was not significant (**p=0.303696**). The post-baseline average should not be mistaken for a direct set-point measurement.
- The mutant group has only four archived animals per condition, and the genotype manipulates COX-isoform coding identity under the Ptgs2 locus rather than selectively removing COX catalysis in a defined cell type.
- The DID does not remain below 0.05 after Holm correction, despite the bootstrap interval excluding zero. This inconsistency, small mutant n, and arbitrary observation-weighted window limit the strength of the quantitative causal estimate.
- No PGE2 concentration, COX enzymatic activity, EP3 engagement, or defended hypothalamic temperature was measured in these files. Hypothalamic Ptgs2 induction is therefore convergent association, not proof that PGE2 caused the temperature change.

### Fever conclusion

**Strength: controlled perturbation with independent convergence, but incomplete mechanism.** The raw data support a substantial contribution of inducible Ptgs2/COX-2 identity to the LPS febrile response in this mouse model. They do not directly establish the full chain from COX-derived PGE2 to EP-receptor signaling to a hypothalamic set-point shift. The missing decisive observation is a time-resolved hypothalamic PGE2/COX-activity signal that is necessary and sufficient for the defended-temperature change. That would require, at minimum, simultaneous preoptic PGE2 and temperature/set-point measurements plus cell-type-restricted COX-2 deletion or inhibition and EP-pathway perturbation/rescue with appropriate vehicle and LPS controls.

## Disease–target link 2: acute pain and nociceptor sensitization

### Evidence for

The nociceptor translatome contains the machinery needed for prostaglandin production and signaling. Mean INPUT TPMs (female/male) were **19.7838/15.9043 for Ptgs1**, **1.3608/1.3225 for Ptgs2**, and **12.4297/13.1453 for Ptges**. Nav1.8 IP TPMs were **2.6329/0.7646**, **0.0730/0.0405**, and **1.9252/1.4334**, respectively. Thus COX-1 is much more abundantly translated than COX-2 at baseline, while the downstream synthase Ptges is clearly present.

Prostaglandin-receptor and signaling components are also translated: Ptger3 IP TPMs were **145.2154/134.9534**, Ptger1 **18.3596/17.7707**, adenylyl-cyclase gene Adcy5 **82.5374/77.5202**, and Prkaca **257.2627/262.4606** (female/male). No selected translation-efficiency sex difference survived BH correction; the smallest selected q value was **0.599635** for Ptgis.

### Evidence against and limitations

- These are baseline expression/translation measurements, not an acute injury, inflammation, PGE2, or sensitization experiment.
- Low basal nociceptor Ptgs2 does not exclude injury-induced COX-2, but no such induction is shown here.
- There is no nociceptor-specific Ptgs1/Ptgs2 deletion or rescue, no COX-activity measurement, no PGE2 assay, no electrophysiological excitability/sensitization measurement, and no acute-pain behavioral endpoint in the analyzed data.
- INPUT/IP enrichment and translation efficiency are molecular associations; they cannot establish that prostaglandins cause mechanical/thermal hyperalgesia or nociceptor sensitization.

### Acute-pain conclusion

**Strength: association / mechanistic prediction only; the causal disease–target link remains weak.** The data make COX/prostaglandin signaling in nociceptors biologically plausible, with stronger baseline support for COX-1 than COX-2. The missing decisive observation is whether selectively reducing COX activity in nociceptors prevents injury-induced sensitization while preserving baseline sensation. Establishing that requires time-resolved injured-tissue/DRG PGE2, inducible nociceptor-specific Ptgs1/Ptgs2 perturbation and rescue, and matched electrophysiological plus behavioral sensitization readouts.

## Target–drug link 3: ibuprofen engagement and isoform selectivity

### Direct binding/occupancy evidence

Ibuprofen is modeled with **15 heavy atoms** in each COX structure. In ovine COX-1 1EQG, the carboxylate is within **2.70–2.83 Å** of Arg120 nitrogen atoms and **2.65–2.78 Å** of Tyr355 hydroxyl oxygen across the two chains. In murine COX-2 4PH9, the corresponding Arg121 distances are **2.71–2.97 Å** and Tyr356 distances are **2.42–2.44 Å**. Similar Arg/Tyr contacts occur in 4RS0 and 8ET0 (Arg120 **2.78 Å** / Tyr355 **2.72 Å**, and Arg120 **2.46–2.69 Å** / Tyr355 **2.44–2.56 Å**, respectively).

The experimental maps support the ligand placements: mean ligand map values were **0.448–0.464** in 1EQG versus **0.520–0.544** for local pocket protein, and **0.670–0.772** in 4PH9 versus **0.790–0.882** for local pocket protein. These are arbitrary map units, not affinities. The coordinate contacts plus density-supported occupancy are **direct experimental evidence that ibuprofen can occupy both COX-1 and COX-2 active sites**. They are not docking predictions.

### Human functional evidence

The placebo-controlled postoperative table provides a separate functional line of evidence. In partial responders, serum TxB2 changed from **146.4 to 1.7 ng/mL** at post-surgery 1 (**−98.84%**) and **17.6 ng/mL** at post-surgery 2 (**−87.98%**); in complete responders it changed from **160.7 to 7.4** (**−95.40%**) and **10.9 ng/mL** (**−93.22%**). Placebo TxB2 changed from **166.9 to 128.4 to 167.1 ng/mL**. Placebo ratio-of-ratios therefore indicated **98.49%/94.01%** additional TxB2 suppression at post-surgery 1 in partial/complete responders and **87.99%/93.23%** at post-surgery 2.

The COX-2 readout was more variable. Partial-responder PGE2 changed from **15.8 to 3.1 to 2.1 ng/mL** (**−80.38%**, **−86.71%**); complete-responder PGE2 changed from **18.3 to 4.1 to 12.4 ng/mL** (**−77.60%**, **−32.24%**). Placebo PGE2 changed from **23.9 to 8.3 to 4.1 ng/mL**. Relative to the concurrent placebo change, additional PGE2 suppression was **43.50%/35.49%** at post-surgery 1 and **22.52%/−294.99%** at post-surgery 2 for partial/complete responders. The negative post-surgery-2 value is a ratio of 3.95, meaning no additional suppression relative to placebo at that aggregate time point, not “negative enzyme inhibition.”

### Selectivity: evidence for, against, and missing measurement

**For possible selectivity:** the structures show the same key anchoring interactions in both isoforms, so the simple presence of contacts cannot distinguish potency; neither can sequence identity. The human PGE2 readout is more variable than the TxB2 readout, but that is a time/response pattern, not a potency ratio.

**Against assuming selectivity:** ibuprofen is density-supported in both COX active sites, and both human functional readouts move after treatment. The data are compatible with dual COX engagement. They do not prove equal affinity or a precise nonselective potency ratio either.

**Conclusion:** direct binding/occupancy of both isoforms is established at the level of nonhuman experimental structures, and human ex vivo functional data descriptively support engagement of both COX readouts. **Quantitative isoform selectivity is unsupported.** The missing observation is a matched human COX-1 versus COX-2 concentration-response experiment under identical conditions, with replicated IC50 values and, ideally, binding Kd/kinetic measurements and clinically relevant unbound-drug exposures. Crystal distances, electron density, sequence identity, and group medians cannot substitute for that measurement.

## Reproducibility

All code is in `analysis/code/`; derived tables are in `analysis/outputs/`; the fever trajectory figure is `analysis/figures/fever_trajectories.png`.

```sh
cd /app/analysis
python code/09_analyze_fever.py
python code/10_analyze_nociceptor_tpm.py
python code/11_analyze_ibuprofen_structures.py
python code/12_analyze_hypothalamus_rma.py
python code/13_analyze_human_cox_aggregates.py
```

Key traceability files are `fever_group_summaries.csv`, `fever_statistical_tests.csv`, `fever_did_bootstrap.csv`, `hypothalamus_selected_gene_statistics.csv`, `nociceptor_selected_gene_statistics.csv`, `nociceptor_input_ip_qc.csv`, `ibuprofen_structure_key_distances.csv`, `ibuprofen_structure_ligand_density.csv`, `cyclooxygenase_sequence_comparisons.csv`, `human_ibuprofen_cox_aggregate_medians.csv`, and `human_ibuprofen_cox_ratio_of_ratios.csv`.
