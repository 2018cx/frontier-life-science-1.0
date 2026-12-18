# PTGS1/PTGS2 in acute pain and fever and direct engagement by ibuprofen

## Bottom line

| Link | Verdict | Highest strength reached with data analysed here |
|---|---|---|
| PTGS/prostaglandin production → nociceptor sensitisation in acute pain | **Plausible and supported at peripheral induction, but not established at the nociceptor endpoint.** Inflammation induces *Ptgs2* in a peripheral immune-cell model, with untreated/time controls; PTGS1 is not similarly induced. Direct PGE2 exposure in embryonic DRG is not equivalent to sensitisation. | **Perturbation with controls, supporting association.** No whole-cell electrophysiology or behavioral analgesic rescue with matched vehicle was available in the datasets analysed. |
| PTGS/prostaglandin production → elevated hypothalamic defended set-point in fever | **Supported upstream, not established for set-point change.** Systemic LPS substantially induces *Ptgs2* in hypothalamus in multiple animals, including IL-6-null animals; *Ptgs1* does not track this response. | **Perturbation with controls / independent inflammatory convergence at RNA level.** There is no PTGS-specific perturbation, direct PGE2 measurement, or measurement of defended temperature set-point. |
| Ibuprofen → direct binding to PTGS1 and PTGS2 isoforms tested, with functional inhibition | **Yes.** Two experimental non-human complexes place ibuprofen in the conserved site; raw enzyme assays independently show inhibition of each isoform. | **Direct structural measurement and independent biochemical convergence.** Binding is not inferred from docking. |
| Isoform selectivity | **A real measured property of each assay pair, not an assumed universal preference.** Some paired assays prefer COX-1, others COX-2. Nonselective is an appropriate operational category when covering both isoforms is the question; there is no fixed isoform Kd ratio supported by these data. | **Repeated matched biochemical measurements; raw-curve and replicate limitations.** No human PTGS1/PTGS2 crystal, allele rescue, or saturable radioligand affinity measurement was analysed. |

The requested full pharmaceutical chain is therefore **not a demonstrated chain**: target engagement is direct and strong; pain sensitisation and fever set-point control are the remaining causal gaps. RNA abundance is not prostaglandin flux, action-potential firing, behavior, or a set-point.

## Scope, sources and reproducibility

No literature web page, review, label, pharmacopoeia, drug-target knowledge base, pathway database, or chat assistant was used as evidence. Raw records were obtained from RCSB, PubChem, GEO, IMPC's raw experiment Solr core, Ensembl and UniProt. PubChem records store the depositor identity ChEMBL; only assay specifications, substance structures, and measurement tables were retrieved, not ChEMBL mechanism/target/activity queries or precomputed conclusions. UniProt/Ensembl were used only to identify proteins/probes and map Ensembl IDs, not to supply target conclusions. Raw compound identity and result tables are depositor records; my calculations are on those records, not curated mechanism summaries.

Key retained files:

* `data/raw/4PH9.cif`, `data/raw/1EQG.cif` and associated `-sf.cif` structure-factor deposits, plus RCSB entity metadata.
* `data/raw/PubChem_CID3672_SDF.sdf`, PubChem SID 103174500 identity linked to CID 3672, raw assay result JSON, and complete CID3672 `assaysummary` (`data/raw/CID3672_assaysummary_full.json`).
* `data/raw/GSE34673_series_matrix.txt.gz` (RMA-normalized log2 array values, 22 hypothalamus samples across WT and IL-6 KO animals) and the GPL6246 probe table.
* `data/raw/GSE131404_GEO_Cubillos_DC_IRE1_data.txt.gz` (24 raw-gene-count columns; four replicates per WT/KO x untreated/zymosan/LPS group).
* `data/raw/GSE268585_genecounts_iSN_IS.csv.gz` plus its timepoint counts and GEO metadata (human induced sensory-neuron lines/differentiations).
* `data/raw/GSE268606_Kantarci_RNAseq_FPKM.xlsx` (PGE2 and conditioned-medium treated embryonic rat DRG FPKM values).
* `data/raw/impc_Ptgs1_experiment_query.json` (first 100 Ptgs1 records) and `data/raw/impc_Ptgs1_procedure_facets.json` (all procedure facets), with 6,132 Ptgs1 total hits and 0 Ptgs2 hits in the experiment-core queries.

Executable scripts are `analysis/run_expression.py`, `analysis/analyze_immune_counts.py`, `analysis/analyze_structure.py`, and `analysis/analyze_potency.py`. Outputs are under `analysis/tables/` and the executed stdout in `analysis/logs/`. These can be rerun with pandas/numpy/scipy, gemmi and RDKit. The main numerical checks were GSM-to-title keyed joins, probe mappings, complete gzip reads, and comparison of raw PubChem result values to the CID-constrained assay summary.

## 1. Disease-target: nociceptor sensitisation in acute pain

### Data, processing and controls

* GSE131404: matched mouse Ensembl symbols to ENSMUSG00000032487 (*Ptgs2*) and ENSMUSG00000047250 (*Ptgs1*), extracted the four columns per condition, and calculated both raw counts and library-normalised CPM (`CPM = count/sum(all gene counts in that library)*1e6`). WT and a non-PTGS upstream knockout are present; I only treat the latter as a pathway-context perturbation, not a PTGS-specific intervention. All four WT+zymosan and WT+LPS replicates induce *Ptgs2* over all four untreated replicates. Control counts 735, 750, 634 and 601 (CPM 19.33, 18.12, 15.83, 13.41) become after zymosan 49,460, 58,135, 60,294 and 68,515 (CPM 1,381, 1,331, 1,508, 1,499), `+6.39 log2(CPM+0.5)`. For WT LPS, the CPM are 936.8, 951.1, 1095.6 and 1015.5, `+5.87 log2(CPM+0.5)` versus untreated. *Ptgs1* instead decreases WT: `−2.10` zymosan and `−3.01` LPS log2(CPM+0.5). This is controlled evidence of peripheral inflammatory prostaglandin-machinery induction, not direct PGE2 measurement and not nociceptor electrogenesis.
* GSE268606: 1 microM PGE2 was applied overnight to cultured E15 rat DRG neurons, with untreated controls (three untreated versus four PGE2 RNA libraries; pooled embryos from each pregnant donor define biological replicates). Target-gene checks: *Ptgs2* FPKM 0.39, 0.33, 0.09 untreated versus 0.05, 0.22, 0.07, 0.18 PGE2; *Ptgs1* 0.51, 0.86, 0.17 versus 0.32, 0.77, 0.68, 0.79. These target-level changes are not significant (Welch on log2(FPKM+0.01): Ptgs2 `p=0.278`, Ptgs1 `p=0.546`). Ion-channel RNA rose in the same matrix (Scn10a mean 20.00 untreated versus 56.14 FPKM PGE2) but channel RNA is not nociceptor sensitisation either. This arithmetic mean computed directly from the archived matrix is supplementary only and not a substitute for electrophysiology.
* GSE268585: two independent iPSC line/batches T9 and T35 with two technical replicates per condition: untreated and an inflammatory soup designed for induced sensory-neuron sensitisation. Both batches have **0 PTGS2 counts in all four inflammatory-soup and all control replicates**. PTGS1 totals are 0 control / 0 soup in T9 and 5 control / 22 soup in T35 (two replicates pooled only for display); technical replication and not doubling down should prevent calling this proof. No meaningful direct PTGS transcriptional induction is demonstrated in this neuronal assay.
* IMPC raw experiment query uses `q=gene_symbol:Ptgs1` and `Ptgs2`: 6,132 individual-specimen observations for Ptgs1 and 0 Ptgs2 observations. Faceting the entire Ptgs1 result showed zero records for Body Surface Temperature, Hargreaves Test, Hot Plate, Nociception Hotplate (GMC), and Tail Flick. Body weight, locomotion and other unrelated measures were not substituted for pain. Also, zero Ptgs2 experiment-core records in IMPC's mandatory screen cannot establish no effect; it is an absence of relevant public observations.

These combine a peripheral adherent-cell source model, developing sensory models, and post-inflammatory-hypothalamus bulk tissue, distinct from direct short-time cytokine/PGE2 action on a nociceptor. RNA only captures prostaglandin-production potential. The absence of neuronal PTGS2 induction does not falsify an external-cell PGE2-to-neuron route. Pain can also be tissue-edema, blood flow, central plasticity, and immune-cell activation; my upstream peripheral-source-level PTGS response is subject to those unmeasured alternatives.

### Missing decisive observations

Required is an adult, identified nociceptor experiment measuring resting membrane potential, input resistance and rheobase/spontaneous firing with time-matched vehicle, PGE2, and ibuprofen arms; parallel local PGE2 measurement and receptor/EP-blockade rescue. Use a source-cell-specific Ptgs2 knockout and compare with PTGS1 knockout with matched recruitment controls. Then repeat current measurements after COX inhibition and rescue with a defined exogenous PGE2 under matched pH/osmolarity. Behavioral withdrawal thresholds, if measured alone, require blinded randomisation and motor/edema controls. The current public analyses do not supply those measurements, so the nociceptor-sensitisation link stops at **perturbation-supported association**, not biological causation.

## 2. Disease-target: hypothalamic set-point during fever

### Controlled analysis and supporting/counter evidence

GSE34673 contains WT and IL-6 KO animals challenged with intraperitoneal LPS or saline. I used titles and GSM IDs in the matrix, mapped probe 10350516 to *Ptgs2* and 10471721 to *Ptgs1* from the archived GPL6246 table, and made the prespecified within-genotype LPS-saline contrasts. WT is 4 saline versus 7 LPS mice; KO is also 4 versus 7:

| Gene, WT | Saline log2 mean ± SD | LPS log2 mean ± SD | LPS/saline fold | Difference | Welch two-sided |
|---|---|---|---|---|---|
| Ptgs2 | −1.036 ± 0.114 (n=4) | 0.516 ± 0.451 (n=7) | **2.932** | +1.552 log2 | **p=0.000046**; two-target Bonferroni 0.000092 |
| Ptgs1 | 0.084 ± 0.090 (n=4) | −0.006 ± 0.055 (n=7) | 0.939 | −0.090 log2 | p=0.139; two-target Bonferroni 0.278 |

Ptgs2 also responds in IL-6-null hypothalamus (2.547-fold; `+1.349 log2`, Welch p=0.000215; n=4 versus 7). The genotype-by-treatment effect computed from genotype-specific LPS-saline differences is only −0.203 log2 (LPS effect smaller in KO), whereas PTGS1's is +0.055 log2. These arrays do not establish absence of residual fever; they explicitly do not support a clean switch abolished by IL-6 deletion, and there are no PTGS-specific genetic or pharmacological perturbations.

The principal control is the matched saline group. Restraint-stress/hypothalamus GSE367 was located but its old platform was not reanalysed, so no claim is made from it. This bulk tissue signal could arise from LPS responses in endothelial, immune, or other accessory cells through multiple intermediaries; its cell source is unresolved. Bulk hypothalamus abundance cannot determine the cell source or per-cell change. Ptgs2 currently stays high enough in KO to be incompatible with attributing this particular induction entirely to IL-6.

### Exactly what remains unmeasured

There was no measurement of hypothalamic PGE2 with an authentic internal standard, separate PGH2/PGE2 isoforms, quantification of downstream prostaglandins, or a type-selective knockout drug-rescue comparison. And temperature, even a rectal time course, is not a defended set-point. Needed: measure PGE2 in preoptic hypothalamic microdialysate, manipulate PTGS locally in wild-type littermates (and rescue with calibrated PGE2), and evaluate an afebrile plateau baseline and elevated defended plateau independently of heat loss. A set-point test would compare thermoregulatory choice/thermoregulatory output with ambient-temperature challenges: quantify established elevated core temperature and behavioral/autonomic change at several ambient temperatures (warm versus cool), rather than merely report an early rise. Requirement for a neuronal downstream step should be tested in parallel with the source-cell-specific rescue.

Consequently, the hypothalamic set-point link is **supported upstream by controlled inflammatory perturbation**, not directly causal for PTGS or the fever endpoint.

## 3. Target-drug: direct binding and inhibition

### Structural identity and geometry

`analyze_structure.py` reads the deposited mmCIF coordinates, not a docking model. PubChem's CID 3672 SDF component is C13H18O2, 15 non-H atoms, unspecified stereocentre (InChIKey HEFNNWSXXWATRW-UHFFFAOYSA-N). Both PDB IBP instances have 15 full-occupancy heavy atoms (no disorder alternate locations). I read all four biological dimer copies and measured all ligand–protein distances <=3.7 Å filtered to amino-acid names.

| Structure and source | Exact resolution/refinement | Independently calculated contact distances, both chains |
|---|---|---|
| 4PH9, **mouse Ptgs2/COX-2**, Q05769, IBP | 1.81 Å; Rwork/Rfree=0.160/0.197 | Arg121-NE to nearest carboxylate O = 2.972 (chain A) / 2.851 Å (B); Tyr356-OH to O = 2.424 / 2.439 Å. Other <=3.7 Å contacts are Val350, Gly527, Ala528, Ser531 (and B-chain Leu532). |
| 1EQG, **sheep Ptgs1/COX-1**, P05979, IBP | 2.61 Å; Rwork/Rfree=0.223/0.250 | Arg120-NE to O = 2.835 (A) / 2.716 Å (B); Tyr355-OH to O = 2.783 / 2.652 Å. Other contacts include Val116, Val349, Met522, Ala527. |

These are crystal-model refinements, not direct visible ligand-density inspection from my code; structure factors were downloaded and the presence/count recorded, not fitted to a new electron-density map reconstruction. Arg/Tyr proximity alone is not a bond order or affinity. Still, the deposited experimental complex is direct evidence of ibuprofen occupying the conserved cyclooxygenase site in both non-human isoforms, not mere docking. The retrieved relevant ibuprofen COX structures were non-human; no human raw ibuprofen-COX structure was analysed here.

The ligand provenance requires a stereochemical caution: PubChem's drug SDF has an unspecified α-carbon while the RCSB chemical component describes a specified S configuration. I do not infer the exact solution enantiomer population and do not equate their affinities.

### Functional enzyme inhibition, not mere occupancy

I used CID/SID-identical raw levels from PubChem, calculating only ratios whose two rows use the same `IC50` units and one assay-source grouping. The pairs below are from matching study/source-assay groups, with specific conditions stated as available; my code did not refit undocumented dose-response curves:

* DrugMatrix, group identifier `DOCID: 59306` on both assays: COX-1 (P23219) AID625243 0.212 µM; COX-2 (P35354) AID625244 25.53 µM, COX-1/COX-2 preference of **120.4** by ratio. These assay metadata document AA substrate; COX-2's organism field is taxonomy 32644 (unidentified) and its target link is homologous, so the record **does not prove human COX-2 preparation**. It is an isolated-cell/enzyme assay, not oral drug efficacy.
* AA residual-activity HPLC by 12-HHT, same study: AID614601 ovine COX-1 12 µM and AID614602 human recombinant COX-2 80 µM, ratio **6.67** toward COX-1. These express loss of product formation with substrate, but still do not substitute for an absolute molecular Kd.
* EIA pair within the same study (AID587448/587449) gives ovine COX-1 4 µM versus human recombinant COX-2 1.4 µM (**2.86-fold toward COX-2**); another distinct raw-record deposition of a repeated-value EIA pair (AID494634/494635) and a further counterpart (AID603428/603429) give 2.9 versus 1.1 µM (**2.64-fold toward COX-2**). Pair AID161680/AID160237 gives 3 versus 30 µM (**10-fold toward COX-1**).

These specifically chosen pairs are not a random sample and are not cherry-picked to declare a universal preference: different paired experiments give opposing direction and materially different ranges. They show **ibuprofen can inhibit each isoform under measured conditions**, and the ratio is not fixed. Many deposits give only endpoint values, lacking individual curves, technical replicates, variance, substrate concentration and time-of-preincubation, enzyme purity and stereochemistry; no inferential significance should be attached to IC50 ratio. Also most explicitly presented pairs cross species and should not be extrapolated to human selectivity without a complete same-batch human ortholog pair.

Across the complete CID3672 assay-summary subset used for context, there are 86 nonempty SID-matching IC50 records when duplicate row handling is excluded; descriptive sums/medians of different methods are not a clean meta-analysis so they are not presented as such. These deposits expose activity outcome flags and IC50 endpoints for the tested compounds, but the individual vehicle and raw timepoint/product measurements needed to reconstruct each percent-inhibition curve are not exposed here. My code did not invent or infer such raw signals. Ratios are descriptive, and repeated values/data across record depositions need not constitute independent replication. The most exact causal pharmacological experiment would measure dose-response residual COX product with same-batch purified PTGS1/PTGS2, substrate curves, vehicle, irreversible-kinetics controls and a stereochemically confirmed ibuprofen series.

## Conclusions and evidence grade

**Causal level achieved.** There are controlled upstream perturbations, independent COX1 and COX2 engagement, and contextually coherent transcript induction. There is **no raw behavioral or electrical causal chain** joining ibuprofen engagement to acute nociceptor sensitisation or the hypothalamic thermostat in this analysis. That distinction is deliberate.

* Acute pain: **not established beyond supporting perturbation association**. Prostaglandin-synthase machinery is strongly inducible in peripheral cells, but downstream sensitisation is unmeasured in the data used, and the neuronal inflammatory-soup model had zero PTGS2 counts.
* Fever: **Not established as set-point causality**, although hypothalamic Ptgs2 is reproducibly LPS-inducible while Ptgs1 is nearly flat. The accompanying IL-6-knockout data constrain, rather than validate, a single IL-6→COX-2 explanation.
* Target engagement: **strong direct measurement with independent biochemical convergence** for inhibitor recognition by mouse COX-2 and sheep COX-1, and each isoform's function is inhibited in enzyme assays.
* Selectivity: **measured but assay-conditional and not universally directional**. It should be stated using protocol-matched values, not imported by assertion. A human exposure–effect relationship cannot be inferred from these non-human occupancy experiments or cross-assay IC50 ratios.

At least one direct human PTGS occupancy-inhibition-rescue platform is needed to fully close the species/stereochemistry gap, and the two endpoint-specific experiments described above are necessary to elevate pain and fever from supported mechanistic hypothesis to causal biological link.

**Traceability end points.** Hash-checked raw input URLs and byte counts are recorded in `analysis/evidence_manifest.tsv`; the final analysis scripts run without errors and their annotated CSVs supply the reported effects. Public measurements are model- and archive-specific: no demographic, randomisation, partition, or tissue cell-count metadata absent from those raw sources has been supplied here. Missing endpoints (including temperature set-point and nociceptor firing) are explicitly not treated as null phenotypes. The report's main “supported” language is therefore narrower than the fully established receptor causal chain sought by the question.
