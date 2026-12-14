# Histamine–HRH1 in allergic rhinitis and chlorphenamine engagement

## Bottom line

- **Disease–target link: association-level, cell-resolved expression evidence; causal support is weak.** HRH1 is detectable at very low level in human nasal endothelial cells and in a human sensory-neuron model, while HDC is expressed in nasal mast/basophil cells. These observations make the proposed mechanism plausible, but they do not show that endothelial or sensory-neuron HRH1 is necessary for sneezing, rhinorrhoea, or itch in human allergic rhinitis.
- **Target–drug link: strong, direct measurement plus perturbation with controls and independent convergence.** Chlorphenamine (chlorpheniramine) directly displaces a radioligand from H1-receptor membranes, functionally antagonises histamine in isolated tissue and cells with stereochemical and positive controls, and produces measurable H1-binding activity in human plasma after oral dosing at exposures well above the measured affinity constants.
- **Full chain: not fully established.** The drug–target link is strong; the disease–target link remains mechanistic and associative. No docking, curated mechanism annotation, drug label, review, or precomputed target-activity set was used.

## Data and processing

### Disease-side transcriptomic data

1. **GSE261706 raw single-cell counts.** I downloaded `objects__GSE261706_annotated_slim.h5ad` from Zenodo record 24012456 and used its `layers/counts` matrix: 53,838 cells × 33,538 genes, with four donors (AR1, AR2, CON1, CON2) and 25 deposited cell-type labels. I calculated raw counts, counts-per-million (CPM), and detection fractions (`count > 0`). I also summed counts by donor and cell type to make pseudobulks. The single-cell HRH1 vector was identical to the `X` matrix, and pseudobulk sums reconciled exactly with the deposited pseudobulk counts (maximum absolute difference 0).
2. **Cell-identity and contamination controls.** Endothelial identity was checked with PECAM1, VWF, KDR, CDH5, PLVAP, and EMCN. For HRH1-positive endothelial cells I also checked EPCAM/KRT8 as epithelial-contamination markers and required an endothelial marker for identity support.
3. **Human sensory-neuron model.** E-MTAB-12099 `count-matrix.csv` contains 11 human nociceptor-like sensory-neuron samples × 56,825 genes. I calculated per-sample library size, CPM, detection, and neuronal-marker expression. This is an in-vitro sensory-neuron model, not nasal tissue and not an allergic-rhinitis perturbation.
4. **Mouse olfactory-neuron negative control.** E-MTAB-8285 `geneCounts_P3OMPcells.RAW.tsv` contains 33 mouse OMP-positive olfactory sensory-neuron samples after excluding seven annotation columns. I used Omp, Cnga2, Gnal, and Snap25 to confirm cell identity and tested Hrh1/Hdc.
5. **Raw GWAS summary statistics.** I used GCST91000728 harmonised summary statistics (GRCh38; metadata: European ancestry, 38,838 samples). GWAS Catalog was used only to locate the raw file; no curated association conclusion was used. The downloaded 430,478,461-byte file had MD5 `5cbb4d736dc50ebd39890a4ed64b1701`, exactly matching the deposited metadata checksum. Ensembl GRCh38 places HRH1 at chr3:11,137,093–11,263,731. I tested the gene, ±100 kb, and ±500 kb windows using the raw p-values, the conventional `5×10⁻⁸` threshold, and a window-specific Bonferroni threshold.

Key outputs are `gse261706_singlecell_hrh1_summary.json`, `gse261706_singlecell_gene_celltype_summary.csv`, `gse261706_endothelial_cells_hrh1.csv`, `human_sensory_neuron_gene_summary.csv`, `mouse_olfactory_neuron_gene_summary.csv`, and `gwas_hrh1_window_summary.csv`.

### Drug-side data

I treated primary-paper result tables as raw measurements and recomputed all derived quantities in `analyze_drug_evidence.py`:

- Nicholson et al. (1991), Table 3: Schild analysis of chlorpheniramine enantiomers against histamine-induced guinea-pig ileum contraction.
- Hill & Young (1980), Table 1: competition with 1 nM [³H]mepyramine in guinea-pig and rat brain membranes.
- White, Dickenson & Hill (1993), Table 1: antagonism of histamine-stimulated inositol-phosphate accumulation in DDT1MF-2 hamster smooth-muscle cells.
- Yasuda et al. (2002), Table 1 and pharmacodynamic methods/Figure 4: human pharmacokinetics and human-plasma H1 occupancy after 8 mg oral racemic chlorpheniramine.

Chemical identity was taken only from ChEBI:52010 `default_structure` and `chemical_data` fields and independently checked with RDKit. The SMILES is `CN(C)CCC(c1ccc(Cl)cc1)c1ccccn1`; formula C16H19ClN2; average mass 274.795 g/mol; InChIKey `SOYKEARSMXGVTM-UHFFFAOYSA-N`. RDKit reproduced the formula, mass, InChI, and InChIKey exactly. ChEBI's curated role/definition was not used.

## Link 1: disease–target

### Evidence for

**Endothelial HRH1 expression is detectable, but very sparse.** In 181 annotated nasal endothelial cells, HRH1 was detected in 14 cells (7.73%), with 16 total counts and a maximum of two counts per cell. At donor-pseudobulk level, endothelial HRH1 counts were AR1=0, AR2=5, CON1=2, and CON2=9. Thus the data show presence in both AR and control tissue, not a consistent AR-specific induction.

The endothelial signal is not merely an epithelial-doublet pattern: all 14 HRH1-positive endothelial cells expressed at least one of PECAM1/VWF/PLVAP, and none expressed EPCAM or KRT8. Among HRH1-negative endothelial cells, 23.35% expressed EPCAM or KRT8. Endothelial markers were enriched in the endothelial pseudobulk: VWF averaged 841.17 CPM and was 56.81-fold above the next highest cell type; PECAM1 was 274.37 CPM and 3.53-fold above the next highest; PLVAP was 335.06 CPM and 4.31-fold above the next highest. KDR and EMCN were less specific because platelets also had high expression, so I did not rely on them alone.

**HRH1 is not endothelial-specific.** Basal epithelial cells had much more HRH1 RNA: 2,667 counts across 20,390 cells, with 1,791 cells detected. Donor-level basal-epithelial HRH1 CPM was descriptively higher in AR donors (24.83 and 16.23) than controls (6.20 and 3.42), but there are only two donors per group, so this is not a causal or inferential result. It does show that any H1 mechanism in nasal tissue need not be restricted to endothelium.

**A local histamine-synthesis capacity is present.** HDC was detected in 58/238 nasal mast/basophil cells, with 158 counts and mean 193.27 CPM. This is consistent with a local cellular source of histamine, but HDC mRNA is not a measurement of histamine release or local histamine concentration.

**Human sensory neurons can express HRH1.** In E-MTAB-12099, HRH1 was detected in 11/11 human nociceptor-like samples: 829 total counts, median 21, range 7–628, mean 1.345 CPM, at the 64.3rd percentile among expressed genes. Neuronal identity was supported by SCN11A, NTRK1, PRPH, P2RX3, and SNAP25 detection. HDC was detected in only 1/11 samples, which is compatible with histamine acting as a paracrine signal rather than being produced by these neurons. However, these cells are an in-vitro model and were not derived from allergic-rhinitis nasal tissue.

### Evidence against or limiting the link

- The endothelial HRH1 signal is low-depth and low-count: median endothelial library size was 2,164 counts, and the maximum HRH1 count was two. Ambient RNA remains possible even though the HRH1-positive cells passed the epithelial-marker check.
- GSE261706 contains no annotated trigeminal/sensory-neuron population. Canonical neuronal markers were sparse and not coherent in a distinct nasal neuronal cluster, so this dataset cannot test the sensory-neuron arm directly.
- The mouse OMP-positive olfactory-neuron negative control expressed Omp, Cnga2, Gnal, and Snap25 in 33/33 cells, but Hrh1 in 0/33; Hdc was present in 30/33. This argues against a generic claim that all nasal sensory neurons express Hrh1. It does not refute a trigeminal-nociceptor mechanism, because olfactory and trigeminal neurons are distinct populations.
- The raw GWAS provides no robust support for an HRH1 common-variant locus. Within HRH1 there were 531 variants; the minimum p-value was 0.000355 (rs55748939, chr3:11,215,692, n=38,838), above the window Bonferroni threshold 0.000094 and far above `5×10⁻⁸`. The ±100 kb window had minimum p=0.000355 (threshold 0.000042); ±500 kb had minimum p=0.000241 (threshold 0.000010), with the top signal coming from a rare variant tested in only 10,940 samples. This is evidence against a robust common-variant genetic contribution at this locus, not against an acute pharmacological mechanism.
- No dataset used here measures histamine concentration/release, HRH1 protein at the cell surface, endothelial permeability, sensory-neuron activation, sneezing, rhinorrhoea, or itch after a controlled HRH1 perturbation.

### Strength call and missing observation

**Strength: association/cell-resolved expression; mechanistic plausibility is moderate, but causal support is weak.** The missing observation is a controlled, cell-type-resolved perturbation in human nasal tissue: HRH1 protein and function in trigeminal sensory neurons and vascular endothelium, followed by histamine or allergen challenge with H1 blockade or HRH1 knockdown/knockout, non-targeting/rescue controls, and direct measurements of neuronal activation, vascular permeability/secretion, sneezing, rhinorrhoea, and itch. Without that, expression cannot be promoted to cause.

## Link 2: target–drug

### Direct receptor engagement

Hill & Young (1980) measured competition with 1 nM [³H]mepyramine in brain membranes. For (+)-chlorpheniramine, IC50 was 1.8 nM in guinea-pig brain and 10 nM in rat brain; apparent Kd values were 0.83 nM and 9.1 nM, respectively. For (−)-chlorpheniramine, IC50 values were 440 nM and 550 nM, with apparent Kd values 200 nM and 500 nM. The assay used excess promethazine to define nonspecific binding, quadruplicate determinations on duplicate incubations, and a Hill model that included inhibitor-insensitive binding. The calculated enantiomer selectivity was 244-fold by guinea-pig IC50 and 55-fold by rat IC50.

This is **direct binding evidence**, but the receptor preparations were guinea-pig/rat brain membranes, not purified human HRH1. The roughly 11-fold species difference for the active enantiomer is itself a reason not to assume exact human potency.

### Functional antagonism with controls

Nicholson et al. (1991) used cumulative histamine concentration–response curves in guinea-pig ileum before and after 8-minute antagonist incubation. Schild pA2 was 9.02 for (+)-chlorpheniramine (95% CI 8.89–9.15; n=7) and 7.11 for (−)-chlorpheniramine (6.95–7.26; n=9). Converting pA2 to KB gives 0.955 nM (95% CI 0.708–1.288 nM) versus 77.6 nM (54.95–112.20 nM), an 81.3-fold enantiomer difference. Schild slopes were 1.42±0.47 and 0.97±0.44 and were reported as not significantly different from unity. A caveat is that higher (+)-chlorpheniramine concentrations depressed the maximum response, so the assay is not a perfect demonstration of pure competitive antagonism at every concentration.

White et al. (1993) measured a downstream cellular response in DDT1MF-2 cells. (+)-Chlorpheniramine inhibited histamine-stimulated inositol-phosphate accumulation with IC50 9.9±2.3 nM and apparent Kd 1.22±0.29 nM (n=4). The (−) enantiomer was `>10,000 nM` for both measures, giving a lower-bound selectivity of 8,197-fold by Kd and 1,010-fold by IC50. Mepyramine (Kd 0.36±0.08 nM) and promethazine (0.33±0.10 nM) were positive controls. This is **functional antagonism**, not merely binding, and the stereochemical and positive controls make a nonspecific assay effect less likely.

### Clinically relevant exposure and human-plasma occupancy

After a single 8 mg oral racemic dose in six extensive CYP2D6 metabolizers, Yasuda et al. (2002) reported mean Cmax values of 12.55±1.51 ng/mL for S-(+)-chlorpheniramine and 5.38±0.44 ng/mL for R-(−)-chlorpheniramine. Using 274.795 g/mol, these are 45.67±5.50 nM and 19.58±1.60 nM; the sum of enantiomer means is 65.25 nM. The active S-(+) Cmax was therefore 37.4–55.0-fold above the 0.83–1.22 nM binding/functional Kd or KB constants, and the total-enantiomer Cmax sum was 53.5–78.6-fold above them. These are exposure margins, not occupancy predictions, because total plasma concentration is not free concentration.

More directly, the same study measured H1-binding activity in human plasma using guinea-pig lung membranes, 4.5 nM [³H]mepyramine, 2 mM triprolidine for nonspecific binding, two-thirds plasma in the assay, and triplicate measurements. The Kd in plasma was 1.43 nM. H1-occupancy AUC0–60h was 2,210±600 %·h without quinidine and 3,782±314 %·h after CYP2D6 inhibition by quinidine. The reported Phase I minus Phase II difference was −1,572 %·h (95% CI −3,274 to 130; p=0.06). The p-value does not meet a conventional 0.05 threshold, but the assay directly demonstrates H1-binding activity in post-dose human plasma. It is a composite plasma assay and could include active metabolites; it is not a measurement of human nasal HRH1 occupancy.

### Strength call and limitations

**Strength: strong direct measurement, perturbation with controls, and independent convergence.** Binding, isolated-tissue Schild analysis, cellular signalling, stereoselectivity, human pharmacokinetics, and human-plasma occupancy all converge on low-nanomolar activity of the S-(+) enantiomer at clinically achieved plasma exposures.

The remaining limitations are precise: the direct binding and functional assays are mainly guinea-pig/rat/hamster rather than purified human HRH1; total rather than free drug was used for the exposure comparison; the occupancy assay uses guinea-pig lung membranes and detects composite plasma activity; and no clinical symptom endpoint was tested in this analysis. A recombinant human HRH1 binding/functional assay and human nasal-tissue occupancy would close the species/tissue gap. A randomised placebo-controlled symptom study would be needed to connect engagement to relief of sneezing, rhinorrhoea, and itch.

## Integrated conclusion

The executed analyses support two different statements with different confidence:

1. **Chlorphenamine engages H1 receptors and functionally antagonises histamine at plausible clinical exposures.** This link is strong because it rests on direct binding, controlled functional perturbation, stereochemical specificity, pharmacokinetic exposure, and post-dose human-plasma occupancy.
2. **HRH1 on nasal sensory neurons and vascular endothelium is the cause of sneezing, rhinorrhoea, and itch in allergic rhinitis.** This link is not established by the available data. HRH1 expression is compatible with the mechanism, especially in sensory-neuron models and sparsely in nasal endothelial cells, but the required human cell-specific perturbation and symptom-level causal evidence are missing.

No expression correlation was promoted to causation, and no docking or curated target annotation was promoted to binding.

## Reproducibility

Core commands and outputs:

```text
python analysis/analyze_singlecell_hrh1.py
python analysis/analyze_expression.py
python analysis/analyze_drug_evidence.py
python analysis/analyze_gwas_hrh1.py
```

The drug calculations are in `drug_schild_calculations.csv`, `drug_binding_primary_table.csv`, `drug_functional_primary_table.csv`, `drug_pk_conversions.csv`, `drug_exposure_ratios.csv`, and `drug_evidence_summary.json`. The raw GWAS regional extract is `gwas_hrh1_region.tsv`; its window results are `gwas_hrh1_window_summary.csv` and `gwas_hrh1_top_variants.csv`. Primary PDFs and extracted text are retained under `analysis/` as `gatewood1991` (Nicholson et al.), `hill1980binding`, `dickenson1993function`, and `yeung2002pk` files.
