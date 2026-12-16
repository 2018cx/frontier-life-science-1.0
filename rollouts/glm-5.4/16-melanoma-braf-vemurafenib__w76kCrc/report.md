# BRAF V600E in cutaneous melanoma and vemurafenib: rebuilding the evidence chain from raw data

Date: 2026-12-14. All numbers below were produced by the scripts in `/app/analysis/` run against the raw files in `/app/data/raw/`; logs are in `/app/analysis/logs/` and tables in `/app/analysis/tables/`.

## Verdict

| Link | Strongest level I reached | Status |
|---|---|---|
| 1a. BRAF V600E is recurrent and melanoma-specific | Direct measurement of tumour DNA (recurrence, specificity, mutual exclusivity) | **Strong** |
| 1b. V600E creates MAPK-pathway dependence | Perturbation with controls (genome-wide CRISPR screens) | **Strong in cell lines**; not measured in tumours |
| 2a. Vemurafenib occupies the ATP pocket of the V600E kinase domain | Direct structural measurement (deposited coordinates plus a ligand-omit map I computed from the diffraction data) | **Moderate**: 2.45 Å structure, residue 600 itself is not modelled |
| 2b. Binding is selective over wild-type BRAF | **Not reached.** Only an indirect, cell-level selectivity was measured | **Weak / missing** |
| 2c. Binding explains the initial tumour response | **Not reached.** No raw patient-response data were available | **Missing** |

In short, the disease-to-target link is well supported by raw data. The target-to-drug link is supported for "the drug sits in the V600E ATP pocket and V600E cells are selectively sensitive", but I could not measure selectivity over wild-type BRAF at the level of binding, and I could not test tumour response at all.

![Summary figure](/app/analysis/figures/fig1_evidence_summary.png)

## Link 1: BRAF V600E as a melanoma driver with MAPK dependence

### Data

* GDC open-access masked somatic mutation files (GRCh38), one per aliquot: all 472 TCGA-SKCM files and 10,151 of the 10,640 TCGA files across 33 projects (the GDC endpoint stopped responding after about 10,000 requests; coverage is 95.4% overall, but only 24% for KIRC, 86% for LAML and 86% for LUAD).
* gnomAD v4 exomes (GraphQL API) for the same allele.
* DepMap 24Q2: `CRISPRGeneEffect.csv` (Chronos gene effect for 1,150 cell lines and 18,443 genes), `OmicsSomaticMutationsMAFProfile.maf`, `Model.csv`, `OmicsProfiles.csv`. The gene-effect matrix is the screen's processed output rather than guide counts.

### Processing

I called genotypes from genomic coordinates and alleles only, not from the protein-change column. This mattered: the GDC MAFs annotate BRAF on a transcript that numbers the residue 640, and the V600K mutation is often split into two single-base rows.

* V600E is `chr7:140753336 A>T`.
* V600K is `chr7:140753337 C>T`. In 33 of 37 V600K patients the adjacent `A>T` is also listed as a separate row with the same alt-read count (for example 61 of 138 reads at both positions), which shows the two changes lie on the same reads. I therefore classified a sample as V600E only when it has `A>T` and no `C>T`.
* Cell-line genotypes were called the same way in the DepMap MAF and mapped to models with `OmicsProfiles.csv`.

### Result 1a: recurrence and specificity (direct measurement)

* BRAF V600E is present in **167 of 467 melanoma patients (35.8%)**; V600K in 37 (7.9%); any V600 codon change in 205 (43.9%). Every V600E call had at least 4 alternate reads (median 39), median variant allele fraction 0.44, and no alternate reads in the matched normal (`tcga_skcm_v600e_only_readcounts.json`).
* Across the other 32 TCGA projects, V600E is in **352 of 9,293 patients (3.8%)**. After melanoma the next highest is thyroid cancer (283 of 488, 58.0%) and colon cancer (50 of 428, 11.7%). Melanoma versus all others: odds ratio 14.1, Fisher p = 4.3e-100.
* V600K is specific to melanoma: all 37 V600K patients in the pan-cancer set are in TCGA-SKCM.
* V600E and NRAS Q61 are mutually exclusive in melanoma: **0 of 167 V600E patients carry NRAS Q61**, against 41.5 expected under independence (binomial p = 2e-21). 116 of 467 patients (24.8%) have NRAS Q61 and 105 (22.5%) have none of V600, NRAS Q61 or NF1 truncation.
* In gnomAD v4 exomes the V600E allele appears on **2 of 1,460,618 alleles** (1.4e-6), so it is effectively absent from the germline.

Interpretation: the mutation is a somatic, melanoma-enriched event that defines one of three roughly distinct melanoma groups (BRAF, NRAS, triple wild-type). This is recurrence, not proof of causation.

### Result 1b: pathway dependence (perturbation with controls)

Skin cancer cell lines in DepMap: 45 V600E, 15 BRAF wild-type, 6 with other BRAF changes (table `depmap_dependency_by_genotype.csv`).

| Gene | V600E dependent (effect < -0.5) | BRAF wild-type dependent | Median gene effect, V600E vs wild-type | Cliff's delta | Mann-Whitney p |
|---|---|---|---|---|---|
| BRAF | 42/45 (93.3%) | 0/23 | -1.16 vs -0.05 | -0.95 | < 1e-4 |
| MAP2K1 (MEK1) | 15/45 (33.3%) | 0/23 | -0.34 vs -0.04 | -0.72 | < 1e-4 |
| MAPK1 (ERK2) | 35/45 (77.8%) | 8/23 (34.8%) | -0.80 vs -0.36 | -0.59 | 1e-4 |
| RAF1 | 0/45 | 8/23 (34.8%) | -0.04 vs -0.25 | +0.71 | < 1e-4 |
| KRAS | 6/45 | 4/23 | -0.30 vs -0.33 | -0.005 | 0.98 |
| MTOR | 45/45 | 22/23 | -1.19 vs -1.12 | -0.20 | 0.18 |

Controls and robustness checks:

* **Genome-wide ranking.** Among 17,787 genes with data in skin lines, BRAF has the largest shift toward dependency in V600E lines (DUSP4 is second, MAP2K1 fourth). Across all lineages BRAF ranks second of 18,443 genes. In 100 random splits of the same size, the largest shift seen was 0.65 in skin lines and 0.87 across all lineages, against 0.95 for BRAF.
* **Unrelated genes** (KRAS, MTOR, CDK4) show little or no shift, so the effect is not a general property of the V600E lines.
* **A different driver in the same pathway.** NRAS Q61 lines are not BRAF-dependent (1 of 38 across all lineages) but depend on MAP2K1 (0 of 38 at the -0.5 cutoff, but median effect shifted), MAPK1 (13 of 38) and RAF1 (18 of 38). The six NRAS Q61 skin lines are all RAF1-dependent and none BRAF-dependent. The pathway is therefore required in both groups, while the entry point differs.

Evidence against a simple story:

* Dependence is not universal. Three of 45 V600E skin lines (9 of 74 V600E lines across all lineages) are not BRAF-dependent.
* MAPK3 (ERK1) shows no shift (p = 0.47), which is expected if ERK2 can compensate but also means the readout does not capture all pathway output.
* This is knockout of a gene in cell lines, not inhibition of a mutant protein in a tumour. No tumour-level perturbation data were available to me.

**Strength of link 1: strong for recurrence and specificity (direct measurement); strong for pathway dependence in cell lines (perturbation with genome-wide and pathway controls); untested in patients.**

## Link 2: vemurafenib binding to V600E BRAF and tumour response

### Data

* RCSB PDB entry 3OG7 (coordinates and structure factors, `3OG7.cif`, `3OG7-sf.cif`), chemical component 032, UniProt P15056.
* PubChem record for vemurafenib (CID 42611257): formula, SMILES, InChIKey.
* PRISM Repurposing 20Q2 secondary screen: replicate-collapsed log2 fold change versus DMSO for 762 cell lines and 13,368 treatments (8 doses, 0.00061 to 10 µM).

### Ligand identity

The InChIKey computed from the PDB component's SMILES and from PubChem's SMILES are identical (GPXBXXGIAQBQNI-UHFFFAOYSA-N), and the modelled ligand has 23 C, 3 N, 2 F, 3 O, 1 S and 1 Cl, matching the PubChem formula minus hydrogens.

### Binding mode (direct structural measurement)

The entry is 2.45 Å (deposited R-work 0.213, R-free 0.258). The protein is a AKAP9-BRAF fusion kinase domain. I aligned the construct sequence to UniProt BRAF: position 600 is glutamate in the construct and valine in the reference, so the mutation is present in the sequenced construct. The modelled chain ends at Gly596, so **residue 600 is not visible in the coordinates** and the structure shows the ATP pocket of a V600E protein, not the mutant side chain itself.

Sixteen protein residues have an atom within 4.0 Å of the ligand (`pdb3OG7_ligand_contacts.csv`). The main contacts are:

* hinge: Cys532 nitrogen 3.02 Å from a ligand nitrogen, consistent with a hydrogen bond in the adenine region of the ATP site;
* gatekeeper Thr529 hydroxyl 3.08 Å from the ligand;
* DFG motif: Asp594 nitrogen 2.72 Å and Phe596 nitrogen 2.59 Å from ligand polar atoms;
* αC-helix Leu505 at 3.47 Å; Lys483 (β3) at 3.78 Å.

The Glu501 to Lys483 distance is 9.2 Å, so the salt bridge that marks an active αC-in kinase is broken. The ligand therefore occupies the ATP pocket of a kinase in an inactive-like conformation.

**Ligand-omit difference density.** I removed the ligand from the model, computed structure factors for the full and ligand-free models with gemmi, scaled the observed amplitudes to the full model, and summed Fo - Fc(omit) on a local grid. At the 33 ligand atoms the mean density is **+0.074 e/Å³**, compared with -0.002 in bulk solvent (SD 0.066) and -0.002 at randomly shifted copies of the ligand (Mann-Whitney p = 2e-5 and 3e-4). Protein atoms next to the pocket average 0.016, as expected because the protein is in the model. The observed diffraction data thus contain density at the ligand position that the protein alone does not explain. Caveat: my map has no sigma-A weighting or bulk-solvent correction (my unweighted R factor is 0.48), the per-atom density varies widely (SD 0.11), and only one third of ligand atoms exceed solvent by two standard deviations. This supports the ligand's presence and position without being a high-precision validation.

**Strength: direct structural measurement that vemurafenib occupies the ATP pocket of the V600E kinase domain, at moderate quality.**

### Selectivity over wild-type BRAF (not reached at the binding level)

The structure cannot answer this. Residue 600 is not in the pocket and is not modelled, and I found no public raw measurement of vemurafenib affinity for purified wild-type and V600E kinase domains in the sources I was allowed to use. Docking would only be a prediction, so I did not use it to fill this gap.

What I could measure is selectivity at the level of cell lines. I converted PRISM log2 fold changes to viability, integrated over the eight doses and compared genotypes (`prism_vemurafenib_by_genotype.csv`):

| Vemurafenib plate | Lines | Median AUC, V600E | Median AUC, BRAF wild-type | Cliff's delta | p |
|---|---|---|---|---|---|
| BRD-K56343971-001-14-8 | all lineages (39 vs 498) | 0.83 | 1.02 | -0.77 | < 1e-4 |
| BRD-K56343971-001-10-6 | all lineages (23 vs 264) | 1.00 | 1.23 | -0.56 | < 1e-4 |
| BRD-K56343971-001-14-8 | skin only (22 vs 7) | 0.74 | 0.94 | -0.66 | 0.008 |
| BRD-K56343971-001-10-6 | skin only (13 vs 6) | 0.99 | 1.33 | -0.56 | 0.06 |

Lower AUC means more sensitive. Ranking all compounds by the difference between wild-type and V600E lines, the two vemurafenib plates rank **5th and 13th of 1,447** across all lineages. The compounds around them are another BRAF inhibitor (dabrafenib, ranks 2 and 3) and MEK inhibitors (PD-0325901 rank 4, trametinib ranks 7 and 11). Within skin lines only, where there are just 7 wild-type controls, the ranks are 5 and 62 of 1,432.

Evidence against or limiting:

* The effect is modest: median AUC differs by about 0.18 on a 0 to 1 scale, and no line reaches an AUC below 0.3. The V600E and wild-type distributions overlap.
* As a control, NRAS Q61 lines with wild-type BRAF are not sensitised: median AUC 1.03 versus 1.02 for other wild-type lines on one plate (delta 0.02, p = 0.89) and 1.27 versus 1.23 on the other (delta 0.11, p = 0.54), based on 26 and 10 lines (`prism_vemurafenib_NRAS_vs_WT.csv`). Sensitivity therefore tracks the V600E allele rather than pathway activity in general, although the numbers of NRAS lines are small.
* At the three lowest doses I found no wild-type-specific increase in signal beyond a plate effect: one plate shows +0.25 to +0.30 log2 fold change in both genotypes and the other shows about 0 in both (`prism_vemurafenib_lowdose_paradox.csv`). These data neither confirm nor exclude paradoxical activation of wild-type BRAF.
* This is a cell-level viability readout; it cannot distinguish mutant-versus-wild-type binding affinity from downstream effects.

### Initial tumour response (missing)

I found no raw per-patient response data for vemurafenib stratified by BRAF status among the sources I could use. The PRISM and CRISPR results are cell-line surrogates. They show that V600E cells depend on BRAF and are preferentially sensitive, which is what a response mediated by V600E inhibition would look like, but they do not measure tumour shrinkage in patients.

**Strength of link 2: binding to the V600E ATP pocket is a direct structural measurement; selectivity for V600E cells is a perturbation result with compound-level controls; selectivity over wild-type BRAF at the binding level and the tumour response are not established by the data I could obtain.**

## What is missing and what would close the gaps

| Gap | Observation needed |
|---|---|
| Binding affinity and selectivity (V600E versus wild-type) | A side-by-side assay with purified wild-type and V600E BRAF kinase domains (IC50 or Kd, with ATP concentration reported), or a wild-type BRAF structure with the same ligand. Raw plate-reader or titration data from such an assay would let me fit the curves myself. |
| Direct evidence on the mutant residue | A structure in which residue 600 is modelled, or a biophysical measurement on the full-length proteins. |
| Tumour response explained by V600E | Individual-patient response data (RECIST measurements over time) with BRAF genotype from a vemurafenib-treated cohort, ideally alongside wild-type patients treated with the same drug. |
| Dependence in tumours rather than cell lines | Perturbation data from V600E melanoma tumours, for example organoid or in vivo CRISPR or inhibitor response with genotype and pathway readouts such as phospho-ERK. |
| Pan-cancer completeness | The remaining 489 GDC files (mainly kidney cancer), which I could not download. |

## Reproduction

Scripts in `/app/analysis/`, in order: `dl_gdc.py` (download), `tcga_braf.py` (genotype calls from coordinates), the inline pan-cancer summary in `logs/tcga_pancan_by_project.log`, `depmap_braf.py` (CRISPR dependency, genome-wide ranking, random-split null), `prism_vemurafenib.py` (AUC and compound ranking), `prism_lowdose.py`, `pdb_construct_check.py` (construct sequence versus UniProt), `pdb_ligand_analysis.py` (identity and contacts), `pdb_omit_map.py` (ligand-omit density), `figures.py`.

During the work I corrected two errors of my own: the Cliff's delta function initially returned half the true value (fixed; all values here are on the -1 to 1 scale), and the V600K split-row issue described above had inflated the V600E count from 167 to 200.
