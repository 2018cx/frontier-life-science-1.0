# CTSS, osteoarthritic cartilage and riluzole

**The full mechanism is unsupported.** There is reproducible evidence of CTSS RNA in cartilage-marker-positive cells and some evidence of higher expression in OA, but inconsistent evidence for selective enrichment in catabolic cells or damaged tissue. The drug link reaches only a weak structural prediction. Neither link measures CTSS-dependent matrix loss.

## Disease → CTSS: observational, with mixed replication

I used GEO sample labels and expression matrices, not published differential-expression calls. I treated donors or sample IDs as replicates, not individual cells. The catabolic proxy was MMP1, MMP3, MMP13, ADAMTS4 and ADAMTS5. For immune signal I used PTPRC, LST1, TYROBP, CD68 and FCER1G. Neither includes CTSS. These are transcriptional proxies, not substrate cleavage or cell lineage measurements. Tests are two-sided and exploratory; P values are nominal except for the cluster screen.

### Whole cartilage and damage within patients

* **GSE114007:** I joined the Normal and OA sheets of the raw count workbook by symbol, summed duplicate symbols and matched columns to SOFT metadata. I divided by median ratios to gene geometric means using genes positive in every sample, then used log2(normalized count + 0.5). In knee cartilage (20 OA, 18 normal), the OA difference was **+0.84 log2 units** (95% CI +0.15 to +1.53; P=.019). It was positive on both platforms. But ages barely overlap (normal 18–61, OA 51–82). Linear regression with age, sex and platform gave +0.93 (−0.47 to +2.33; P=.186); adding immune score gave +0.27 (−1.20 to +1.75). I used HC3 standard errors and t intervals. Covariate adjustment is imprecise and the immune score could itself reflect disease.
* Within the OA samples, CTSS tracked the catabolic score (Spearman ρ=.672, P=.0012). Each bulk score averages gene-wise z scores across the cohort. Across all samples the CTSS coefficient per catabolic score unit was +0.717 (P=.018) adjusting for disease, age, platform and sex, but +0.060 (P=.856) after also including immune score. A shared inflammatory or composition effect is plausible; these regressions cannot separate it from a chondrocyte response.

I independently joined array series matrices to platform annotations by probe ID, averaged probes with the same exact symbol, and paired on patient numbers in sample titles. Effects are differences on each deposited scale, with paired t intervals and signed-rank P values. They should not be pooled as fold changes.

| GEO and contrast | Pairs higher | Mean CTSS change (95% CI) | P | ρ of CTSS change with catabolic / immune score change |
|---|---:|---:|---:|---:|
| GSE57218, OA minus preserved, GPL6947 ILMN_1743032, spline normalized and variance stabilized | 19/33 | −0.001 (−0.066, +0.063) | .513 | .052 / .383 |
| GSE129147, damaged minus patient-matched “healthy” biopsy, GPL15207 | 7/9 | +0.917 (+0.191, +1.643) | .027 | .150 / .650 |

Only complete pairs enter these contrasts. In GSE129147 the unpaired damaged specimen was omitted; 11719554_at and 11749589_x_at separately gave +0.868 and +0.966. Thus there is a positive local damage association in one cohort, but little evidence that changes in CTSS consistently accompany the enzyme panel. Preserved tissue within a diseased joint is a different comparator from a non-arthritic donor.

### Single cells

For each cell I summed log(1 + 10,000 × gene count / total counts) over the catabolic panel. I compared positive scores above the 75th percentile by average rank within sample and library-size quartile against the remainder. For each sample and group I calculated CTSS counts per million pooled counts (CPM) and the fraction with any CTSS. Paired signed-rank tests required at least five cells per side. The cartilage gate requires detection of at least two of COL2A1, ACAN, SOX9, COMP and COL9A1 and fewer than two immune markers. This conservative sensitivity analysis can exclude actual inflammatory chondrocytes; it cannot eliminate ambient RNA or doublets.

**GSE104782:** I matched the all-cells UMI table to the submitter's QC/cluster workbook by cell ID, retained 1,464 of 1,600 cells with cluster assignments and used OA1–OA10 as donor blocks. CTSS appeared in 294 cells. RegC stands out pooled (45.14 CPM; 42/165 positive), but 21 mixed-marker cells supplied 1,411 of its 1,702 CTSS counts. The largest alone had 635 counts and expressed all five immune markers as well as ACAN and COL2A1. Across donors RegC exceeded the rest in only 5/9 evaluable CPM comparisons (P=.25); no cluster passed Benjamini–Hochberg correction across seven one-vs-rest comparisons and both endpoints (minimum q=.273). In the cartilage gate RegC exceeded the rest in 4/8 (P=.547).

CTSS remained detectable in 235/1,351 gated cells, across all ten donor blocks. High-catabolic cells had **lower** CPM in the unfiltered cluster set (higher in 1/10 donors, P=.0059), without a clear detection difference (P=.770). After gating, median donor CPM was 3.77 high versus 5.38 remaining (higher in 3/10, P=.375); detection medians were 18.3% versus 17.3% (P=.492). The S0–S4 suffixes showed no consistent monotone CPM trend (median within-donor ρ=.10, P=.922); I do not interpret these codes as verified histology grades.

**GSE169454:** I parsed all seven filtered Matrix Market files (GSM5203389–95) and corresponding gene features, checking entry counts. Of 68,129 cells, 63,125 passed 500–6,500 detected genes and <20% mitochondrial counts (MT- prefix); 57,833 passed the additional cartilage gate. Sample-level comparisons use exact Mann–Whitney tests. Three non-arthritic allograft samples and four OA knee-replacement samples differ in procurement as well as disease.

| Cartilage gate, sample medians | Non-arthritic | OA | P |
|---|---:|---:|---:|
| CTSS CPM | 5.78 | 14.56 | .229 |
| CTSS detected | 8.40% | 11.43% | .400 |
| Mean catabolic score | 2.88 | 6.35 | .057 |

OA sample CPM values were 13.45, 22.83, 5.03 and 15.67, versus 9.11, 3.73 and 5.78. There is overlap. Without the cartilage gate the direction persisted (15.01 vs 5.90 CPM). Across both conditions the immune-marker group actually had greater pooled detection than the cartilage gate (25.5% vs 10.1%); these data do not establish specificity to chondrocytes.

Within the 50,486 gated OA cells, **all four samples** had higher CTSS in the high-catabolic group (median 18.48 vs 13.33 CPM; 13.98% vs 10.32% detected; both paired P=.125). To check depth, I restricted to ≥2,000 UMIs, re-ranked the panel and calculated each cell's hypergeometric probability of detecting CTSS in 2,000 draws without replacement. Mean probabilities remained higher in each OA sample; CPM also remained higher in all four after excluding any immune-marker-positive cell in this sensitivity set. Neither CTSB nor CTSK showed a CPM increase in any of the four in the depth-restricted cartilage gate. Thus this result is more than a generic increase in all cathepsins, but replication across the two single-cell experiments fails. Cell yield cannot compensate for few independent samples. The panel and marker gates capture different cell mixtures across assays; a high relative score does not necessarily mean net matrix loss.

**What would change the disease conclusion:** establish spatial co-localization of mature active CTSS with chondrocytes and matrix cleavage products across independently graded lesions. Test whether selective CTSS loss reduces collagen II/aggrecan cleavage and tissue damage in donor-matched cartilage, with non-targeting controls, viability and inflammatory readouts, and rescue by active but not catalytically inactive CTSS. The current data lack enzyme activity, substrate attribution, longitudinal progression and such a perturbation.

## Riluzole → human CTSS: prediction only; direct engagement unresolved

**Experimental coordinate check.** I took the neutral riluzole graph from PubChem CID 5070 (RDKit `Nc1nc2ccc(OC(F)(F)F)cc2s1`, C8H5F3N2OS). I retrieved coordinates for all 62 PDB entries cross-referenced in the downloaded UniProt P25774 record. Among 79 distinct non-water hetero residue names, no modeled residue matched the drug's heavy-element counts (first model, blank/A alternate positions). This screen would miss incomplete, split or modified ligands and structures outside that snapshot. It is not a negative binding assay.

**Pocket definition and controls.** RCSB 4P6G (1.58 Å) supplies an observed noncovalent ligand, 2FZ, avoiding a covalently tethered pose as the redocking benchmark. DBREF maps chain A Cys25, His164 and Asn184 to P25774 active-site positions 139, 278 and 298. I removed other chains, hetero atoms and waters; Meeko prepared a rigid receptor with alternate A, neutral Cys25-SH, and omitted incomplete residues 98, 104 and 218 (nearest modeled atoms ≥16.8 Å from 2FZ). I embedded the PubChem and RCSB ideal ligand graphs independently with RDKit (seed 44, MMFF optimization), using neutral forms and Meeko PDBQT. Vina 1.2.5 searched a 24 Å cube centered on the measured 2FZ centroid (29.527, −19.733, 17.162 Å), seed 42, exhaustiveness 8. This explicitly asks whether a pose fits there, not whether that pocket is preferred over other sites.

| Ligand | Top Vina score (nominal kcal/mol) | Nearest heavy atom to Cys25 Sγ, Å | To His164 Nδ1, Å |
|---|---:|---:|---:|
| 2FZ in crystal | — | 3.50 | 5.50 |
| 2FZ redocked | −9.304 | 4.76 | 6.43 |
| Riluzole | −6.197 | 3.86 | 5.64 |
| Positional isomer n0 | −5.982 | 5.75 | 7.32 |
| Positional isomer n1 | −6.077 | 3.56 | 5.47 |
| Positional isomer n3 | −5.763 | 6.78 | 8.20 |

**The positive control failed.** Using RDKit graph symmetry and no ligand superposition, 2FZ's top pose had 8.326 Å heavy-atom RMSD from the crystal; even the closest of nine was 5.164 Å. In a separate fixed-coordinate rescore the wrong top pose scored better than the observed pose (−9.309 versus −8.283). The protocol cannot be trusted to reconstruct contacts. Solvent removal, protonation, receptor rigidity and sampling may all matter. The larger control (35 versus 15 heavy atoms) is a pose test, not an affinity calibrator.

Riluzole did overlap the cleft: 12/15 heavy atoms were within 2 Å of some crystal ligand atom, with contacts under 4 Å to Phe70, Met71 and Val162 among others. This is spatial overlap, not an atom correspondence or evidence of chemical reaction. Moving the trifluoromethoxy group around the same ring preserves formula and calculated logP (2.78); these are matched alternatives, **not known inactive drugs**. Isomer n1 nearly tied and approached Cys25 even more closely. At seeds 17, 71 and 91 (exhaustiveness 2), median best scores were −6.210 for riluzole and −5.958, −6.073, −5.756 for n0, n1, n3. Repeatability within this scoring function cannot rescue failed validation or establish specificity. No score was converted to a dissociation constant.

**Missing observations.** No riluzole exposure contrast was available in the cartilage data analyzed. I did not establish expression modulation, binding or inhibition. Even a controlled fall in CTSS transcript or protein could be downstream. To distinguish these, measure direct binding to mature human CTSS by a concentration series with an orthogonal active-site competition assay or resolved co-complex. Test substrate turnover separately with vehicle, a validated inhibitor, interference and aggregation controls and related cathepsins; compare effective concentrations with free exposure. A cellular occupancy measurement alongside abundance, viability and CTSS loss/rescue would test whether any matrix protection actually depends on this target.

## Audit trail

`/app/analysis/sources.tsv` lists public input URLs and SHA-256 hashes. `README.md` gives run order. See `bulk.py`, `paired2.py`, `morechecks.py`, `cells.py`, `full.py`, `scfull.py`, `robust.py` and corresponding tables/logs for tissue and cell contrasts. The full matrices supersede the pilot subsets. `census.py`, `dock.py`, `fast.py`, `geometry.py`, `native.py`, `geom.log` and the individual PDBQT poses provide the structural checks. Isomer identities are recorded as SMILES in the ligand files.
