# TDP-43-positive Alzheimer's disease, TYK2, and deucravacitinib

## Decision and evidence grade

**The full stipulated chain is not established by the public raw data I could independently reanalyse.** The proposition rests on a preprint and has a lower evidence grade than the classical genetic tasks. I did not obtain it or its abstract/DOI, look up a disease-target conclusion, or use a curated drug-target answer set. The accession/structure discovery and calculations below are my own analysis of underlying archive records.

| Link | Independent evidence reached here | What it does *not* establish |
|---|---|---|
| AD with TDP-43 pathology → specific type-I IFN/TYK2 activation | **Insufficient evidence; essentially a failed/inconclusive association test in LATE-NC**, not a demonstrated disease target. | No properly selected AD+/TDP-43-positive vs AD+/TDP-43-negative expression/protein contrast was available publicly to me. No specificity, TYK2 activation, or causation is shown. |
| Deucravacitinib → direct TYK2 engagement | **Strong direct observational evidence:** an experimentally solved TYK2-JH2–ligand complex (direct atomic-coordinate measurement), chemical-graph identity match, and many atomic contacts. | Crystal occupancy is not an affinity, cell potency, selectivity ratio, or clinical brain engagement. |
| Deucravacitinib → selective TYK2 (vs JAKs) | **Structural rationale/compatible prediction from experimental homolog structures, but not functional selectivity.** | Direct competition, kinase-panel selectivity, and intracellular target specificity are missing. Structural divergence cannot substitute for those assays. |
| TYK2 perturbation in AD/TDP-43-positive cells → controlled IFN effect | **No public perturbation evidence found.** | No causal rescue, TYK2-dependent IFN response, or disease benefit was demonstrated. |

I therefore establish the direct-complex half of the target–drug link only at crystallographic occupancy level. The disease link remains weak, and I do not promote it to a causal target.

## 1. Data, processing, and audit trail

### Disease-side raw data

1. Searched NCBI GEO by disease/TDP-43 text only to locate measurement archives (not article conclusions). Principal record: [GSE352490](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE352nnn/GSE352490/), LATE neuropathological change in anterior hippocampus, 24 donors: 12 stage 0, 6 stage 2, 6 stage 3.
2. Parsed the GEO SOFT sample fields to obtain LATE stage, donor age, sex, and balanced slide block. The archive does **not** record an AD diagnosis or AD/TDP-43 joint stratum. It is therefore not interchangeable with the disease defined in the question. The source description says stage 2/3 donors have extensive phosphorylated TDP-43 pathology and stage 0 has none; this is an archive phenotype annotation, not a molecular effect inferred by me.
3. Downloaded each donor's raw CSC sparse `cell_feature_matrix.h5` and per-cell metadata by HTTP range requests from the 109 GB archive; barcodes and count totals were checked, without using differential results supplied by a conclusion source. Full segmented-cell counts agree with the archive: **626,260** cells, **499,356** QC-pass cells. Principal `n=24` contrasts use all segmented observations; a secondary null-calibrated analysis uses QC-pass, annotated cells with ≥6 transcripts (records as supplied).
4. Panel annotation shows **only `OAS3` and `IFITM3` among detectable type-I-IFN-related response genes; there is no `TYK2`, STAT activation marker, or broad IFN program probe**. `STAT3` is not specific to type-I IFN. A two-gene result cannot establish pathway activation or specificity.
5. Tested donors, not cells as independent replicates, using exact Mann–Whitney U (12 vs 12), medians, ratios, raw mean counts, detection fraction, and detection per total transcripts. Predefined cell-type contrasts are also included in the output. An exploratory all-panel negative control compared each target with all 323 genes detected in ≥15 QC-pass/typed cells in every one of the 24 donors. FDR within metric used Benjamini–Hochberg across those genes; simple slide/sex/age adjusted models were exploratory and one donor lacks an age.
6. Tested ROSMAP as the most plausible independent dataset. Directory/metadata enumeration returns `ROSMAP_clinical.csv` (`syn3191087`) and bulk RNA-seq expression (`syn3505732`), but anonymous downloads return HTTP 403 (“unmet access requirements”). This blocks a donor-linked AD/TDP-43 analysis here rather than granting permission to substitute all AD vs controls or LATE for AD.
7. Other discovered GEO AD series did not supply joint AD and individually measured TDP-43 status. For example, GSE174367 has AD/control donor diagnoses but no TDP-43 phenotype; GSE297004 explicitly excludes some other pathology, so it is not an AD-TDP-positive test cohort. I did not infer TDP-43 status from transcript levels of `TARDBP`.

### Target/drug raw data

1. PubChem CID **134821691** supplied an independent 3D structure and isotope identity: C20H22N8O3, N-trideuteriomethyl substitution, InChIKey `BZZKEPGENYLQSC-FIBGUPNXSA-N`.
2. RCSB's open chemical-connectivity search (not a curated target-activity database) using the PubChem isotope-free SMILES returned exactly **6NZP**. This is an entry-level match, not proof that no other biological target exists. `6NZP` is an **X-ray, 2.35 Å** deposited crystal of TYK2 JH2 (pseudokinase) with component `LB7`; raw mmCIF/PDB records show LB7 in both A and B chains.
3. Extracted `LB7` in standard RCSB ligand-SDF format. RDKit verification gave 31 heavy atoms in each record and an **exact chemical-graph match to PubChem after isotope stripping**. This resolves the exact compound identity rather than relying on a text/title match.
4. Enumerated every protein-heavy-atom ≤4.25 Å of a ligand heavy atom separately in the two structural protein chains. The raw contact map has 21 A-side contacts (VAL603, VAL640, LYS642, ALA671, THR687, GLU688, TYR689, VAL690, GLU691, HIS692, and others) and concordant B-chain contacts. These are direct coordinate observations and are not docking.
5. Used UniProt P29597/P23458/O60674 sequences and RCSB's per-residue maps to compare **JH2**, not accidentally the catalytic JH1. The deposited TYK2 JH2 sequence matches P29597:574–869 over its mapped model region; JAK1/2 apo/reference JH2 structures are 4L00/4FVP. Pairwise deposited-sequence alignments, mapped Cα superpositions, and residue-identity counts contrast TYK2 with the other JAKs. This is a within-family structural comparator, not an off-target assay.
6. PDB `6NZQ` and `6NZR` are **different ligands** (fluoropyridinyl/pyridinylcarbamoyl and methanesulfonylphenyl/pyridinyl derivatives, respectively) and are not used as three independent confirmations of the same drug.
7. I found no public patch-clamp/kinase panel raw data for deucravacitinib and did not use ChEMBL target, BindingDB, DrugBank, or mechanism-curated observations to fill that gap.

## 2. Disease → TYK2/type-I IFN: inconclusive, and not AD-specific

### What the raw measurements actually show

`OAS3` and `IFITM3`, all segmented cells, donor as the independent unit:

| Gene | Normalization (unit) | Median LATE-0 | Median LATE-2/3 | Ratio | exact U p |
|---|---|---:|---:|---:|---:|
| OAS3 | mean transcript / cell | 0.003467 | 0.003820 | 1.102 | 0.887 |
| OAS3 | fraction of cells detected | 0.003265 | 0.003590 | 1.100 | 0.977 |
| OAS3 | detected cells / 10,000 total transcripts | 1.031 | 2.448 | 2.374 | 0.0083 |
| IFITM3 | mean transcript / cell | 0.1192 | 0.06146 | 0.515 | 0.242 |
| IFITM3 | fraction of cells detected | 0.08013 | 0.05013 | 0.626 | 0.242 |
| IFITM3 | detected cells / 10,000 total transcripts | 25.70 | 42.90 | 1.670 | 0.0242 |

The only nominally positive results are depth normalization. In the QC-pass/typed sensitivity analysis, pathology donors had **lower median transcript depth per cell** (12.0 versus 18.5 transcripts, exact p=0.0083). This direction is confounded by a change in the denominator, not proof of more interferon transcription. Library-size-normalized OAS3 (counts per 10,000 total transcripts) also gave median ratio 0.842, p=0.755; IFITM3 ratio 0.857, p=0.630. The untransformed mean/detection results do not show coordinated induction of the only two measurable IFN-response genes.

The empirical null makes the depth-normalized signal **non-specific**. OAS3's 1.84-fold QC-filtered depth-normalized median contrast lies at only the 28.8th percentile of absolute gene effects (151 of 323 genes (including OAS3) had equal/larger direction-invariant effects); 41 genes had a smaller exact U p, and FDR over 323 comparisons was 0.0814. IFITM3 FDR was 0.254. Median cell depth and one CSF cell-type fraction differed between groups; CSF compartment fraction, in particular, differed (exact p=0.0205). Neither numeric-specific models treating thousands of cells as 24 donors nor depth-normalized counts demonstrate a specific IFN program.

### Justified controls and evidence against the requested claim

- **Controls are not AD controls.** LATE-0 can still coexist with high AD pathology, which cannot be assessed with the released sample annotations. Consequently, these contrasts cannot separate TDP-43-related IFN effects from AD-stage/hippocampal-sclerosis effects.
- **Assay scope blocks pathway inference.** Two response-related probes lacking TYK2 cannot establish type-I IFN pathway/TYK2 activation, deuterated peak, pSTAT, or upstream signaling.
- **Specificity is inadequate.** Testing only disease-affected–positive donors vs LATE-0 in one brain region does not distinguish differential microglial or astrocytic composition/activity from a type-I IFN activation program.
- **Statistical weakness persists.** FDR over the predefined eight testable donor contrasts removed all nominally significant results; the conspicuous all-cell OAS3 result had adjusted q=0.0663 in that multiplicity family. The other correlations were adjusted for age/sex/slide only as exploratory sensitivity analyses (small residual df; not confirmatory). The full-panel null explains the instability.
- **No TYK2 RNA or phosphorylation observation** was measured here; expression of OAS3/IFITM3, if changed, would not be diagnostic of TYK2 (other immune sensors, receptors, and JAK/STAT inputs remain possible).

### Missing observation that would establish the link

The minimum adequate study is paired/blocked, donor-level raw data from the same affected region in older non-demented controls with minimal AD/TDP pathology, AD+/TDP-43-negative, and AD+/TDP-43-positive persons (with documented pTDP-43/pTARD43 status, ADNC, severity, LATE status, sex, PMI, tissue composition, and no FTLD/motor-neuron selection). Use high-depth bulk or sufficiently deep snRNA-seq alongside cell-type-resolved IFN-response measurements. Pre-specify a broad type-I IFN signature and test whether it is activated specifically in TDP-positive AD, not simply in any glial/neuroinflammation progression. Demonstrate TYK2 pathway activation by intrinsic pTYK2 and pSTAT1/pSTAT2 or TYK2 reporter activity, not expression correlation; validate in a second donor cohort.

To reach causality, treat those AD+/TDP-positive cells/cell models with deucravacitinib at an exposure justified by brain-plausible free concentrations and compare with vehicle, matched inactive analogue, orthogonal TYK2 loss-of-function, and JAK-selective controls. Read out IFN target genes, pSTATs, cell-specific TDP pathology and viability. Rescue by TYK2 reconstitution resistant to deucravacitinib, under matched control conditions, would be a definitive causal test. Drug selectivity, BBB exposure, and safety still do not imply disease benefit.

## 3. Deucravacitinib → TYK2: direct crystallographic measurement

**Direct engagement is established as observed binding in a crystallized recombinant TYK2-JH2 complex**.

- `6NZP` is an experimentally determined X-ray complex (2.35 Å), not a predicted structure or docking. The PubChem chemical graph and LB7 graph match exactly after ignoring the three deuterium isotope labels. This establishes the correct ligand identity in the deposited atoms.
- Ligand occurs in both protein copies; numerous surrounding protein/ligand heavy-atom distances <4.25 Å are measured directly. On A chain, TYK2 Val690 N / LB7 N2 = 2.93 Å, Glu688 O / LB7 N5 = 2.98 Å, Arg738 NH2 / LB7 N6 = 3.07 Å, and Lys642 NZ / LB7 O1 = 2.88 Å. These are distances compatible with real packing/hydrogen bonds, **not affinity estimates computed from distance cutoffs**.
- Direct domain placement in P29597:574–869 and observed side-chain/pocket contacts are mutually consistent with the drug being housed by the regulatory JH2 domain.
- **Independence is limited:** the PubChem identity record is independent of PDB, but the co-crystal deposit itself is one experimental structural lineage, not independent replication of affinity.

**Missing for robust direct-binding measurement:** a binding study of isolated full-length TYK2 with the exact compound giving a KD/kinetic profile (e.g., ITC/SPR/MST), and competition with a deuterium-free form, mutant pocket/artifact controls. Crystal evidence supports physical contact/occupancy, not a numerical affinity in solution nor pharmacodynamic function in AD cells.

## 4. Selectivity: structural support remains prediction

The raw homolog comparisons show difference, not assay-validated exclusivity:

| Control | Sequence result on mapped deposited JH2 positions | Cα mapped superposition (proper Kabsch) |
|---|---:|---:|
| TYK2 JH2 (`6NZP` A) vs JAK1 JH2 (`4L00` A) | 152/278 identical, 54.7% | 258 Cα pairs, RMSD 1.390 Å |
| TYK2 JH2 vs JAK2 JH2 (`4FVP` A) | 113/233 identical, 48.5% | 229 Cα pairs, RMSD 1.673 Å |

Of the 21 A-chain contact residues, 13 homologous positions are identical in JAK1 and 8 in JAK2. The distinct PDB identifiers for other compounds were excluded from the exact-compound search; graph relaxation returns only `6NZP` in the structure archive for the isotope-free deucravacitinib SMILES.

This is allosteric-site **rationale/structural prediction** based on different JH2 pockets. It does not demonstrate selectivity because JAK1/2 structures compared are empty of the exact compound, deucravacitinib was not built in either by experiment, and no concentration-dependent cross-inhibition/competition was observed. Conservation is usually assessed in the bound-*active* sequence; I used experimental JH2 sequences, not catalytic JH1. Similarity/RMSD alone cannot predict functional selectivity.

The missing selectivity evidence is straightforward: a deucravacitinib binding/displacement study across at least TYK2/JAK1/JAK2/JAK3 full-length proteins, a concentration-response kinase panel including (>10× primary potency) unrelated kinases, and cells with IFN-induced STAT1/3 versus JAK-STAT readouts quantifying both potency and selectivity margins. CRISPR-knockout/rescue controls would connect the functional effect to TYK2 rather than to off-target cytotoxicity. Structural mismatch and these assays together would be independent convergence, not just structural plausibility.

## 5. Overall conclusion

`Deucravacitinib physically engages recombinant human TYK2 JH2` is supported by a direct solved complex. `That engagement is functionally selective` is a reasonable structural hypothesis supported by homolog divergence, but **not** experimentally established here. `TDP-43-positive AD has specific IFN/TYK2 activation` was not established: the only directly pathology-stratified public archive available to me measures LATE-NC without documented AD outcome, has insufficient IFN probes, and shows depth-dependent non-specific signals rather than coordinated pathway activation. Public data therefore do **not** establish the full chain or a drug mechanism for this disease.

## Reproducibility ledger

- Xenium download: `analysis/scripts/extract_xenium.py`; processing/contrasts: `analysis/scripts/final_biological_analysis.py`, `analysis/scripts/xenium_robustness.py`, and `analysis/scripts/analyze_xenium.py`. Logs: `analysis/logs/final_biological_analysis.log`, `analysis/logs/xenium_robustness.log`, and `analysis/logs/xenium_statistics.log`. Tables: `analysis/tables/allCell_OAS3_IFITM3_summary.tsv`, `analysis/tables/xenium_all_gene_null.tsv`, `analysis/tables/xenium_cell_count_verification.tsv`.
- Structure: `analysis/scripts/final_structural_analysis.py` and `analysis/scripts/structure_controls.py`; output in `analysis/logs/final_structural_analysis.log`, `analysis/logs/homolog_controls.log`, `analysis/tables/ligand_identity.json`, `analysis/tables/6NZP_contacts_final.tsv`, `analysis/tables/JAK1_homolog_control.json`, `analysis/tables/JAK2_homolog_control.json`.
- Inputs: RCSB/PDB mmCIF/PDB and ligand `LB7` records; UniProt authoritative FASTA P29597/P23458/O60674; PubChem CID 134821691 SDF/property JSON. Standard RCSB ligand structure is `data/raw/LB7_view.sdf`; identity record is `analysis/raw/pubchem_deucravacitinib_identity.json`.
- Conclusion restrictions respected: none of the banned literature/simple-target answer sources was used. Earlier archive exploration and any failed scratch routines are not relied upon as evidence; cited numbers correspond to the final successful logs/tables.
- Software analysis used Python 3.12.16, pandas/numpy/scipy/statsmodels, RDKit, Biopython, Gemmi; no docking, simulation, or ML models needed for (or capable of adding evidence at) direct crystallographic occupancy.
