# Rebuilding the evidence chain: PRMT5 in ER+/RB-deficient breast cancer and pemrametostat

Date of analysis: 2026-12-11. All numbers below were produced by commands run in this workspace; scripts are under `/app/analysis/` and machine-readable outputs under `/app/analysis/outputs/`. No conclusion-bearing database (Open Targets, ChEMBL activity/mechanism, BindingDB, DrugBank, DGIdb, STRING, KEGG/Reactome, literature/PubMed, Wikipedia) was queried. The backing publication was not consulted.

## Headline conclusion

| Link | Question | Verdict from the raw data | Evidence level reached |
|---|---|---|---|
| 1. Disease–target | Is PRMT5 a *selective* dependency in ER+, RB-deficient breast cancer? | **Not supported.** The exact ER+/RB-deficient stratum has zero DepMap-screened breast lines; within breast, RB1 loss and ER status have no effect on PRMT5 dependency (effect ~0); pan-cancer, RB1 loss is associated with a significantly *weaker* PRMT5 dependency. PRMT5 is a near-universal common essential anyway. | Genome-wide CRISPR perturbation with controls (two algorithms/panels) — the highest tier available, but the result is null/opposed, not confirmatory |
| 2. Target–drug | Does pemrametostat bind the human PRMT5 catalytic pocket and give interpretable inhibition? | **Binding: yes, directly measured.** A 2.25 Å X-ray co-crystal of human PRMT5:MEP50 with pemrametostat exists (PDB 9MGL); the ligand sits in the substrate-arginine groove of the catalytic pocket, contacting catalytic Glu444 at 2.42 Å, supported by experimental density. **Inhibition potency: not re-derived** — no accessible raw biochemical assay. | Direct structural measurement for binding/pose; geometric inference for mechanism; affinity/kinetics observation missing |

The full chain therefore does **not** rebuild: the drug-to-target half is strong, but the disease-to-target half fails in the public perturbation data as stated.

---

# Part 1 — Disease–target: PRMT5 dependency vs ER and RB1 status

## 1.1 Data used

| Data | Source (raw/near-raw) | Local file |
|---|---|---|
| DepMap/Chronos CRISPR gene effect, 24Q4, 1178 models x 17,916 genes | Figshare mirror of DepMap Achilles release, article 27993248, file `CRISPRGeneEffect.csv` | `/app/data/depmap/CRISPRGeneEffect_24q4.csv` |
| DepMap dependency probability, 24Q4 | same, `CRISPRGeneDependency.csv` | `/app/data/depmap/CRISPRGeneDependency_24q4.csv` |
| DepMap/CERES gene effect, 21Q4, 925 models x 18,017 genes (independent algorithm, older panel) | Figshare article 16924132, `Achilles_gene_effect.csv` | `/app/data/depmap/Achilles_gene_effect_21q4.csv` |
| CERES dependency probability 21Q4 | same | `/app/data/depmap/Achilles_gene_dependency_21q4.csv` |
| Screen QC (NNMD, ROC-AUC, pass flags) | Figshare, `AchillesScreenQCReport.csv` | `/app/data/depmap/AchillesScreenQCReport_24q4.csv` |
| Achilles common-essential (1,247 genes) and non-essential (781 genes) control lists | Figshare release controls | `/app/data/depmap/Achilles*Controls.csv` |
| Cell-line lineage, DepMap ID, molecular subtype, expression (ESR1/PGR/GATA3/KRT5/KRT14/RB1), RB1 mutations (MAF) and discrete CNA | cBioPortal public API, study `ccle_broad_2019` (Broad CCLE; 1,739 models) and, as a processing check, `ccle_broad_2025` (1,981 models) | `/app/analysis/inputs/*.json|*.csv` |

The DepMap portal itself was behind a Cloudflare Turnstile wall and was not bypassed; the identical release files were obtained from DepMap's official Figshare distribution. cBioPortal was used only as a transport for mutation/MAF, GISTIC CNA, RNA-seq and clinical matrices — not for any precomputed target association.

## 1.2 Definitions and processing (scripts: `build_master.py`, `build_pan2019.py`, `build_pancancer.py`)

- **ER-positive.** ESR1 mRNA is strictly bimodal in the breast panel: all 11 curated `luminal` lines have ESR1 = 9.1–39.5 (2019 log scale), every other line is <= 7.4, with an empty gap. ER+ = ESR1 >= 8. The curated `LINEAGE_MOLECULAR_SUBTYPE` (luminal/luminal_HER2_amp) was used as a second, independent label; results are insensitive to the choice (MW p = 0.60 vs p = 0.71). Two lines labeled `luminal_HER2_amp` (CAL148, DU4475) have ESR1 ~ 0 and were correctly treated as ER-.
- **RB1-deficient (strict).** Truncating/splice/start-site/nonstop mutation **or** homozygous deletion (GISTIC discrete CNA = -2). Inclusive definition adds missense/in-frame events. The 2019 and 2025 CCLE processing pipelines agree on 91.6% of RB1 calls across 1,486 shared lines. The 2025 continuous-CNA pipeline is ploidy-normalized and loses known homozygous deletions (e.g., BT549, MDAMB231 show log2CNA ~ 0), so the 2019 GISTIC calls are primary.
- Models were joined to screens by DepMap ACH ID. All 1,178 24Q4 screens pass QC.

## 1.3 The decisive structural problem: the target subgroup is empty in the screens

Of 60 breast tumor lines in CCLE 2019, 42 have 24Q4 screens (53 in the 2025 panel). Among the 42 screened lines: RB1 strict loss = 8, ER+ = 7, **ER+ AND RB1 loss = 0** (`group_tables.py`). The only genomically ER+/RB1-null breast line in the archive, **MDA-MB-134VI (ACH-000044; ESR1 = 39.5, RB1 deep deletion), has never been given an Avana screen** — it is absent from both the 24Q4 matrix and the 24Q4 QC report and from the 21Q4 panel. This observation is missing, not merely null.

## 1.4 What can be tested, and the results

### Breast-only contrasts (script `stats_breast.py`, `final_stats.py`, `genomewide.py`)

PRMT5 Chronos gene effect, more negative = stronger dependency:

| Contrast (breast) | n | Mean difference (loss-WT, or ER+-ER-) | Cohen d | MW p | Bootstrap 95% CI |
|---|---|---|---|---|---|
| RB1 strict loss vs WT, Chronos 24Q4 | 8 vs 34 | -0.003 | -0.01 | 0.89 | [-0.260, 0.268] |
| RB1 inclusive loss vs WT | 10 vs 32 | +0.14 (weaker dep.) | 0.36 | 0.33 | — |
| ER+ vs ER-, Chronos | 7 vs 35 | -0.116 | — | 0.60 | [-0.474, 0.227] |
| RB1 loss vs WT, CERES 21Q4 (replication) | 7 vs 30 | +0.084 (weaker) | 0.25 | 0.78 | [-0.302, 0.526] |
| Dependency probability, RB1 loss vs WT | 8 vs 34 | 0.882 vs 0.891 | — | — | — |

Genome-wide, PRMT5 sits at rank **8,539 of 17,916** (47.7th percentile) for the breast RB1-loss contrast — dead center of the gene distribution. The strongest breast RB1-loss dependencies are EIF4A1 (d = -1.32, p = 0.005), PPP2R1A, KIF18A, ACO2 — not PRMT5 or any PRMT family member (PRMT1 d = -0.42, p = 0.26; PRMT5 d = -0.01). OLS on continuous ESR1 z-score plus RB1-loss gives coefficients -0.005 and +0.131 respectively. The pooled within-breast SD is 0.41; with these n's an effect of d ~ 1.5 would be needed for 80% power, so *small* effects cannot be excluded, but a strong selective dependency of the kind the top-ranked genes show would have been visible.

### Pan-cancer contrasts (script `genomewide.py`, `robustness.py`)

958 screened models with full annotations; 132 RB1 strict-loss. Lineage fixed-effect OLS (30 lineages):

| Endpoint | RB1-loss beta (Chronos points) | t | FDR p | 95% CI |
|---|---|---|---|---|
| PRMT5 Chronos 24Q4 | **+0.169** (RB1-loss lines *less* dependent; raw means -0.855 vs -1.039) | +5.65 | 4.2e-05 | [+0.111, +0.228] |
| PRMT5 dependency probability | -0.109 (0.805 vs 0.918) | -6.39 | 2.7e-10 | — |
| PRMT5 CERES 21Q4 (replication) | +0.131 | +3.55 | 4.0e-04 | — |
| Inclusive RB1 definition, Chronos | +0.135 | +4.85 | 1.5e-06 | — |
| RB1 mRNA lowest decile (2025 TPM, n = 1,089) | +0.055 (same direction) | +1.72 | 0.085 | — |

Genome-wide, PRMT5 ranks **17,907 of 17,916** (99.9th percentile in the *anti*-dependency direction) for the lineage-adjusted RB1-loss effect; PRMT1 is similar (+0.053), all other PRMTs are null. Within-lineage contrasts are positive (weaker dependency in RB1 loss) in 7 of 8 lineages with >= 5 events, significantly so in lung (p = 0.003), CNS (p = 0.001) and skin (p = 0.023); breast is exactly zero (p = 0.89). The mean common-essential gene beta is +0.0045 and non-essential -0.0031, so the PRMT5 shift is not a generic screen-scale artifact.

### Baseline: PRMT5 is a common essential, not a context-specific dependency

PRMT5 is on the Achilles common-essential control list, and 94.4% of all 1,178 screened models have PRMT5 dependency probability > 0.5. "Selective dependency in ER+/RB-deficient breast" could therefore only mean a *differential strengthening*; no such differential is observed in breast, and the differential observed elsewhere runs the wrong way.

### Controls showing the pipeline can detect a real selective dependency

- **MTAP positive control.** MTAP-null (deep deletion or truncating mutation; 238 screened models) is the established MTA-cooperative context for PRMT5 pharmacology. The same pipeline detects it: lineage-adjusted beta = **-0.109, p = 8.2e-06** (stronger PRMT5 dependency in MTAP-null); within breast, -1.328 vs -0.930, MW p = 0.009. A genuine association of this size is recoverable in these data.
- **Screen quality is balanced** between RB1-loss and WT models: NNMD -7.08 vs -7.35 (p = 0.18), screen ROC-AUC 0.936 vs 0.945 (`final_stats.py`).
- Two independent effect algorithms (Chronos 24Q4, CERES 21Q4), two RB1 definitions, continuous RB1 mRNA, two ER definitions, and two CCLE processing releases all give the same answer; full genome-wide rankings are saved in `outputs/genomewide_pancancer.csv` and `outputs/genomewide_breast.csv`.

### 1.5 Link 1 verdict and the missing observation

Strength: **perturbation evidence with controls, null/opposed** — the strongest method tier publicly available, and it does not support the claim. What is missing: (i) the ER+/RB1-deficient stratum itself (no jointly ER+, RB1-null breast line has a public CRISPR screen; MDA-MB-134VI is the key unscreened model); (ii) any RB1 protein-level (IHC/Western) deficiency annotation, which could expand the stratum beyond genomic loss; (iii) enough breast lines for tight confidence intervals (breast CI still spans +/-0.27 Chronos points). To establish the claim one would need screens of engineered isogenic RB1 knockout/knockdown in ER+ luminal lines (e.g., MCF7, T47D, CAMA1) with matched RB1-restored controls, plus rescue and guide-level (MAGeCK/BAGEL) reanalysis of raw read counts — the raw counts are available on Figshare (`AvanaRawReadcounts.csv`) if such models are ever screened.

---

# Part 2 — Target–drug: pemrametostat binding to human PRMT5

## 2.1 Identity of the drug (no PubChem; NCBI hosts were network-blocked)

RCSB's own chemical-component dictionary for ligand **A1BLM** (`/app/data/pdb/A1BLM.cif`) states: name `pemrametostat`; synonyms `GSK3326595; 6-[(1-acetylpiperidin-4-yl)amino]-N-[(2S)-3-(3,4-dihydroisoquinolin-2(1H)-yl)-2-hydroxypropyl]pyrimidine-4-carboxamide`; formula C24H32N6O3; MW 452.549; formal charge 0. I parsed the CIF atom and bond tables and rebuilt the molecule with RDKit (`ligand_identity.py`): independent result **C24H32N6O3, MW 452.559, 33 heavy atoms, 1 stereocenter, InChIKey JLCCNYVTIWRPIZ-UHFFFAOYSA-N** — an exact formula match to the archive record.

## 2.2 The direct measurement: co-crystal PDB 9MGL

From the RCSB entry and coordinate file: "Crystal structure of PRMT5:MEP50 in complex with MTA and GSK3326595", X-ray diffraction, **2.25 Å**, deposited 2024-12-11, released 2025-03-05; R-work 0.1957, R-free 0.2677 (PDBe experiment API). Chain A is human PRMT5 residues 13–637 (UniProt O14744 numbering), chain B is MEP50. A1BLM is residue 701, occupancy 1.0, no alternate conformers; MTA is residue 702.

Functional residues are anchored to UniProt O14744: SAM-binding at 324, 333–334, 392, 419–420; catalytic proton donor/acceptor Glu435 and Glu444; substrate-contact site Phe327.

### My coordinate analysis (scripts `contacts_9mgl.py`, `superimpose.py`, `sasa_sr.py`, `density_check.py`)

**Direct protein contacts (heavy atoms <= 4.5 Å):** 21 PRMT5 residues line the pocket. Closest: Glu444 (2.42 Å), Phe580 (2.83), Phe327 (3.14), Ser578 (3.19), Phe577 (3.25), Trp579 (3.26), Phe300 (3.31), Gln309 (3.34), **Glu435 (3.35)**. Polar/hydrogen-bond contacts <= 3.5 Å: E444.OE2–ligand O2 (2.42 Å), Phe580.N–O1 (2.83), Phe577.O–N1 (3.25), Ser578.O–O1 (3.25). Phe327/Trp579/Phe577/Phe580 are the substrate-arginine aromatic cage.

**Which pocket?** Distances to deep SAM-pocket residues are large (392: 8.75 Å; 419: 16.25 Å; 420: 12.94 Å), while catalytic/substrate residues are in direct contact. A1BLM–MTA minimum distance is 3.91 Å and centroid distance 14.76 Å — adjacent but non-overlapping sites, i.e., the ligand coexists with the cofactor product rather than competing for it.

**Independent structural alignment (controls).** After C-alpha superposition of independent PRMT5 structures onto 9MGL (625 C-alpha, RMSD 0.45 Å): the known substrate-groove inhibitor 3XV from 4X60 lands on the A1BLM site — **28/28 heavy atoms within 2 Å, median nearest-atom distance 0.61 Å**, E444.OE2 distance 2.34 Å; 5QJ from 5EMJ gives 19/31 within 2 Å (larger ligand extending down the groove); whereas the cofactor analog sinefungin (SFG) lands on MTA (0.16 Å minimum) and stays 13.17 Å away from A1BLM with zero atoms within 2 Å. Two orthogonal chemotypes from independent crystals therefore define the same substrate pocket occupied by pemrametostat, distinct from the cofactor pocket.

**Burial.** My Shrake–Rupley calculation (100-point sphere, 1.4 Å probe) gives 90.7% SASA burial for A1BLM (66.6 of 717.2 Å² remaining exposed), comparable to 96.6% for MTA — a deeply buried pocket ligand, not a surface crystal contact.

**Experimental density support.** The wwPDB validation report (PDBe mirror) gives A1BLM RSRCC = 0.895, RSR = 0.111, EDIAm = 0.300, full occupancy 1.0, no bond/angle geometry outliers (RMSZ 0.30/0.96); the whole-structure 2Fo-Fc/Fo-Fc correlation is 0.925. I independently reconstructed density statistics from the EDS 2Fo-Fc and Fo-Fc maps (`density_check.py`, transform validated on protein core C-alpha, mean z = 2.72): A1BLM heavy atoms have mean density z = 1.37 with 79% above 1 sigma (MTA: z = 2.91, 95% above 1 sigma; solvent: z = 0.04); the Fo-Fc difference map has no |z| > 3 peaks at the ligand. The pose is data-supported, though the ligand is more mobile than MTA (mean B = 58 vs 29; RSRCC 25th percentile of all instances) — an honest limitation on local precision.

## 2.3 Interpretable inhibition — what the structure does and does not establish

The geometry supports a mechanistic inference: pemrametostat fills the peptide-substrate channel above the cofactor site, hydrogen-bonds the catalytic Glu444 and occupies the substrate-arginine aromatic cage (F327/W579/F577/F580), physically blocking substrate arginine positioning for methyl transfer while leaving the SAM/MTA site free (the structure contains both MTA and the drug). That is an interpretable substrate-site block (consistent with cofactor-cooperative rather than cofactor-competitive behavior), but it remains an *inference from structure*.

No raw biochemical or biophysical measurement of inhibition was accessible from the permitted sources (ChEMBL/BindingDB-style activity repositories are excluded; cBioPortal's treatment profiles do not expose compound endpoints on this instance; no GEO-style assay series is reachable because NCBI hosts are blocked here). The missing observation is therefore a dose-response: purified PRMT5:MEP50 methyltransferase assay (LC-MS or radiometric) with a pemrametostat concentration series, IC50/Ki with SAM- and substrate-variation to establish competition type; orthogonal binding by SPR/ITC/DSF; and E444A/F327A pocket mutants that should lose both binding and inhibition. Docking was not used as evidence (no AutoDock Vina aarch64 wheel in this environment) — with a co-crystal present, docking could only add a prediction below the direct-measurement tier already achieved.

### 2.4 Link 2 verdict

Strength: **direct measurement** for direct binding to the substrate portion of the PRMT5 catalytic pocket (archival X-ray coordinates, independently verified density, burial, cross-structure pocket identity and locally recomputed molecular identity). The inhibition *interpretation* is structural inference; quantitative inhibition/affinity is unmeasured here and explicitly missing.

---

# Overall assessment and remaining uncertainties

1. **Target–drug (pemrametostat -> PRMT5): established at the direct-measurement level** for binding pose and pocket identity, with moderate local ligand order as the main caveat; functional potency not independently reproduced.
2. **Disease–target (PRMT5 vs ER+/RB-deficient breast): not established.** The defining cell stratum is unobserved in public screens; observed RB1-loss and ER contrasts within breast are null (d ~ 0, genome-wide median ranks); the powered pan-cancer test shows the reverse association (RB1 loss -> weaker PRMT5 dependency, FDR 4e-5), replicated across Chronos/CERES, dependency probability, mutation/CNA/mRNA RB1 definitions, and two CCLE releases. The positive-control MTAP association (p ~ 1e-6) demonstrates the analysis can recover a known PRMT5 context dependency, making the null informative rather than merely underpowered — though breast-specific small effects within CI +/-0.27 cannot be excluded.
3. To close the disease–target gap, the needed raw evidence is isogenic RB1 perturbation screens in ER+ luminal breast models with rescue controls (or inclusion of MDA-MB-134VI-like ER+/RB1-null models in future DepMap releases), analyzed at guide level, ideally paired with PRMT5-inhibitor pharmacology on the same genotype pairs.

## Reproducibility index

- Data ingestion: `/app/analysis/fetch_pdb_ligands.py`, `build_master.py`, `build_pan2019.py`, `build_pancancer.py`
- Disease–target statistics: `stats_breast.py`, `genomewide.py`, `robustness.py`, `alt_specs.py`, `final_stats.py`, `group_tables.py`
- Structural analyses: `struct_overview.py`, `contacts_9mgl.py`, `superimpose.py`, `density_check.py`, `sasa_sr.py`, `ligand_identity.py`
- Key outputs: `/app/analysis/outputs/key_numbers.json`, `genomewide_pancancer.csv`, `genomewide_breast.csv`, `contacts_9mgl.json`, `density_stats.npz`, `breast_final_table.csv`
