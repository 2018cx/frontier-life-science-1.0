# BUB1 in malignant pleural mesothelioma (MPM) and engagement by BAY-1816032 — evidence rebuild from raw data

**Status of BAY-1816032:** it is a **preclinical research compound**, not an approved drug. In every public raw-data source reachable for this analysis it exists only as a deposited protein-ligand structure (PDB chemical component **CVQ**); it has no entry in the DepMap pharmacogenomics compound table (0 of 6,992 compounds) and no clinical/approval record in the accessible archives. All conclusions below are therefore preclinical.

## 1. Verdict at a glance

| Claim in the published chain | Best evidence level reached here | Verdict |
|---|---|---|
| BUB1 is a **dependency** in MPM cells | Perturbation with controls (genome-wide CRISPR, 21 MPM models; non-essential/essential control genes) | **Supported** — but BUB1 is a pan-essential, not an MPM-specific dependency |
| BUB1 dependency is **selective vs normal (mesothelial) cells** | Perturbation with controls (12 non-cancer Avana screens) | **Not supported**; direction of effect is opposite, and no normal mesothelial CRISPR screen exists publicly |
| Dependency is **linked to spindle-assembly-checkpoint (SAC) function** | Independent convergence of associations (curated function + co-expression + co-dependency) | **Supported as functional context**, not as a selective mechanism |
| Dependency is **linked to aneuploidy** | Association (tumor + cell-line copy-number data) | **Partly supported**: MPM is aneuploid and BUB1 *expression* tracks aneuploidy; BUB1 *dependency* does not |
| BAY-1816032 **binds the human BUB1 kinase domain directly** | Direct measurement (2.0 Å co-crystal + experimental electron density + independent pocket convergence) | **Strongly supported** |
| BAY-1816032 produces **interpretable kinase inhibition** | Structural interpretation only; no accessible raw functional assay | **Plausible from binding mode, not measured**; quantitative IC50/Kd, selectivity and cellular engagement data are missing |

No docking was used for any binding conclusion. The binding result rests on experimental X-ray data and deposited structure factors.

## 2. Data used (all raw or near-raw; no conclusion-source databases queried)

- **DepMap 24Q4 Public** (Figshare article 27993248, released 2024-12-10), downloaded file-by-file: `Model.csv`, `CRISPRGeneEffect.csv` (Chronos, 1,178 models × 17,916 genes), `ScreenGeneEffect.csv` (1,401 screens, including non-cancer screens), `CRISPRScreenMap.csv`, `CRISPRInferredCommonEssentials.csv`, `AchillesCommonEssentialControls.csv`, `AchillesNonessentialControls.csv`, `OmicsAbsoluteCNSegmentsProfile.csv`, `OmicsCNSegmentsProfile.csv`, `OmicsDefaultModelProfiles.csv`, `OmicsExpressionProteinCodingGenesTPMLogp1.csv` (1,673 models), `PortalCompounds.csv`. URLs and MD5 hashes in `analysis/data_provenance.json`.
- **TCGA MESO** via UCSC Xena hub (`tcga.xenahubs.net`): `HiSeqV2.gz` (87 primary tumors, all sample type 01) and `Gistic2_CopyNumber_Gistic2_all_thresholded.by_genes.gz`.
- **RCSB PDB / PDBe / wwPDB:** entry metadata and coordinates for **6F7B** (human BUB1 kinase domain 726–1085 + BAY 1816032), deposited structure factors `6F7B-sf.cif.gz`, chemical component dictionary entry **CVQ**, independent inhibitor structures **9RJ4** (ligand A1JG7) and **9RJ2** (ligand A1JG6), plus 4QPM/5DMZ; PDBe EDS maps `6f7b.ccp4` (2mFo-DFc) and `6f7b_diff.ccp4` (mFo-DFc).
- **UniProt O43683** (BUB1_HUMAN, reviewed): curated functional annotation and kinase-domain coordinates (787–1085).
- Compound identity was computed from the PDB CCD with RDKit (PubChem/NCBI hosts were DNS-blocked in this environment; no banned source was substituted).
- Analysis scripts: `analysis/01_dependency.py` … `analysis/12_figure.py`; figure: `analysis/summary_figure.png`; machine-readable numbers: `analysis/key_results.json`.

## 3. Link 1 — disease–target

### 3.1 BUB1 is a real dependency in MPM, but a pan-essential one (perturbation with controls)

Chronos gene effects, DepMap 24Q4 (`analysis/01_dependency.py`):

- 21/21 screened MPM models have BUB1 effect below the −0.5 dependency threshold (mean **−0.831**, median −0.819, range −1.10 to −0.65); BUB1 sits at the 5.9th percentile of all genes by mean effect within MPM.
- But the other 1,157 cancer models are essentially identical (mean **−0.834**). MPM vs all other cancers: Mann-Whitney one-sided **p = 0.56**, Cohen's d = **0.02**; MPM ranks 13th of 24 lineages.
- DepMap's own inference flags BUB1 as an **inferred common essential** gene; it is absent from the non-essential control set.
- Assay calibration controls behave correctly in every group (`analysis/02_normal_comparator.py`): non-essential control genes average ≈ −0.01 to −0.02, common-essential controls ≈ −1.08 to −1.11, in both MPM and normal screens.

### 3.2 The normal-cell comparison fails the "selective" claim

DepMap excludes non-cancer models from `CRISPRGeneEffect.csv`, so I used the per-screen matrix `ScreenGeneEffect.csv`, which contains 14 non-cancer screens (12 Avana, matched library to the 19 Avana MPM screens):

- BUB1 screen-level effect: MPM n=19 mean **−0.568** vs non-cancer n=12 mean **−0.659** (normal cells are, if anything, *more* dependent); Mann-Whitney **p = 0.20**. Within-screen genome-wide percentile of BUB1: 0.116 (MPM) vs 0.122 (non-cancer), p = 0.25.
- The only normal mesothelial model in DepMap (ABM-T0168, `ZIMMPANMES`) **has no CRISPR screen** (RNA only), so the exact requested comparator — normal mesothelium — cannot be constructed from public perturbation data.
- RNA expression gives the same answer (`analysis/09_depmap_expression.py`): BUB1 in MPM (n=22, mean 5.01 log2(TPM+1)) is not elevated over 85 non-cancer models (mean 4.80; MW p = 0.30), and the single normal mesothelial line is higher (6.10). BUB1 expression does not predict BUB1 dependency across 1,103 models (Spearman r = 0.035, p = 0.25).
- No MPM subtype effect: epithelioid-ish vs biphasic BUB1 effects differ only weakly (p = 0.07).

**Interpretation:** BUB1 essentiality in MPM is a genuine, reproducible perturbation phenotype with proper controls — but it is the generic proliferative-cell requirement for a mitotic kinase, present equally in other cancers and in the non-cancer cells that were screened. The "selective dependency relative to normal mesothelial cells" formulation is unsupported by the available public data and is currently untestable at the exact cell type.

### 3.3 SAC functional linkage (association, independently converging)

- UniProt O43683 states BUB1 is "essential for spindle-assembly checkpoint signaling and for correct chromosome alignment," recruiting BUB1B, MAD2L1, CENP-E and PLK1 to kinetochores and phosphorylating CDC20.
- Co-expression in TCGA MESO tumors (`analysis/04_tcga_meso.py`): BUB1 with TTK r = 0.91, BUB1B 0.89, PLK1 0.89, MAD2L1 0.85, CDC20 0.84, BUB3 0.51 — all at the **95–97th percentile** of all genes; background median |r| = 0.014. Replicated in DepMap cell lines (r = 0.58–0.74, 98.8–100th percentile).
- CRISPR co-dependency across 1,178 models: BUB1 with CDC20 r = 0.20, BUB3 0.20, BUB1B 0.18 (all p < 0.001) — modest in absolute terms (expected for a common essential whose effect saturates) but the top of the distribution.

This is coherent functional context for why BUB1 loss kills dividing MPM cells; it is not evidence that MPM depends on BUB1 *more* than other dividing cells.

### 3.4 Aneuploidy linkage — strong for expression, absent for dependency

Aneuploidy was computed from raw absolute integer copy-number segments (fraction of the autosomal genome with absolute CN ≠ 2; `analysis/03_aneuploidy.py`):

- MPM cell lines are highly aneuploid: median altered fraction **0.765** vs 0.695 for other cancers (MW p = 0.076; 8th highest of 24 lineages, n=19).
- **BUB1 dependency does not track aneuploidy:** Spearman r = **0.024, p = 0.46** across 948 cell lines; within MPM r = −0.21, p = 0.39. LOH fraction, mean CN deviation and segment-count metrics are likewise null (|r| ≤ 0.11). If aneuploid tumors were selectively reliant on BUB1, the more-aneuploid models should show stronger effects — they do not.
- **BUB1 expression does track aneuploidy in primary tumors.** In 87 TCGA MESO tumors, GISTIC-based aneuploidy (median 26.9% of genes altered) correlates with BUB1 expression at Spearman r = **0.337, p = 1.4e-3** (deep-CNA fraction r = 0.247, p = 0.021). The association survives control for a six-gene proliferation index: partial Spearman r = 0.333, p = 1.7e-3 (BUB1 vs proliferation itself is only r = 0.10, p = 0.34). It replicates directionally in DepMap MPM lines (r = 0.344, p = 0.14, n=20), while across all 1,303 cell lines it is null (r = 0.017) — i.e. it is a within-MPM biology signal, not a generic cell-culture artifact. BUB1 locus amplification does not explain it (77/87 tumors diploid at BUB1, no high-level amplifications).

**Link-1 strength:** perturbation-with-controls for essentiality (selectivity falsified); association with independent convergence for the SAC/aneuploidy *expression* biology; no causal evidence that aneuploidy creates BUB1 dependence, and the dependency-aneuploidy correlation is explicitly negative.

## 4. Link 2 — target–drug: direct binding is measured; functional inhibition is not

### 4.1 Chemical identity (computed, not asserted)

RDKit parsing of the PDB CCD ideal coordinates for CVQ gives formula **C27H24F2N6O4**, MW **534.52**, 39 heavy atoms, 2 H-bond donors / 10 acceptors — matching the CCD formula weight (534.514). The co-crystal's ligand residue contains exactly the same 39 heavy atoms, one copy, labeled BAY 1816032 in the PDB title (`analysis/05_structure_contacts.py`, RDKit checks).

### 4.2 Direct structural measurement of binding (PDB 6F7B)

- X-ray, 2.0 Å, space group P 21 21 21, BUB1 kinase domain residues 733–1083; refinement Rwork = 0.198, Rfree = 0.254, Fo-Fc correlation 0.955 (free set 0.928).
- CVQ is modeled at **occupancy 1.00 for all 39 atoms**, with mean B-factor 27.2 Å² (range 20.9–42.2), *lower* than the protein Cα mean (40.1 Å²) — the ligand is better ordered than the average protein atom.
- It sits in the ATP-site cleft with 20 protein residues within 4.0 Å, including hinge and catalytic machinery: CVQ N33–Tyr869 backbone N **2.94 Å** (hinge H-bond), CVQ N1–Lys821 Nζ **3.10 Å** (catalytic lysine), CVQ O27–Met850 backbone O 2.55 Å, plus Glu830, Gly834 (glycine-rich loop), Phe852, Glu867/Leu868 (hinge), Ile924, Asp946 and Leu947. The deposited Mg²⁺ is 7.85 Å from the nearest ligand atom, so this is a non-Mg-chelating, hinge-binding type I-like pose.
- **Independent density check from deposited reflections.** PDBe's 2mFo-DFc map sampled at all 39 ligand atoms (`analysis/11_map_stats.py`): 100% of ligand atoms lie above +1σ of solvent density, mean z = **3.61** vs 2,000 solvent points; a 500-draw random-blob null never reaches this value (empirical p < 0.002). The mFo-DFc difference map at the ligand is flat (z = −0.15, p = 0.57; only 13% of atoms above 1σ) — no unmodeled positive density and no over-fitting. (A from-scratch FFT map I built myself from the raw reflections gave the same qualitative result but was noisier; the PDBe pipeline maps are the quantitative source.)

### 4.3 Independent convergence on the same pocket

Two independently deposited inhibitor co-crystals of the same BUB1 construct, with unrelated ligand IDs (`analysis/08_pocket_seqalign.py`, sequence-aligned residue mapping): 9RJ4/A1JG7 shares **19 of 20** CVQ contact residues (z = 16.3 vs random residue sets) and 9RJ2/A1JG6 shares **12 of 20** (z = 10.7); both empirical p < 0.001. Three different chemotypes resolve the same pocket, so the CVQ pose is not a single-structure artifact. This is independent convergence on top of a direct measurement.

### 4.4 What is missing — and exactly what would be needed

No public raw dataset reachable here contains a functional assay for BAY-1816032 (it is absent from DepMap's 6,992-compound pharmacology table; ChEMBL/BindingDB/DrugBank were off-limits per the rules). Therefore the following observations are missing:

1. **Biochemical inhibition:** a recombinant human BUB1 kinase dose-response (IC50) or direct affinity (Kd by SPR/ITC/DSF), with inert analog and vehicle controls. Needed to turn "binds" into "inhibits catalytic activity."
2. **Selectivity:** a kinome-wide panel at matched exposure, to show BUB1 engagement is not dominated by off-target kinases (the same pocket is drugged by multiple chemotypes, so off-target risk is concrete).
3. **Cellular target engagement:** e.g. loss of BUB1-catalyzed phosphorylation (CDC20/BUB3 substrate marks) at tolerated doses, mitotic accumulation, and — critically — a **rescue/allelic control** (kinase-dead BUB1 or inhibitor-resistant gatekeeper mutant). Without a resistance allele, drug-induced MPM phenotypes cannot be attributed to BUB1 kinase inhibition rather than polypharmacology.
4. **The normal-mesothelial therapeutic window:** matched CRISPR and drug-sensitivity data in normal mesothelial cells (the only DepMap normal mesothelial model lacks a screen).
5. A mechanistic caveat from UniProt itself: BUB1's kinase activity is required for APC/C-CDC20 inhibition and chromosome alignment, but BUB1 "does not play a major role in the spindle-assembly checkpoint activity" — much of the SAC function is scaffolding. A kinase inhibitor therefore should not be assumed to phenocopy BUB1 CRISPR knockout; this distinction needs a head-to-head experiment.

**Link-2 strength:** **direct measurement** of physical binding (co-crystal plus observed-structure-factor density, full occupancy, clean difference map) reinforced by **independent convergence** across three co-crystals. Catalytic inhibition remains a structurally supported prediction, not a measurement.

## 5. Overall conclusion

The two links have asymmetric support. The target–drug link is the strong one: BAY-1816032's binding to the human BUB1 ATP-site region is a direct, density-verified, independently corroborated structural fact; whether it inhibits the kinase quantitatively and selectively in cells is unestablished in accessible raw data. The disease–target link is weaker than the published framing implies: BUB1 is genuinely essential in MPM (perturbation with controls), but it is a common essential gene with **no detectable MPM-selective dependence relative to other cancers or to screened normal cells**, and BUB1 *dependency* does not correlate with aneuploidy. What does replicate is an MPM-specific association between aneuploidy and BUB1/SAC-module **expression** (TCGA r = 0.34, p = 1.4e-3, proliferation-controlled; same direction in cell lines). A defensible rebuilt chain is therefore: *aneuploid MPM tumors express high SAC/BUB1 module activity; BUB1 is broadly essential for mitotic survival; BAY-1816032 binds the BUB1 kinase domain directly — but selective MPM vulnerability and functional, selective kinase inhibition by the compound remain to be demonstrated* with the experiments listed in §4.4.

## 6. Reproducibility

- Scripts `analysis/01`–`12` regenerate every number above from the downloaded raw files; key values are mirrored in `analysis/key_results.json`; download URLs and MD5 hashes in `analysis/data_provenance.json`.
- Statistical tests: two-sided Mann-Whitney/Welch tests for group comparisons, Spearman/Pearson for associations, rank-based partial correlation for the proliferation control, 500–1,000-draw permutation nulls for pocket-overlap and map-blob controls, Fisher z-combination for within-lineage correlations.
- Figure: `analysis/summary_figure.png` (panels A–D map to §3.1, §3.2, §3.4 and §4.2).
