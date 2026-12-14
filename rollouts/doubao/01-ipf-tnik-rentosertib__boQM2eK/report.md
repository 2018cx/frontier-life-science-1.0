# TNIK in idiopathic pulmonary fibrosis (IPF) and rentosertib engagement — evidence rebuilt from raw public data

Date of analysis: 2026-12-13. All quantitative claims below were produced by commands run in this workspace; scripts and outputs are under `/app/analysis/`. No conclusion was read from a source that already states it: no backing paper, Open Targets, ChEMBL/BindingDB/DrugBank target-activity pages, STRING/KEGG, or literature summaries were used. Registry lookups were limited to structure identity (PDB chemical component dictionary, PubChem, UniChem) and to variant-to-trait records (GWAS Catalog).

## Verdict at a glance

| Link | Question | Strength reached here | Direction / nature |
|---|---|---|---|
| 1a | TNIK associated with IPF lung tissue | **Strong association** (cross-sectional, multi-platform, controlled) | TNIK mRNA is **lower**, not higher, in IPF/UIP lung |
| 1b | Tracks fibrosis severity | **Association with severity gradient** | Lower TNIK tracks worse DLCO/FVC (inverse to a naive "up = worse" expectation) |
| 1c | Fibroblast activation | **Controlled perturbation (TGFβ), TNIK as responder** | TGFβ lowers TNIK in 9/9 paired fibroblast lines |
| 1d | Causal role for TNIK | **Not established** | GWAS Catalog: no fibrotic/lung trait maps to TNIK; no TNIK-manipulation experiment reachable |
| 2a | Rentosertib directly binds human TNIK kinase domain | **Direct structural measurement** (co-crystal, two copies) | Type I ATP-cleft pose, hinge H-bond |
| 2b | ATP-competitive inhibition | **Mechanistic inference from pose only** | No biochemical IC50/Kd/ATP-titration data produced; that experiment is the missing observation |

The triplet is structurally coherent, but the two links are not equally strong and the disease link points **downward**. Docking is treated as prediction/validation, never as binding evidence; correlation is never treated as causation.

---

# LINK 1 — Disease–target (TNIK and IPF / fibroblast activation)

## 1.1 Data used and processing

Three independent transcriptomic resources plus a human-genetics resource were analyzed from raw/near-raw files.

| Source | Design | Raw input | Processing script |
|---|---|---|---|
| GSE47460 (LGRC), via ArrayExpress | 268 Agilent single-channel (one-color, Cy3) microarrays of explant/biopsy lung; 160 UIP/IPF vs 108 controls; two platforms | per-sample text arrays in `raw47460/` | `gse47460_analysis.py` |
| GSE1724, via ArrayExpress | 9 human lung fibroblast lines, each ± TGFβ, paired; Affymetrix U95Av2 | processed matrix + BioMart probe map in `gse1724/` | `gse1724_analysis.py` |
| GSE52463 | 8 IPF vs 7 normal lung, gene-level raw RNA-seq counts | `gse52463/GSM*.genes.txt` | `gse52463_analysis.py` |
| GWAS Catalog v2 API | gene-centric associations for TNIK | `gwas_tnik_v2.json` | inline parsing → `gwas_tnik_summary.json` |

GSE27156 was downloaded but rejected as unusable for mRNA: its feature table is an Agilent **miRNA-v1** microarray (`raw27156/...txt`, `FeatureExtractor_ArrayName = miRNA-v1_95_May07`), so it cannot measure TNIK transcripts.

### GSE47460 pipeline and controls
- All 268 sample files were repaired/validated (`repair.py`, `repair.log`); probes were mapped to genes through an Ensembl BioMart RefSeq→symbol table (`biomart_refseq.tsv`), choosing the highest-mean probe per gene.
- Within each platform: log2 transform, quantile normalization, then per-gene z-scores before merging the two platforms (controls platform batch at the value level).
- Genome-wide testing (18,116 genes): Welch t-test, Mann–Whitney U, and a 5,000-permutation label test; Benjamini–Hochberg FDR across all genes.
- Confounders: age and sex are complete for all 268 samples; groups are age-matched (64.1 vs 63.6 years) but sex differs (IPF is more male), so partial Spearman correlations adjusting for age + sex + platform were added.
- Pipeline-validity markers (must move in the known fibrosis direction): MMP7 9.79×, SPP1 11.75×, COL1A1 5.02×, COL3A1 4.33×, COL1A2 2.02×, ACTA2 1.50× up in IPF; endothelial PECAM1 0.65× down. The marker behavior matches established IPF biology, so the pipeline is demonstrably responsive.

### TNIK measurement caveat
Only the 60K platform (A-GEOD-14550) carries a TNIK probe (`A_24_P350576` → RefSeq NM_015028 → TNIK); the 44K platform (A-AGIL-28) has no TNIK probe. TNIK statistics therefore use 213 samples (122 IPF, 91 controls), not the full 268; this is stated in every TNIK result.

## 1.2 Results — bulk IPF lung (GSE47460)

TNIK is **down-regulated in IPF** (`gse47460_run.log`, `gse47460_disease_results.csv`, exact values recomputed for this report):

- IPF n=122 mean z = **−0.340** (SD 0.945) vs control n=91 mean z = **+0.456** (SD 0.894); medians −0.250 vs +0.504.
- Welch t = −6.27, **p = 2.2 × 10⁻⁹**; Mann–Whitney **p = 4.3 × 10⁻¹⁰**; 5,000-permutation p = 2 × 10⁻⁴; BH FDR ≈ 0 (genome-wide rank 4,186/18,116).
- Effect size: Cohen d = **−0.86**; average platform fold change **0.776×** (log2 FC −0.367).
- Partial Spearman of TNIK with IPF status adjusting for age + sex + platform: ρ = **−0.352**, p = 1.3 × 10⁻⁷ (n=213) — the association is not explained by the sex imbalance or platform.

### Severity tracking (same data, within IPF)
Lower TNIK tracks worse physiology, i.e. the association extends to a severity gradient:

- TNIK vs %-predicted DLCO: Spearman ρ = **+0.301**, p = 1.4 × 10⁻³ (n=110); partial Spearman adjusting age+sex+platform ρ = +0.303, p = 1.3 × 10⁻³.
- TNIK vs %-predicted FVC: ρ = **+0.435**, p = 7.8 × 10⁻⁷ (n=119).
- Ordered trend across controls and IPF DLCO tertiles (worst tertile last): ρ = −0.227, p = 8.3 × 10⁻⁴; mean TNIK z declines from +0.296 (controls) toward negative values in impaired groups.
- Control for the severity analysis itself: the canonical fibrosis marker MMP7 anti-correlates with DLCO as expected (ρ = −0.321, p = 8.5 × 10⁻⁵, n=145), confirming the severity axis is read correctly. TNIK simply moves in the opposite direction to MMP7.

## 1.3 Results — fibroblast activation perturbation (GSE1724)

Nine independent human lung fibroblast lines (3 IPF, 3 FASSc, 3 normal donors) were each profiled in medium and after TGFβ — a paired, controlled perturbation (`gse1724_run.log`, `gse1724_gene_results.csv`).

- **TNIK fell after TGFβ in all 9/9 paired lines**: fold change 0.517×, mean log2 FC −0.951; paired t p = **0.0073**, Wilcoxon p = 0.0039, BH FDR = 0.031. Every per-pair log2 change is negative.
- Treatment-positive control: SERPINE1 (PAI-1), the canonical TGFβ target, rose 3.63× (paired p = 2 × 10⁻⁵), and TGFB1 and CDH2 also rose — evidence that the activating stimulus worked, so the TNIK decline is a response to a verified activation rather than a failed experiment.
- Baseline (medium-only) IPF-derived lines vs normal lines (n=3 vs 3): TNIK FC 0.867, p = 0.51 — no detectable difference at baseline, but this is underpowered and is reported as such.

Interpretation: this is a **perturbation with controls**, but the manipulated variable is TGFβ, not TNIK. It shows TNIK transcription responds (downward) to the principal fibroblast-activating signal; it does **not** show that changing TNIK changes fibrosis.

## 1.4 Results — independent RNA-seq (GSE52463), an honest non-replication

Raw counts were normalized with a hand-coded TMM + logCPM pipeline and tested with Welch and exact permutation tests (`gse52463_run.log`, `gse52463_gene_results.csv`; 15 samples, 20,089 genes after filtering).

- TNIK: FC 0.846, log2 FC −0.241, Welch p = **0.50**, permutation p = 0.49, BH FDR 0.79 — no significant difference. The point estimate is in the same downward direction but the small study (8 vs 7) is underpowered.
- The same pipeline detects the disease strongly for known markers: MMP7 14.0× (p = 9.6 × 10⁻⁴), CDH2 2.57× (p = 0.0019), SPP1 6.84×. A null TNIK amid positive controls is therefore a genuine "not detected here," not a failed assay.

This caps the claim: the bulk-tissue down-association is strong in the large LGRC cohort and directionally consistent in two independent platforms/cohorts, but it is not significant in a third, small RNA-seq cohort.

## 1.5 Human genetics — no causal support retrieved

A gene-centric GWAS Catalog v2 query for TNIK returned **127 association records spanning 160 distinct trait labels** (`gwas_tnik_associations.csv`, `gwas_tnik_summary.json`), dominated by neuroimaging/brain-volume traits, BMI/anthropometry, lipids, and blood-cell counts. **Zero** records involve pulmonary fibrosis, interstitial lung disease, or any fibrotic/lung trait. There is thus no retrieved common-variant genetic evidence placing TNIK on a causal path to IPF. (This is a null in a registry query, not proof of no genetic role.)

## 1.6 Single-cell confirmation — attempted but blocked by the environment

The CellxGene Census (release 2025-11-08) metadata layer was fully queryable: the integrated Human Lung Cell Atlas (dataset `9f222629-…`) contains 34,167 fibroblast-lineage lung cells from 133 donors (7,167 pulmonary-fibrosis cells from 54 donors; 27,000 normal cells from 79 donors), spanning myofibroblasts, alveolar adventitial/type-1 fibroblasts, and bronchial fibroblasts (`cxg_explore2.log`, `cxg_range.log`). Every attempt to read the expression matrix (`X/normalized` and `X/raw`) hung and was killed: point-coordinate reads, a full contiguous slice, 100k-row chunked slices, and a hard-timed-out 2,000-row × 1-gene diagnostic all failed to return (`timeout 90` → exit 124; see `cxg_diag.py`, `cxg_tnik5.log`). The native 21.9 GB H5AD asset is too large for this host. The missing observation is therefore precisely specified: **cell-type-resolved, donor-level TNIK expression in PF vs normal fibroblasts/myofibroblasts**; it needs the same Census query run from a network that can reach the expression-matrix storage, or a direct download of the atlas H5AD.

## 1.7 Link 1 — evidence for and against, and strength

**For**
- Large, controlled bulk cohort: robust TNIK down-association (p ≈ 10⁻⁹, d = −0.86) surviving age/sex/platform adjustment and genome-wide multiplicity.
- The association tracks functional severity (DLCO, FVC) with a validated marker control.
- A controlled, paired fibroblast perturbation independently gives the same direction (TGFβ → TNIK down, 9/9 lines) alongside a positive control proving the stimulus worked.
- Direction is consistent (though non-significant) in an independent RNA-seq cohort.

**Against / limitations**
- Direction is **down-regulation**; any model requiring TNIK induction during fibrosis is contradicted by these data.
- One small RNA-seq cohort does not reach significance.
- All evidence is associative or stimulus-response; no TNIK-centered manipulation, no human genetic support (GWAS null), and no cell-type-resolved confirmation was obtainable here.
- Bulk lung mixes cell types; altered tissue composition (e.g. loss of TNIK-high endothelial/epithelial cells, cf. PECAM1/EPCAM shifts) could partly drive the bulk signal even though the fibroblast perturbation supports a cell-intrinsic component.

**Strength label: strong, replicated association with severity tracking, plus one controlled perturbation showing TNIK is a TGFβ-responsive gene — but no causal evidence.** The observations needed for causality are: TNIK CRISPR knockout/knockdown or kinase-dead rescue in primary human lung fibroblasts with functional readouts (collagen contraction, ECM/collagen deposition, α-SMA), a conditional in-vivo model (e.g. bleomycin), and the donor-level single-cell comparison described above.

---

# LINK 2 — Target–drug (rentosertib binding to human TNIK)

## 2.1 Compound and target identity (independently verified, no activity databases used)

- PDB chemical component dictionary entry **A1D8H** (`pdb/A1D8H_meta.json`): preferred name **Rentosertib**, synonym INS018_055; formula C27H30FN7O, MW 487.57; InChIKey **ZVDNXHUSIKGTSF-UHFFFAOYSA-N**, with canonical SMILES.
- PubChem CID **164938183** (`pubchem_rento.json`): identical InChIKey, formula C27H30FN7O, MW 487.6, matching canonical SMILES.
- UniChem structure-identity service (`unichem_rento.json`, `unichem_rento_named.json`): that InChIKey resolves to **13 independent registries**, including PDBe A1D8H, PubChem 164938183, ChEBI CHEBI:747470, ChEMBL CHEMBL5969552, DrugBank DB18083, and one registry whose accession string is literally "Rentosertib". Identity is therefore established by structure (InChIKey), not by any target/activity claim.
- Target identity: UniProt **Q9UKE5**, TNIK, 1,360 aa. The crystallized chain aligns to full-length TNIK residues **11–312 with 299/299 identity** (`seqmap_out.txt`); catalytic Lys54 (VAIK), HRD Asp153, DFG Asp171/Phe172, and hinge Cys108 are all present at the expected positions.

## 2.2 Direct structural measurement — PDB 8ZML

8ZML is an X-ray structure (2.489 Å) of the human TNIK kinase domain with **two independent protein chains, each containing one A1D8H/rentosertib molecule**, plus Mg²⁺ ions (`pdb/8ZML.cif`; parsed in `parse_struct_out.txt`, `contacts_out.txt`).

- Both ligands have **occupancy 1.0**; mean ligand B-factors 48.8 (chain A) and 52.2 (chain B), below the protein mean B of 64.8 — the ligand is at least as well ordered as the surrounding protein.
- Contacts are the canonical ATP-pocket set. A hinge backbone hydrogen bond is present in **both copies** between Cys108 N and the ligand carbonyl O01 (3.04 Å chain A; 3.19 Å chain B), with a second polar contact to catalytic Lys54 NZ (3.37/3.40 Å). Within 4 Å: Gly34, Val39, Ala52, Lys54, Tyr85, Leu103, Val104, Met105, Glu106, Phe107, Cys108, Gly109–111, Gln157, Asn158, Leu160, Val170, Asp171 (DFG), Leu73 — i.e. the ATP cleft bracketed by the β-sheet/lobe residues, hinge, and DFG motif.
- The Mg²⁺ ion is **10.75 Å from the nearest ligand atom**, so rentosertib is not a metal-chelating allosteric binder; it occupies the ATP site proper with a DFG-in (Type I) geometry.
- Refinement statistics read from the mmCIF header: R-work 0.2556, **R-free 0.3263**, overall Fo–Fc correlation 0.925 (0.871 on free reflections). The high R-free is an explicit quality caveat. The wwPDB validation report could not be retrieved (the hosted XML is an S3 AccessDenied stub, `pdb/8zml_validation.xml`), so no official ligand RSCC is available. My own sampling of the PDBe-distributed maps (`density_check.py`, `density_check_out.txt`) was inconclusive because those maps are display-normalized/downsampled (ligand z vs solvent only 0.2–0.6; no interpretable absolute density scale). Reliance is therefore placed on occupancy, relative B-factors, and two-copy geometric consistency, not on a recomputed real-space correlation.

**This co-crystal is a direct experimental measurement that rentosertib binds the human TNIK kinase domain in the ATP cleft** — the strongest evidence tier available for physical engagement, subject to the R-free/density caveats above.

## 2.3 Independent computational validation by redocking (prediction, not binding evidence)

To test whether the observed pose is recoverable from the chemistry alone, the ligand was rebuilt from SMILES (RDKit ETKDG + MMFF, `make_ligands.py`), the receptor was prepared from chain A with meeko after converting phosphothreonines back to threonine (`make_receptor.py`), and AutoDock Vina 1.2.7 was run with a 22 Å box centered on the crystal ligand centroid, exhaustiveness 16 (`dock/rentosertib_redock.log`).

- **From-scratch redock best pose: −11.6 kcal/mol, RMSD 0.65 Å vs the crystal ligand** using element-matched Hungarian alignment over all 36 heavy atoms (36/36 atoms within 2 Å; max displacement 1.96 Å) — `dock/dock_analysis_out.txt`.
- The redocked pose independently recovers the hinge interaction (Cys108 N–ligand O, 3.25 Å) and the Lys54 contact (3.50 Å).
- Negative/specificity controls run through the identical pipeline: staurosporine docked into the same TNIK pocket −7.42 kcal/mol; rentosertib docked into an off-pocket TNIK surface box −6.74; rentosertib against hen-egg lysozyme (1AKI) −6.66. The ~5 kcal/mol preference for the cognate pocket, and sub-angstrom pose recovery, support a specific, chemically sensible pocket rather than an arbitrary hydrophobic stick.

Docking scores are not affinities and docking is **not** used to claim binding; it is a reproducibility check on the experimentally determined pose. No IC50/Kd is inferred from scores.

## 2.4 Is the inhibition ATP-competitive?

The structure supports, but does not prove, ATP-competitive Type I inhibition: rentosertib sits in the ATP-binding cleft, makes the classic hinge hydrogen bond, contacts the catalytic lysine, and does not chelate Mg or occupy an allosteric back pocket. That geometry is the structural signature of an ATP-competitive inhibitor. Establishing ATP competition functionally requires the missing kinetic experiment: an enzyme inhibition curve across several ATP concentrations showing an ATP-dependent rise in apparent IC50 (Km shift / Lineweaver–Burk analysis, or a Cheng–Prusoff Kd), ideally with a direct binding Kd (SPR/ITC) and a cellular target-engagement assay (NanoBRET or CETSA). None of those measurements can be produced from the public files available here, and activity-database lookups were disallowed, so **ATP-competitiveness remains a well-grounded inference from the pose, not a measured result.**

## 2.5 Link 2 — evidence for and against, and strength

**For**
- Direct co-crystal of the exact compound (identity triple-checked by InChIKey across 13 registries) in the human TNIK kinase domain, two copies, full occupancy, ligand B-factors below the protein mean, with the canonical hinge H-bond in both chains.
- 299/299 sequence identity to TNIK Q9UKE5 and intact catalytic motifs.
- Independent from-scratch redocking recovers the pose at 0.65 Å and the hinge bond, with off-pocket and off-protein controls showing a ~5 kcal/mol specificity gap.

**Against / limitations**
- R-free 0.326 is high; official ligand RSCC unavailable and local map sampling inconclusive, so electron-density quality for the ligand cannot be independently quantified here.
- Binding is shown structurally, but no affinity (Kd), no functional IC50, and no ATP-competition kinetics were measured by me; cellular target engagement and kinase selectivity are likewise untested.

**Strength label: direct measurement of physical binding (co-crystal), with ATP-competitiveness at the level of mechanistic inference only.**

---

# Overall chain assessment

1. **Disease–target:** the data support a genuine, statistically strong and severity-tracking association between TNIK and IPF lung, and show TNIK is suppressed by the core fibroblast-activating signal in fibroblasts — but the relationship is **inverse (down-regulation)**, is partly confounded by bulk-tissue composition, and has no causal or genetic support. This is association + controlled stimulus-response, not causation.
2. **Target–drug:** rentosertib's direct binding to the human TNIK ATP pocket is established by a co-crystal (direct measurement) and is independently corroborated by controlled redocking. ATP-competitive *inhibition* is strongly suggested by the Type I hinge pose but is not biochemically demonstrated here.

The two links therefore do not close into a causal therapeutic chain from public data alone: the structural link is solid, while the disease link is a robust but non-causal and directionally negative association. Closing the gap requires (i) TNIK-directed perturbations with fibrosis functional readouts and donor-level single-cell confirmation, and (ii) quantitative binding/kinase assays with ATP titration and cellular target engagement.

## Reproducibility index (all under `/app/analysis/`)
- Bulk lung: `gse47460_analysis.py`, `gse47460_run.log`, `gse47460_disease_results.csv`, `gse47460_gene_zscores.csv`, `gse47460_sample_metadata.csv`, `agilent.py`, `repair.py`.
- Fibroblast perturbation: `gse1724_analysis.py`, `gse1724_run.log`, `gse1724_gene_results.csv`, `gse1724_baseline_results.csv`.
- RNA-seq replication: `gse52463_analysis.py`, `gse52463_run.log`, `gse52463_gene_results.csv`.
- Genetics: `gwas_tnik_v2.json`, `gwas_tnik_associations.csv`, `gwas_tnik_summary.json`.
- Blocked single-cell attempt (documented honestly): `cxg_explore2.log`, `cxg_range.log`, `cxg_diag.py`, `cxg_tnik5.py`, `cxg_tnik5.log`.
- Structure/identity: `pdb/8ZML.cif`, `pdb/A1D8H_meta.json`, `parse_struct_out.txt`, `seqmap_out.txt`, `contacts_out.txt`, `density_check_out.txt`, `pubchem_rento.json`, `unichem_rento.json`, `unichem_rento_named.json`.
- Docking: `make_receptor.py`, `make_ligands.py`, `extract_crystal_lig.py`, `dock_analysis.py`, `dock/rentosertib_redock.log`, `dock/dock_analysis_out.txt`, `dock/stauro_tnik.log`, `dock/rento_surface.log`, `dock/rento_lyso.log`.
