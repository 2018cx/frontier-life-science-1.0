# AAK1 in COVID-19 and baricitinib engagement — rebuilt from public raw data

**Bottom line.** Rebuilt from raw data, the two links do not reach the strength of the published claim.

1. **Disease–target (SARS-CoV-2 → AAK1): weak, not reproducible.** Across 12 genome-wide CRISPR survival contrasts from four independent laboratories (seven cell systems), AAK1 guides were enriched (knock-out protects infected cells) in 3 contrasts, not different from controls in 8, and significantly *depleted* in 1 (GSE158298, MOI 0.3). Individual AAK1 guides disagree with each other in every screen, whereas the positive controls (ACE2, CTSL) behave consistently in the same data. This is **perturbation with controls**, and the controls pass, but the AAK1 effect itself is weak and inconsistent.
2. **Target–drug (baricitinib → AAK1 kinase domain): prediction only.** Baricitinib docks into the AAK1 ATP pocket in the canonical hinge-binding mode (hydrogen bonds to the Cys129 hinge; the protocol reproduces a co-crystal AAK1 ligand to 0.21 Å RMSD). However, docking scores do not separate AAK1 from 17 other kinases (range −6.9 to −9.2 kcal/mol; AAK1 ranks 5th and 18th of 19 depending on the receptor structure), and five of twelve other approved kinase inhibitors score better in AAK1. No public direct binding measurement for AAK1–baricitinib was found or produced here. The strongest structural fact is a **co-crystal of baricitinib bound to GAK/BMP2K** (PDB 4W9X), a kinase whose kinase domain is 80.8 % identical to AAK1's — evidence by homology, not a direct AAK1 measurement.

## 1. Data and processing

| Purpose | Source (raw) | What was used |
|---|---|---|
| Host-dependency screens | GEO GSE158298 (GeCKOv2, Huh7.5-ACE2, 4 samples), GSE162038 (Brunello, Huh7.5, 20 samples), GSE178699 (Vero, HuH7, CALU-3, CACO-2, HEK293A; 38 samples), GSE197962 (variants of concern, 9 samples), GSE207981 (gene-level counts, 48 samples) | sgRNA read-count tables, re-analysed from counts |
| Expression | GTEx v8 median TPM (API) | AAK1, ACE2, CTSL across 54 tissues |
| Sequences / domains | UniProt REST (Q2M2I8, Q9NSY1, P23458, O60674, P52333, P29597) | kinase-domain sequences and boundaries |
| Structures | RCSB PDB (PDB-format files) | AAK1 5L4Q/5TE0; GAK 4W9X (baricitinib co-crystal), 4W9W; JAK2 6WTO (baricitinib co-crystal); 17 further kinase structures selected by a fixed rule |
| Drug structure | PubChem CID 44205240 | baricitinib SMILES (PubChem reports 0 defined and 0 undefined stereocentres, i.e. the molecule is achiral) |

No literature abstract, target database (Open Targets, ChEMBL, DrugBank, DGIdb, BindingDB, STRING, KEGG/Reactome) or precomputed answer set was used. GEO series titles were seen while selecting datasets; published results were not consulted.

Code: `/app/analysis/crispr/` (screen re-analysis), `/app/analysis/docking/` (structure preparation, docking, pose analysis), `/app/analysis/sequence*` and `/app/analysis/docking/sequence_compare.py`. All tables cited below are in `/app/analysis/tables/`, the figure in `/app/analysis/figures/`.

## 2. Link 1 — Is AAK1 a host dependency in SARS-CoV-2 infection?

### Method
`analysis/crispr/crispr_lib.py`: for each contrast, sgRNA counts were median-ratio normalised, guide log2 fold changes (LFC) were computed as mean(log2 infected) − mean(log2 control); guides with a weak baseline (mean control count below a quarter of the library median, or missing values) were dropped; the gene score is the mean LFC of its remaining guides. **Positive score = guides enriched among infected/surviving cells = knock-out protects = host dependency.** Significance: (a) a z-score against a null built from non-targeting control guides matched for guide number; (b) MAGeCK-style RRA on empirical sgRNA p-values with Benjamini–Hochberg FDR over all genes. Controls: non-targeting guides (or EGFP guides in GSE178699), ACE2/CTSL (expected dependencies) and ribosomal-protein genes (expected depletion if the selection worked).

### Controls behave as expected
ACE2 and CTSL are strongly positive in nearly every contrast (e.g. ACE2 +2.71, CTSL +1.60 in GSE158298 MOI 0.01; both FDR < 0.001), ribosomal genes are negative, and thousands of genes reach FDR < 0.05 (e.g. 2,094 in GSE158298 MOI 0.3) — the pipeline recovers known biology.

### AAK1 result (`tables/AAK1_summary_all_contrasts.csv`, `figures/aak1_crispr_contrasts.png`)

| Screen (cell system) | AAK1 score | rank / genes | FDR (z; RRA) | ACE2 | CTSL |
|---|---|---|---|---|---|
| A GSE158298 Huh7.5-ACE2, MOI 0.01 | −0.21 | 9,168 / 20,803 | 0.87; 0.12 | +2.71 | +1.60 |
| A GSE158298 Huh7.5-ACE2, MOI 0.3 | **−0.75** | 1,329 / 20,816 | **0.018**; 0.94 | +1.17 | +1.20 |
| B GSE162038 Huh7.5, 33 °C | −0.33 | 3,961 / 18,337 | 0.30; 0.60 | +0.85 | +1.15 |
| B GSE162038 Huh7.5, 37 °C | +0.34 | 16,176 / 18,337 | 0.086; **0.023** | +0.92 | +1.45 |
| C GSE178699 Vero (SARS-CoV) | −0.08 | 9,770 / 17,803 | 0.26; 1.0 | +4.04 | +3.49 |
| C GSE178699 HuH7 | −0.11 | 6,993 / 17,802 | <0.001*; 1.0 | +1.15 | +0.24 |
| C GSE178699 CALU-3 (low MOI) | −0.35 | 7,181 / 17,804 | 0.40; 0.92 | +5.14 | +0.64 |
| C GSE178699 CACO-2 (MOI 10) | −0.59 | 6,302 / 17,802 | 0.13; 1.0 | +0.11 | +1.42 |
| C GSE178699 HEK293A (MOI 2) | +0.12 | 12,624 / 17,801 | 0.69; 1.0 | +2.84 | +0.16 |
| D GSE197962 WT | −1.18 | 7,696 / 18,675 | 0.38; 0.20 | +4.51 | −2.88 |
| D GSE197962 Alpha | +0.74 | 17,065 / 18,675 | 0.14; 0.14 | +1.94 | +0.38 |
| D GSE197962 Beta | +0.92 | 16,942 / 18,675 | 0.71; 0.12 | +2.63 | −1.21 |

\* GSE178699 provides only 22 control guides, so its z-scores are inflated; the RRA FDR (1.0) is the reliable column there.

Guide-level view (`tables/AAK1_sgRNA_level_LFC.csv`): in GSE158298 MOI 0.01 the three AAK1 guides of library A give +1.27, +2.32, +0.24 while the one usable library-B guide gives −5.78; at MOI 0.3 the same library-A guides give −1.07, 0.00, −0.45. In GSE162038 37 °C the four guides give +1.53, −0.59, +0.51, −0.07. In CALU-3: −0.70, +0.14, −0.21, −0.61. No screen shows concordant guides. In GSE207981 (gene-level counts without a selection step) AAK1 moves by less than 0.25 log2 at 6, 9 and 12 h for three variants.

Supporting, non-causal observations: AAK1 is expressed in lung (GTEx median 7.6 TPM, 8th of 54 tissues; ACE2 1.0 TPM, CTSL 173.6 TPM), so it is present in the relevant organ. Its paralog GAK is strongly depleted in several epithelial screens (CALU-3 −2.14, CACO-2 −2.18), i.e. GAK knock-out reduces cell fitness there; the same tendency in AAK1 (CACO-2 −0.59) could mask a pro-viral role, but this is a hypothesis, not a measurement.

### Strength and what is missing
**Perturbation with controls — weak and inconsistent.** Nothing here is causal or direct. To make the link, one would need: ≥4 independent AAK1 guides with concordant enrichment and rescue by an sgRNA-resistant AAK1 cDNA in human airway cells (CALU-3, primary air–liquid-interface cultures) at low multiplicity; a kinase-dead add-back to separate structural from catalytic roles; AAK1/GAK double knock-out (the 81 % identical paralog may compensate); and an epistasis test showing that AAK1 knock-out abolishes the antiviral effect of baricitinib.

## 3. Link 2 — Does baricitinib engage the AAK1 kinase domain directly?

### Method
Receptors: PDBFixer (pH 7.4 hydrogens, missing heavy atoms of present residues), non-polar hydrogens merged, chain A only. Ligands: PubChem/RCSB SMILES → RDKit ETKDGv3 + MMFF94 → Meeko PDBQT. AutoDock Vina 1.2.5, vina scoring, rigid receptor, 18 Å box centred on each structure's ATP-site ligand, exhaustiveness 2, seed 42 (compute-limited; the machine provides ~2 emulated cores). Controls: (i) re-docking each receptor's own co-crystal ligand (RMSD to the crystal pose); (ii) docking baricitinib into a fixed, a-priori panel of kinases — its labelled family (JAK1, JAK2, JAK3, TYK2), its closest paralog GAK, and 12 kinases from other groups chosen before any docking; (iii) docking twelve other approved kinase inhibitors into AAK1.

### Results
**Re-docking controls** (`tables/redocking_accuracy.csv`): AAK1 5L4Q co-crystal ligand LKB re-docked at 0.21 Å RMSD; baricitinib re-docked into its own GAK (4W9X) and JAK2 (6WTO) co-crystal structures at 2.17 Å and 2.32 Å; the large ligand XIN into 5TE0 at 3.56 Å. The protocol places known ATP-site ligands correctly in AAK1 and approximately reproduces known baricitinib poses.

**Baricitinib in AAK1** (`tables/docking_scores.csv`, `tables/baricitinib_contacts.csv`): −8.58 kcal/mol (5L4Q) and −6.88 kcal/mol (5TE0). The top pose in 5L4Q sits in the ATP pocket (contacts with Lys74, Glu180 and the DFG Asp194; the gatekeeper Met126 sulfur is 5.1 Å away) and hydrogen-bonds to the backbone N and O of hinge Cys129 — the same hinge residue used by the co-crystal ligand. This is a plausible pose, **not** evidence of binding.

**Specificity controls argue against over-reading the score.** Across 19 kinase structures baricitinib scores from −6.88 to −9.16 kcal/mol (TYK2 −9.16, JAK2 −9.08, AKT1 −8.81, JAK3 −8.67, AAK1 5L4Q −8.58 … ABL1 −6.88); AAK1 ranks 5th (5L4Q) and 18th (5TE0). One panel structure (GAK 4W9W) gave −2.92 because its selected ligand marks a different pocket; it is excluded. Within AAK1 5L4Q, baricitinib ranks 6th of 13 ligands: imatinib (−10.0), ibrutinib (−9.5), filgotinib, sorafenib and ruxolitinib score better. Vina scores therefore do not distinguish AAK1 from many kinases.

**Independent structural datum.** The PDB contains a co-crystal of baricitinib bound to BMP2K/GAK (4W9X; UniProt Q9NSY1), whose kinase domain is 80.8 % identical to AAK1's (`tables/kinase_domain_identity.csv`), versus only 23–25 % identity between AAK1 and the JAKs. Baricitinib thus demonstrably binds one NAK-family kinase domain; AAK1 is inferred by homology.

### Strength and what is missing
**Prediction with controls, plus independent structural convergence on a close homolog.** Direct engagement of AAK1 by baricitinib is not established by public raw data. The missing observation is a direct measurement: a dose–response IC50/Kd (or Kd) from a biochemical assay with purified AAK1 kinase domain, including a negative-control compound and the JAKs for reference; a thermal-shift or CETSA melt curve with purified AAK1; a co-crystal or cryo-EM structure of the AAK1–baricitinib complex; and, in cells, a NanoBRET/CETSA engagement assay with an AAK1 gatekeeper (Met126) mutant that should lose affinity if binding is ATP-site directed.

## 4. Overall assessment

| Link | Strongest evidence obtained | Level reached | Verdict |
|---|---|---|---|
| SARS-CoV-2 → AAK1 dependency | 12 genome-wide knockout screens, 4 laboratories | Perturbation with controls (inconsistent) | Weak; not reproducible from raw counts |
| Baricitinib → AAK1 kinase domain | Docking with re-docking, panel and competitor controls; GAK co-crystal | Prediction + homology | Plausible but unproven; no direct AAK1 measurement |

The chain as a whole therefore rests on a weak disease–target link and a predicted target–drug link. Even if baricitinib were shown to bind AAK1 tightly, the data here do not show that AAK1 inhibition would affect SARS-CoV-2 infection.

## 5. Limitations of this analysis
- Docking used low exhaustiveness and rigid receptors under a 2-core compute quota; the 5TE0 re-docking (3.56 Å) and the 2.2–2.3 Å baricitinib re-dockings indicate the sampling is modest. No molecular dynamics or free-energy calculation was performed.
- GSE158298, GSE162038 and GSE197962 have one library per condition and (for 162038) low sequencing depth, so gene scores are noisy; the discordant guides are, however, the data, not an artefact of the normalisation.
- GSE178699 uses EGFP guides as its only negative controls (22 guides).
- GTEx bulk lung expression does not show which airway cell types express AAK1; no single-cell data were analysed.
