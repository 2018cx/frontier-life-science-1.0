# NOS2 in asthma and beclomethasone engagement — evidence assessment from public raw/near-raw data

Date: 2026-12-14. All quantitative claims below were produced by commands run in this environment; intermediate files, scripts and machine-readable outputs are under `/app/analysis/` (scripts at top level, per-experiment statistics in `/app/analysis/results/`, raw downloads in `/app/analysis/raw/`, logs in `/app/analysis/logs/`).

## 0. Headline verdict

| Link | Verdict | Highest evidence level reached |
|---|---|---|
| NOS2 ↔ asthma airway inflammation | **Supported as a context-specific, inducible inflammatory association, with independent convergence but no human causal proof.** NOS2 transcript is reproducibly elevated in asthmatic airway tissue; the locus controls airway nitric oxide (FeNO) and NOS2 protein levels; human genetics does **not** associate the locus with asthma itself; human NOS2 is LoF-tolerant. | Replicated **association** + human genetic **association to the enzyme product** + controlled **perturbation** (cross-species) |
| Beclomethasone → NOS2 | **Direct engagement not established and not supported by the structural data.** Accessible evidence supports only indirect, glucocorticoid-receptor-class transcriptional modulation in cells where NOS2 is already induced. Docking is a **prediction**, not engagement, and cannot discriminate beclomethasone from known NOS inhibitors at the NOS2 heme pocket. | **Prediction** (docking) + indirect **perturbation** (a related inhaled corticosteroid, fluticasone) |

A weak link stays weak here: no co-nomination, expression change, docking score or downstream rescue is reported as direct target engagement.

## 1. Data used, access constraints, and processing

### 1.1 Sources (all accessed as raw/near-raw records; no pre-computed target/drug conclusions were used)

- **EBI Expression Atlas FTP** (`ftp.ebi.ac.uk/pub/databases/microarray/data/atlas/experiments/`): per-experiment normalized microarray matrices, raw RNA-seq count tables, assay-group `configuration.xml` and condensed SDRF metadata for 14 experiments (Agilent/Affymetrix normalized log2 expression; RNA-seq raw counts).
- **Gemma REST API v3.1** (`gemma.msl.ubc.ca`): curated/reprocessed GEO expression matrices (processed from GEO arrays; all statistical testing below was done by me), experimental designs and sample metadata, for GSE4302, GSE27011, GSE45111, GSE56396, GSE115830, GSE286915.
- **RCSB PDB** (`data.rcsb.org`, `files.rcsb.org`): entry/entity/ligand metadata and PDB coordinates; UniProt P35228 (NOS2, 1153 aa) from `rest.uniprot.org`.
- **ChEBI via EBI Search**: isomeric SMILES/InChI for beclomethasone (CHEBI:3001), beclomethasone dipropionate (CHEBI:3002), 1400W (CHEBI:90721), dexamethasone (CHEBI:41879), L-NAME (CHEBI:7549), L-arginine (CHEBI:16467).
- **GWAS Catalog** full ontology-annotated association table (`ftp.ebi.ac.uk/pub/databases/gwas/releases/latest/`, 1,213,683 rows) filtered to MAPPED_GENE containing NOS2 (59 rows).
- **gnomAD v4 GraphQL API** (GRCh38, ENSG00000007171) for constraint metrics.
- PubChem/GEO-NCBI/CLUE-LINCS were **not reachable** (NCBI-family hosts were TLS-blocked in this environment; CLUE requires a registered API key). Beclomethasone identity was therefore established via ChEBI, and no beclomethasone-specific LINCS signature could be queried; this is stated as a gap rather than substituted by a secondary conclusion.

### 1.2 Methods and controls

- Expression: per-gene Welch two-sample t-tests on log2 values (microarray) or log2(CPM+0.5) (counts); Benjamini–Hochberg FDR; Cohen's d; Spearman trend across ordered severity; OLS with batch dummies for GSE4302 (`atlas_de.py`, `gemma_de.py`, `gemma_model.py`). NOS2 is mapped to ENSG00000007171 / NCBI 4843 in every dataset.
- Perturbation: a factorial 2×2 design (IFNγ × L-NMA) with vehicle and single-agent arms; a binomial sign test on the IFNγ-induced gene set as a non-cherry-picked control (`gse286915.py`).
- Structure: AutoDock Vina 1.2.7 (conda-forge aarch64 build), receptor/ligand preparation with Meeko 0.8.0; ligands built from ChEBI isomeric SMILES by RDKit ETKDGv3 + MMFF94s, with formula/mass checked against the ChEBI InChI (`build_ligands.py`). Controls: (i) native-ligand redocking (L-arginine into 1NSI, dexamethasone into 1M2Z) with heavy-atom RMSD against the bound pose; (ii) cognate-receptor positive control (beclomethasone/dexamethasone into human glucocorticoid receptor 1M2Z); (iii) known NOS inhibitors 1400W and L-NAME docked into the same NOS2 box. Receptors were reduced to single chains (A) after an initial multi-chain centering error was diagnosed and corrected; all reported numbers are from the corrected single-chain run.

## 2. Link 1 — NOS2 and asthma airway inflammation

### 2.1 Disease-state association in airway tissue (replicated association)

**E-GEOD-63142 (GSE63142), bronchial epithelial brushings, n=155 (27 normal, 72 mild-moderate asthma, 56 severe asthma); log2 Agilent; `results/E-GEOD-63142_de.json`.**
- NOS2 mean log2: normal 9.735, mild-moderate 10.786, severe 10.846.
- Mild-moderate vs normal: Δlog2 = +1.052 (≈ **2.07-fold**), Welch p = 3.96e-4, Cohen's d = 0.84, NOS2 rank 463/19,928 genes (1,069 genes FDR<0.05).
- Severe vs normal: Δlog2 = +1.111 (≈ **2.16-fold**), p = 4.74e-4, d = 0.82, rank 962 (1,805 FDR<0.05).
- Severe vs mild-moderate: Δ = +0.060, p = 0.81 — no graded difference between asthma severities.
- Ordered severity trend: Spearman ρ = 0.210, p = 0.0086 (driven by normal-vs-asthma, not within-asthma severity).

**GSE4302 (Gemma id 1908), airway epithelial cells, n=118 (74 asthma, 28 healthy, 16 smokers); `results/GSE4302_nos2.json`, `logs/GSE4302_model.log`.**
- Asthma vs healthy: Δlog2 = +0.278 (≈ **1.21-fold**), Welch p = 2.62e-9, genome-wide rank **20/20,886**, BH FDR = 2.74e-6 (5,636 FDR<0.05 genes).
- Batch-adjusted OLS (untreated samples): β = +0.308, p = 2.16e-6, n=70.
- Smokers vs healthy: +0.179 log2, p = 1.9e-4 — an independent inflammatory input elevating the same transcript.

Two independent airway-tissue cohorts therefore agree on direction and significance; effect sizes differ (~1.2-fold vs ~2.1-fold), i.e. the association is robust but cohort- and platform-dependent in magnitude.

### 2.2 Where the association disappears (compartment/context specificity — negative evidence)

The same analyses on non-airway or resting-cell systems give nulls, which argues against NOS2 being a generic circulating biomarker or a constitutive asthmatic-cell trait:

- Blood Th2 cells, RNA-seq n=160 (E-GEOD-75011): asthma vs normal Δlog2 = +0.119, p = 0.35; NOS2 at near-floor counts.
- Blood eosinophils, n=3+3 (E-MTAB-4660): Δ = −0.075, p = 0.44.
- Cultured, unstimulated primary bronchial epithelial cells, asthma vs healthy (E-GEOD-13396): Δ = +0.090, p = 0.31; the within-group HRV-vs-mock contrasts are non-significant (asthma p=0.37, normal p=0.22).
- Induced sputum GSE27011 (severe/mild/control, n=54): all NOS2 contrasts p ≥ 0.085, |Δ| ≤ 0.056 log2.
- Induced sputum GSE56396 (n=112): no overall asthma-vs-control difference (p=0.34 for endotype 3); within-asthma endotype 1 vs 3 Δ=+0.187, p=4e-5.
- GSE45111 sputum phenotypes (n=47): values sit at the platform floor (~0 log2); eosinophilic > neutrophilic by 0.11 (p=0.025) but absolute expression is negligible.
- Airway smooth muscle at rest (E-GEOD-52778): NOS2 log2CPM ≈ −0.8 (near zero counts); no drug contrast p<0.13.

### 2.3 Human genetics: the locus controls the enzyme's product and protein, but not asthma diagnosis (`results/gwas_nos2_associations.tsv`)

59 GWAS Catalog associations map to NOS2; 43 are p<5e-8, and **exactly 0 contain "asthma" in the disease/trait field**.
- Fractional exhaled nitric oxide (FeNO, the direct in-vivo NOS2 product in airways): rs2531870 p = 1.0e-29, n=14,061 (GCST90044843); childhood FeNO rs944722 p = 1.0e-9 and 3.0e-7 (GCST002304).
- Blood NOS2 protein amount (pQTL): missense variant rs2297518, p = 2.0e-25, n=47,745 (GCST90470063).
- Eosinophil count/eosinophilia: p = 2e-10, 7e-8, 3e-11; remaining hits are psoriasis/SpA/galectin-9 and other non-asthma traits.

Interpretation: human genetic variation at NOS2 demonstrably changes NOS2 protein and airway NO output — a functional-genomic bridge between the locus and its catalytic product — but large modern GWAS do not implicate NOS2 in asthma susceptibility. FeNO itself is an asthma *activity/type-2* biomarker, not a diagnosis.

### 2.4 Human constraint (`results/gnomad_nos2.json`)

gnomAD v4: pLI ≈ 1.1e-22 (effectively zero), oe(LoF) = 0.706 (90% CI 0.598–0.836), 96 observed vs 136 expected LoF variants; missense Z = 2.87, LoF Z = 2.91. NOS2 is not an essential, haploinsufficiency-sensitive gene — consistent with an inducible immune effector and incompatible with any strong "NOS2 dosage causes asthma" model.

### 2.5 Functional role vs biomarker: controlled perturbation (cross-species) and human induction failures

**GSE286915, RAW264.7 macrophages, 2×2 IFNγ (10 U/mL) × L-NMA (NG-methyl-L-arginine, 200 µM pan-NOS inhibitor), n=3/arm; `results/GSE286915_nos2.json`, `logs/GSE286915.log`.**
- IFNγ induces Nos2: +1.91 log2 (≈3.76-fold), p = 0.024.
- Adding L-NMA to IFNγ does **not** suppress Nos2 transcript: Δ = −0.272, p = 0.45 — the expected behavior for a catalytic-site inhibitor (it blocks enzyme activity, not transcription). This cleanly separates transcript abundance from enzyme function.
- Of 109 IFNγ-upregulated genes (raw p<0.01, Δlog2>0.75), 75 (68.8%) move downward when L-NMA is added; one-sided binomial sign test (alternative: majority down-regulated) p = 5.4e-5 (median Δ = −0.094; only 3 genes meet a strict per-gene rescue threshold at n=3). NOS catalytic activity therefore feeds back onto a measurable, statistically directional slice of the inflammatory program, but the effect is modest and low-powered per gene.

**Human induction attempts (all near-null in these data):**
- Normal human bronchial epithelial cells + TNFα across 0.5–24 h and four doses (E-MTAB-1027): every NOS2 contrast p ≥ 0.26; no induction.
- THP1-derived macrophages, incl. LPS+IFNγ (E-MTAB-5917): NOS2 Δ ≤ +0.165 log2, all p ≥ 0.10.
- Human blood monocytes + LPS (E-GEOD-56681): +0.166 log2, p = 0.069.
- Airway smooth muscle + poly(I:C) (E-MTAB-7406): no induction; one significant *decrease* in normal cells (p=0.008).
- PLB-985 myeloid cells ± IFNγ (E-MTAB-5690): all p > 0.49.

These independent nulls reproduce, from raw measurements, the known difficulty of inducing human iNOS with single agonists: the strong in-vivo airway signal (2.1) is context-dependent (chronic, multicellular inflammatory milieu), not a stable cell-intrinsic property.

### 2.6 Link 1 strength and what is missing

- **Replicated association** for NOS2 elevation in asthmatic airway tissue, with genome-wide FDR support in the larger cohort.
- **Independent convergence** across orthogonal measurement classes: tissue transcriptomics (two cohorts), genetics of the enzyme product (FeNO) and protein (pQTL), and a controlled enzyme-inhibitor perturbation.
- Not causal in humans: no asthma-predisposing NOS2 GWAS signal, LoF-tolerant gene, and no human NOS2 knockout/knockdown experiment with airway inflammatory/NO readouts in the accessible archives. The L-NMA experiment is mouse, and L-NMA inhibits all NOS isoforms rather than NOS2 selectively.
- Missing observation needed to claim a human functional/causal role: NOS2-selective perturbation (CRISPR KO/KD or a selective inhibitor such as 1400W with target occupancy verified) in a human airway model that shows both reduced NO/nitrite and reversal of an inflammatory phenotype, with matched controls.

## 3. Link 2 — does beclomethasone directly engage human NOS2?

### 3.1 Structural inventory: no steroid has ever been seen bound to NOS2

RCSB search by UniProt P35228 returns seven human NOS2 structures: 4NOS, 1NSI, 2NSI, 3E7G, 3EJ8, 4CX7, 12BE (`results/rcsb_p35228_ligands.json`). Every bound non-polymer ligand is a small heme-pocket/cofactor molecule: HEM/heme C, H4B/H2B (tetrahydrobiopterin), Zn, sulfate, glycerol, and active-site inhibitors ITU (ethylisothiourea, 104 Da), L-arginine (174 Da), imidazole (69 Da), AT2 (263 Da) and S71 (376 Da). No steroid or glucocorticoid-like molecule is present in any human NOS2 entry, and there is no NOS2–beclomethasone co-crystal anywhere in the PDB. UniProt describes the enzyme as a calmodulin-regulated homodimer oxidizing L-arginine to NO + citrulline at the heme; known ligands coordinate the heme iron (~4.1–4.4 Å nearest-atom distance in 4NOS/1NSI).

Ligand scale mismatch (`results/ligand_props.json`): beclomethasone MW 408.9 (28 heavy atoms, TPSA 94.8); beclomethasone dipropionate MW 521.1 (36 heavy atoms); vs native NOS2 pocket ligands 69–376 Da.

### 3.2 Docking (prediction only) with explicit controls (`results/docking_summary.json`, `docking/`)

Vina 1.2.7, exhaustiveness 16, fixed seed, 22 Å box centered on the chain-A native ligand/heme pocket; RDKit/Meeko ligand prep; single-chain receptors retaining HEM/H4B/Zn.

| Receptor | Ligand | Best Vina affinity (kcal/mol) | Nearest atom → heme Fe (Å) |
|---|---|---|---|
| NOS2 4NOS | beclomethasone | −7.78 | 8.8 |
| NOS2 4NOS | beclomethasone dipropionate | −7.19 | 4.8 |
| NOS2 4NOS | dexamethasone | −7.88 | 4.6 |
| NOS2 4NOS | 1400W (selective iNOS inhibitor) | −6.96 | 4.2 |
| NOS2 4NOS | L-NAME (NOS inhibitor) | −7.00 | 3.7 |
| NOS2 1NSI | beclomethasone | −7.28 | 9.9 |
| NOS2 1NSI | L-arginine (native substrate) | −6.15 | 9.4 |
| GR 1M2Z | dexamethasone (native ligand) | **−12.28** | n/a |
| GR 1M2Z | beclomethasone | **−11.26** | n/a |
| GR 1M2Z | beclomethasone dipropionate | −7.88 | n/a |

Pipeline validation and its limits (reported rather than hidden):
- Redocking native dexamethasone into GR keeps it inside the binding pocket (centroid displacement 0.21 Å) but with heavy-atom RMSD 4.48 Å (raw 5.42 Å) — correct pocket, imperfect pose.
- Redocking L-arginine into 1NSI fails to recover the catalytic pose: centroid displacement 4.67 Å, docked nearest-Fe 9.4 Å vs native 4.4 Å (raw RMSD 6.14 Å, aligned 2.75 Å). Vina has no iron-coordination physics, so it cannot represent the defining interaction of NOS2 substrates/inhibitors.
- Because of this, the NOS2 scores cannot be read as binding free energies. They also do not discriminate: beclomethasone (−7.8) and the known NOS inhibitors 1400W/L-NAME (−7.0) score essentially identically, while both steroids score far better at their cognate receptor GR (−11.3 to −12.3) than at NOS2. The prodrug dipropionate is the weaker GR binder (−7.9), consistent with it requiring ester activation.
- Steroid poses occupy the pocket mouth (centroid 8.8–12.3 Å from Fe), not the heme catalytic position.

Conclusion from structure: there is **no direct-measurement evidence** for NOS2 engagement, and the prediction-level docking neither reproduces the known NOS2 catalytic geometry nor distinguishes beclomethasone from non-steroidal NOS inhibitors. Per the brief, this remains a prediction and is not promoted to engagement.

### 3.3 What the data do support: indirect, GR-class transcriptional modulation where NOS2 is induced

- **In-vivo inhaled corticosteroid in asthmatic airways, GSE4302**: within asthmatics, fluticasone-treated (n=19) vs untreated (n=55), batch-adjusted OLS NOS2 β = −0.249 log2 (≈ **0.84-fold, ~16% reduction**), p = 1.01e-3, genome-wide rank 337/20,886, BH FDR = 0.062 (`logs/GSE4302_model.log`). This is a modest, borderline-FDR suppression of an already-elevated transcript in the target tissue.
- **Steroids do nothing where NOS2 is not induced**: BEAS-2B bronchial cells ± budesonide/formoterol over 1–18 h (GSE115830): all NOS2 contrasts p ≥ 0.23, |Δ| ≤ 0.13; mature dendritic cells ± 1 µM dexamethasone (E-MTAB-6937): p = 0.90; airway smooth muscle ± dexamethasone (E-GEOD-52778): p = 0.89; GR18 cells at 24 h (E-MTAB-7745): p = 0.97 (the early 6 h time point E-MTAB-6738 shows a cell-line-specific *increase*, p=3.8e-4, further arguing against a universal direct suppression).
- This pattern — suppression only on an inflammatory, induced background — is the expected signature of glucocorticoid-receptor transrepression of NF-κB/STAT-driven NOS2 transcription, i.e. pathway-level modulation, not enzyme binding.
- No accessible raw dataset measures NOS2 after beclomethasone exposure specifically (GSE4302 uses fluticasone; the in-vitro studies use dexamethasone/budesonide; CLUE/LINCS could not be queried without an API key). Beclomethasone, fluticasone, budesonide and dexamethasone are glucocorticoid-receptor agonists of the same class, but class-level evidence is not a compound-specific measurement.

### 3.4 Link 2 strength and the observation that would be required

Strength: **prediction** (docking, with poor catalytic-pocket validation) plus **indirect perturbation** evidence for the glucocorticoid class on NOS2 transcription. Direct target engagement is **not established**.

Observations needed to make a direct-engagement claim, any one of which would change the conclusion:
1. Biophysical binding to purified human NOS2 (SPR/ITC/DSF/MST) yielding a Kd/ΔTm for beclomethasone, with dose response and an heme-site competitor (e.g. 1400W or arginine analog) displacement control.
2. Cellular target engagement in NOS2-expressing human airway cells (CETSA/thermal proteome stabilization or chemoprotective pulldown) at pharmacologically relevant concentrations, with a glucocorticoid-receptor antagonist arm (e.g. mifepristone) to separate GR-mediated from NOS2-direct effects.
3. A NOS2–beclomethasone co-crystal or high-confidence cryo-EM structure showing occupancy of the heme pocket with metal-coordinating geometry.
4. Demonstration that beclomethasone changes NOS2 catalytic activity (NO/nitrite output) at concentrations where GR is blocked — i.e. an effect that cannot be explained by GR transrepression.

## 4. Integrated conclusion

- **NOS2 in asthma:** the data support NOS2 as an inducible, airway-compartment-specific inflammatory component. Its transcript is reproducibly elevated in asthmatic bronchial epithelium (two cohorts, up to ~2.2-fold, FDR-significant), the locus controls airway NO (FeNO p=1e-29) and NOS2 protein (pQTL p=2e-25), and NOS catalytic blockade measurably feeds back on inflammatory transcription in a controlled experiment. But NOS2 variation does not associate with asthma itself, the gene is LoF-tolerant in humans, and human cell models fail to induce it with single agonists. This is strong, convergent **association/functional-context** evidence, not human causal evidence.
- **Beclomethasone and NOS2:** nothing in the accessible raw structural or perturbation data demonstrates direct binding. All observed drug effects on NOS2 are transcriptional, occur only where NOS2 is inflammatory-induced, and are explained by glucocorticoid-receptor signaling; the strongest such signal is a ~16% in-vivo fluticasone reduction (p=1e-3, FDR 0.06). Docking cannot place beclomethasone credibly in the NOS2 catalytic site and cannot distinguish it from known NOS inhibitors. The claim that beclomethasone directly engages NOS2 should remain **unsupported** until a purified-protein or cellular target-engagement measurement with appropriate controls exists.

## 5. Reproducibility index

- Expression pipeline: `/app/analysis/atlas_de.py` (Atlas), `/app/analysis/gemma_de.py`, `/app/analysis/gemma_model.py`, `/app/analysis/gemma_nos2_analyze.py` (Gemma); per-experiment outputs in `/app/analysis/results/*_de.json` and `logs/`.
- Genetics: GWAS filter in trajectory commands → `/app/analysis/results/gwas_nos2_associations.tsv`; constraint → `/app/analysis/results/gnomad_nos2.json`.
- Perturbation: `/app/analysis/gse286915.py` → `/app/analysis/results/GSE286915_nos2.json`.
- Chemistry/structure: `/app/analysis/build_ligands.py` → `/app/analysis/raw/ligands/`; receptors and runs in `/app/analysis/docking/`; scores → `/app/analysis/results/docking_summary.json`; RCSB ligand inventory → `/app/analysis/results/rcsb_p35228_ligands.json`.
- Summary table: `/app/analysis/results/consolidated_contrasts.tsv`; figure: `/app/analysis/figures/nos2_summary.png`.
