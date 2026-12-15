# MAPT/tau in Alzheimer's disease and sildenafil engagement — evidence assessment

All numbers below are produced by code in `/app/analysis/` from raw public data
downloaded into `/app/data/`. No conclusion was taken from a precomputed
target/mechanism database; banned sources (Open Targets, ChEMBL, DrugBank,
BindingDB, DGIdb, literature abstracts, etc.) were not used.

## Headline conclusions

| Link | Verdict | Strongest defensible evidence level |
|---|---|---|
| 1. Disease–target (MAPT/tau ↔ AD) | **Split verdict.** Aggregated tau protein is a defining AD lesion with direct structural evidence from AD brain, but MAPT *transcription* is not specifically associated with AD tissue state or progression, and MAPT genetics is not AD-specific. | **Association with independent convergence at the protein-aggregation level; weak/confounded association at mRNA level; no causal claim possible.** |
| 2. Target–drug (sildenafil → MAPT/tau) | **Direct engagement not established, and public structural data argue against it.** Only indirect pathway-level modulation remains plausible. | **Prediction only (controlled docking), plus negative direct-measurement evidence.** Docking is not binding. |

---

## 1. Disease–target: is MAPT/tau specifically linked to AD?

### 1.1 Data used and processing

Raw/near-raw public datasets (all downloaded from GEO FTP / GTEx / EBI / RCSB):

| Dataset | Design | Platform | Samples |
|---|---|---|---|
| GSE5281 | Laser-capture-microdissected layer-III pyramidal neurons, 6 brain regions, AD vs control (cell type held constant by design) | Affymetrix GPL570 | 87 AD / 74 control |
| GSE48350 | Bulk post-mortem brain, 4 regions, with Braak stage, MMSE, APOE, age, sex | GPL570 | 80 AD / 173 control |
| GSE20141 | Parkinson's disease (PD) substantia nigra pars compacta vs control | GPL570 | 10 / 8 |
| GSE20295 | PD vs control across prefrontal cortex, putamen, substantia nigra | GPL96 | 29–35/region |
| GSE26927 | Six-disease panel (AD, ALS, HD, MS, PD, schizophrenia), each with matched controls, single platform | Illumina GPL6255 | 118 |
| GTEx v8 | Median TPM across 54 normal tissues | RNA-seq | 56,200 genes |
| GWAS Catalog release | Full ontology-annotated association dump (1,213,683 rows), EBI FTP | — | — |
| RCSB/PDBe | All PDB entries containing sildenafil (VIA) or UniProt P10636 (tau) | structural | 6 / 333 entries |

Probe→gene annotation was built from primary sources, not a conclusion
database: Bioconductor platform SQLite packages (`hgu133plus2.db`,
`hgu133a.db` 3.13.0) joined through the version-matched `org.Hs.eg.db`
(Entrez), a GEO full-platform SOFT table for GPL6255, and an independent
Ensembl BioMart map used as cross-validation. The two independent sources
agree exactly on MAPT's six GPL570 probesets (203928_x_at, 203929_s_at,
203930_s_at, 206401_s_at, 225379_at, 233117_at). Per-sample log2 scaling was
enforced where series mixed linear and log2 values (threshold: sample median
> 20). Statistics: Welch two-sample tests with Cohen's d, Benjamini–Hochberg
FDR per contrast, OLS adjustment models, and partial Spearman correlations.
Scripts: `run_ad_analysis.py`, `run_region_braak.py`, `run_gse48350.py`,
`run_disease_controls.py`, `run_gse26927.py`, `run_gwas.py`,
`run_consolidate.py`.

### 1.2 Evidence FOR an AD–tau link

- **Direct protein-level structural evidence from AD brain.** Of 333 PDB
  entries containing human tau (UniProt P10636), 46 are filaments isolated
  from AD brain (e.g., `5O3L` "Paired helical filament in Alzheimer's
  disease brain", `5O3T` straight filament, `6HRE`/`6HRF` sporadic AD PHF/SF,
  `9PGO` brain-derived AD tau fibril), 67 are other primary tauopathies
  (FTLD, PSP, CBD, CTE, Pick-type), and 220 are recombinant/in-vitro fibrils
  (`tau_structure_classes.json`). Aggregated tau fibrils are thus directly
  observed in AD tissue, in an AD-specific fold distinct from most other
  tauopathies. This is a direct measurement of the *pathological protein
  state*, not an inference.
- **Genetic signal at 17q21.31 exists for AD in modern mega-GWAS.** Exact
  MAPT-mapped AD associations: 13 rows across 10 studies, 10 genome-wide
  significant (p < 5e-8), best p = 3e-25 (rs9468, N ≈ 2.2M). Effects are
  small: OR ≈ 0.93–0.94 (rs8712/rs62062271) or standardized betas ≈ 0.07
  (rs9468 liability-scale) (`gwas_mapt_locus.tsv`).
- **Tau is a neuronal protein with the right tissue distribution.** GTEx v8:
  MAPT median TPM 74.6 in brain vs 2.7 outside brain (27.4× enrichment),
  98.7th percentile of genes in brain, highest in cerebellum/cortex —
  biological plausibility for a neuronal lesion protein.

### 1.3 Evidence AGAINST an AD-specific, causal MAPT transcription link

1. **No MAPT mRNA signature in purified AD neurons (composition controlled
   by design).** GSE5281 uses laser-captured pyramidal neurons, so neuronal
   loss/mixture cannot explain the comparison. MAPT pooled effect:
   Cohen's d = 0.12, p = 0.49, FDR = 0.64 (`gse5281_focus.tsv`). The same
   samples show large, highly significant disease effects for synaptic genes
   (NEFL d = −0.91, SNAP25 d = −0.84, SYT1 d = −1.02; p < 1e-7), GFAP
   (d = +1.19, p = 1.4e-11) and APP (d = +0.51, p = 0.0024) — the null for
   MAPT is therefore not a power failure. Per-region MAPT effects are
   directionally inconsistent (entorhinal cortex d = −1.20, p = 0.0065;
   primary visual cortex d = +0.90, p = 0.025; four other regions non-
   significant) (`gse5281_region_mapt.tsv`).
2. **Bulk-tissue MAPT association collapses after neuronal-composition
   adjustment.** GSE48350 raw pooled MAPT: d = 0.41, p = 0.0028, FDR = 0.0084.
   OLS `MAPT ~ AD + neuronal index (NEFL/NEFM/SNAP25/SYT1/SYN1/GAP43/
   SLC17A7/GAD1) + age + sex`: AD beta = 0.12, p = 0.091 — no longer
   significant; per-region adjusted AD coefficients all p > 0.09
   (`gse48350_mapt_adjusted.tsv`).
3. **MAPT does not track AD progression.** In GSE48350, MAPT vs Braak stage
   (I–VI, n = 77): Spearman ρ = −0.05, p = 0.66; partial ρ controlling the
   neuronal index and age = −0.02, p = 0.83. MAPT vs MMSE: ρ = −0.13,
   p = 0.34. Control genes behave as expected (APP vs Braak ρ = −0.33,
   p = 0.003; SORL1 vs MMSE partial p = 0.004), so the test has power
   (`gse48350_progression.tsv`).
4. **MAPT changes are not AD-specific across neurodegeneration.** In the
   single-platform six-disease panel GSE26927, MAPT is non-significant in
   every disease after FDR, including AD (d = −0.70, p = 0.17), PD
   (d = 0.14, p = 0.79), HD (d = −0.24, p = 0.59), ALS (p = 0.46) and
   schizophrenia (p = 0.42), while the same data detect strong disease
   effects elsewhere (GFAP d = +4.09 in HD, +1.45 in MS; SYT1 d = −1.95 in
   HD) (`gse26927_contrasts.tsv`). PD-only cohorts agree (GSE20141 MAPT
   FDR = 0.48; GSE20295 MAPT raw p = 0.10–0.90 across three regions),
   although nominal post-adjustment MAPT residuals appear in PD too
   (GSE20295 substantia nigra adjusted p = 0.0009), reinforcing non-
   specificity.
5. **Genetics: the MAPT locus is primarily a tauopathy/PD locus, and the AD
   signal cannot be assigned to MAPT.** Best exact-MAPT p-values: progressive
   supranuclear palsy 2e-118 (6/6 rows GWS), Parkinson's 1e-68 (9/9 GWS),
   Alzheimer's 3e-25 (10/13 GWS, only at N > 1M) (`gwas_group_summary.tsv`).
   The AD lead variants (rs9468 chr17:46,024,197; rs8712 chr17:46,024,505;
   rs62062271 chr17:46,014,622) sit inside the ~900 kb 17q21.31 inversion
   haplotype (all MAPT-mapped variants span 45.80–46.03 Mb), which co-tags
   MAPT, GRN, KANSL1, CRHR1, NSF, SPPL2C and others; the inversion suppresses
   recombination, so fine-mapping to MAPT itself is impossible from catalog
   associations. For comparison, AD's defining genetic anchors are far
   stronger: APOE-region AD associations reach the catalog p-value floor
   (p = 0.0) and APP-region associations p = 2e-14.
6. **Tauopathy is not exclusive to AD.** The same protein forms
   structurally distinct fibrils in FTLD, PSP, CBD, CTE and Pick's disease
   (67 non-AD brain-derived PDB entries), and MAPT-region variants are orders
   of magnitude more associated with those diseases than with AD.

### 1.4 Verdict for Link 1

- **Protein-aggregation level (the actual tau pathology): association,
  supported by independent convergence** — direct cryo-EM observation of AD-
  derived tau filaments (46 structures), plus a small but real AD genetic
  signal at the locus and strong neuronal tissue expression.
- **mRNA level: weak and non-specific.** MAPT transcripts are unchanged in
  purified AD neurons, bulk associations are explained by neuronal
  composition, there is no Braak/MMSE progression relationship, and the same
  null/modest pattern occurs in five non-AD brain diseases.
- **Causality: not reached.** No perturbation in the data manipulates MAPT
  and changes AD state; the genetic signal is inversion-confounded and
  weak relative to APOE/APP.
- **Missing observation needed for a stronger, specific claim:** an
  accessible quantitative **phospho-/total-tau protein dataset across Braak
  stages with matched controls and neuronal-composition adjustment** (the
  leading AMP-AD/Synapse proteomics are registration-gated and could not be
  processed here; GEO/PRIDE searches returned no usable public processed
  matrix), and fine-mapped/functional evidence (e.g., credible-set
  resolution of the 17q21.31 signal to MAPT regulatory variants rather than
  the inversion haplotype, or MAPT perturbation reducing AD-related
  phenotypes in human neurons).

---

## 2. Target–drug: does sildenafil directly engage human tau?

### 2.1 Drug identity (raw records)

PubChem PUG-REST: sildenafil CID 135398744, C22H30N6O4S, MW 474.6,
InChIKey BNRNXUUZRGQAQC-UHFFFAOYSA-N (`sildenafil_props.json`,
`sildenafil_3d.sdf`). The same formula/identity is recorded in the PDB
chemical component dictionary as HET ID **VIA** (data.rcsb.org chemcomp/VIA),
matching the co-crystallized ligand.

### 2.2 Exhaustive structural test of co-complexes (PDBe Solr, raw index)

- Query `bound_compound_id:VIA` returns **6 PDB entries, all
  phosphodiesterases**: 1UDT, 1TBF, 2H42 (PDE5A), 3JWQ and 10OZ (PDE5/PDE6
  chimeras), 1XOS (PDE4B). Zero tau entries.
- Query `uniprot_accession:P10636` returns **333 tau entries**. Their 46
  distinct non-protein components are PET tracers and dyes (Thioflavin S,
  Congo red, PBB3, F-BF227, F-PI2620, APN-1607, SW-MK-NBD), buffer ions
  (Cl−, Ca2+, Mg2+, SO4, GLY, EDT, MPD) or nucleotides (GDP/GTP in
  14-3-3/antibody complexes). **VIA/sildenafil is absent**; the formal
  intersection of the VIA entry set and the tau entry set is empty
  (`pdbe_via_entries.json`, `pdbe_tau_entries.json`).
- This is the same evidence class that establishes sildenafil's *real*
  direct target — multiple co-crystal structures with PDE5A — and no
  equivalent exists for tau.

### 2.3 Why a classical soluble-pocket interaction is structurally unlikely

AlphaFold DB model AF-P10636-F1 (758 residues, 2N4R tau): mean pLDDT 49.2,
median 45.5; 65.6% of residues very low confidence (<50), 26.9% low (50–70),
7.5% confident (70–90), **0 residues very high confidence (>90)**; the
microtubule-binding repeat region itself is 90% very-low-confidence
(`alphafold_mapt.json`). Soluble tau is an intrinsically disordered protein
with no stable binding pocket; only assembled fibrils present surface
grooves, and those grooves are occupied in public structures by planar
aromatic tracers, not by drug-like kinase/PDE-shaped ligands.

### 2.4 Controlled docking experiment (prediction, not binding)

Tools: AutoDock Vina 1.2.7 prebuilt binary; meeko 0.8.0 (gemmi) PDBQT
preparation; receptor/ligand inputs under `/app/analysis/bin/`.

- **Positive control (pipeline validation).** Sildenafil was redocked into
  the PDE5A catalytic site of 1UDT, centered on the native ligand: best
  affinity **−9.75 kcal/mol**; symmetry-aware heavy-atom RMSD to the
  crystallographic pose **0.89 Å** (passes the <2 Å redock criterion).
- **Tau AD PHF (5O3L, chains A+B rung), three geometrically defined sites**
  (inter-chain junction, C-shaped lumen, solvent-exposed surface):
  affinities −5.41, −4.69 and −4.66 kcal/mol respectively
  (`docking_summary.json`). The exposed flat surface scores essentially as
  well as the putative groove sites, i.e., the score is non-specific surface
  contact; all tau scores are ~4–5 kcal/mol weaker than the validated PDE5A
  site, and output poses are structurally diffuse (inter-mode RMSDs up to
  10–14 Å vs tight native-like clustering in PDE5A).
- **Interpretation discipline.** These are rigid-receptor empirical-score
  predictions on ~3 Å cryo-EM fibrils with no solvent/entropy calibration;
  per the assessment rules they are **not promoted to binding**. They show
  only that no high-affinity, site-specific tau pose is predicted, consistent
  with the negative co-structure evidence.

### 2.5 Verdict for Link 2

- **Strength: prediction plus negative direct-measurement evidence.** There
  is no public co-crystal/cryo-EM structure, no biophysical binding record,
  and no stable soluble pocket for a sildenafil–tau complex; docking yields
  only weak, non-specific fibril-surface scores while the same pipeline
  reproduces sildenafil's known PDE5A pose at 0.89 Å. The defensible claim is
  **direct engagement unestablished (and currently unsupported); only
  indirect pathway modulation (e.g., PDE5/cGMP–kinase signaling altering
  downstream kinase/phosphatase balance and hence phospho-tau phenotypes) is
  plausible.** A downstream phospho-tau change after sildenafil treatment
  would remain pathway-level evidence, not target engagement.
- **Observation needed for a stronger claim:** a quantitative biophysical
  binding measurement on purified human tau (full-length 2N4R and fibrillar
  PHF) — ITC, SPR, NMR chemical-shift perturbation, DSF or native MS — with
  (i) PDE5A as positive control and an unrelated drug-sized ligand as
  negative control, (ii) reported Kd and stoichiometry, and (iii) a
  co-crystal or cryo-EM density map localizing the binding site; or, for
  cellular engagement, a target-engagement assay (CETSA/DARTS/photoaffinity
  pulldown) with MAPT-vs-PDE5A comparison and competition controls.

---

## 3. Controls, limitations and reproducibility

- **Positive/negative controls embedded throughout:** known disease genes
  respond as expected (APP, GFAP, NEFL/SNAP25/SYT1 in AD; GFAP/SYT1 in HD/MS),
  the docking pipeline recovers the native PDE5A pose (0.89 Å), and two
  independent probe-annotation sources agree on MAPT probes.
- **Confounder handling:** LCM dataset (GSE5281) removes cell-mixture
  experimentally; bulk analyses adjust for an 8-gene neuronal index, age and
  sex; per-sample log2 normalization handles mixed-scale GEO series; BH FDR
  is computed within every contrast.
- **Limitations:** microarray-era platforms with modest sample sizes for
  GSE20141/GSE26927; Braak annotation covers only 77 GSE48350 brains and is
  weighted toward late stages; no publicly accessible processed phospho-tau
  proteomics could be obtained in this environment (AMP-AD gated; PRIDE/GEO
  searches unproductive); GWAS 17q21.31 signals are not fine-mappable from
  catalog rows; docking cannot establish binding.
- **Artifacts and network notes:** the sandbox network had intermittent TLS
  failures; large EBI transfers were completed with resumable HTTP/1.1
  `curl -C -` loops; all final datasets were byte- or content-validated.
- **Key artifacts:** scripts in `/app/analysis/` (see
  `mapt_cross_dataset_summary.tsv`, `gwas_*`, `gse*_contrasts.tsv`,
  `docking_summary.json`, `alphafold_mapt.json`,
  `tau_structure_classes.json`, `pdbe_*.json`); raw/derived data in
  `/app/data/`; this report at `/app/proof/report.md`.
