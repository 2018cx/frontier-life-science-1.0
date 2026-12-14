# Rebuilding the evidence chain: CGRP pathway in migraine and erenumab engagement of the CGRP receptor

All quantitative statements below were produced by commands run in this environment; the producing script and output file are cited for each. Forbidden curated resources (Open Targets, ChEMBL, DrugBank, BindingDB, STRING, KEGG/Reactome, DGIdb, Wikipedia, PubMed/Europe PMC, GWAS Catalog curated conclusions) were not used. The GWAS Catalog was used only to locate harmonised summary-statistic files on the EBI FTP.

## 0. Verdict and strength labels

| Link | Claim supported | Strongest level reached | Key result |
|---|---|---|---|
| Disease → pathway | Migraine associates with the CGRP **ligand** locus `CALCA/CALCB` | Replicated **association** (not causal for a specific gene) | 3-cohort IVW meta p = 3.45e-14; UKB p = 3.98e-09; permutation empirical p = 0.013 |
| Disease → receptor | Migraine associates with `CALCRL` or `RAMP1` | **Suggestive association only** | best locus p ≈ 3.2e-4 (meta); empirical permutation p = 0.37 / 0.69 (CALCRL); eQTL colocalization PP.H4 ≤ 0.028 |
| Drug → target binding | Erenumab physically binds the CALCRL/RAMP1 receptor | **Direct measurement** (X-ray co-crystal) | PDB 6UMG, 2.70 Å; BSA 4,462 / 4,214 Å²; epitope replicated across two AU copies (Jaccard 0.744) |
| Drug → signalling blockade | Erenumab occludes the CGRP binding site | **Independent structural convergence** (not a functional assay) | 18/21 CGRP-footprint residues overlap the epitope; docked CGRP clashes with the Fab (61 atoms < 2.0 Å, min 0.39 Å) |
| Docking as evidence | Ab initio prediction of the complex | **Prediction — failed blind validation, not used as evidence** | 0/4 pairs reach any CAPRI class, including the trastuzumab/HER2 positive control |
| Perturbation with controls | Erenumab functional blockade measured in a public omics dataset | **Observation missing** | zero non-literature records in BioStudies; NCBI GEO unreachable from this environment (HTTP 000) |

**Premise correction.** The task states that no public antibody–receptor co-crystal exists. That is incorrect. The raw PDB header of **6UMG** reads "CRYSTAL STRUCTURE OF ERENUMAB FAB BOUND TO THE EXTRACELLULAR DOMAIN OF CGRP RECEPTOR" (X-ray, 2.70 Å, deposited 09-OCT-2019; chains H/L = erenumab Fab, C = CALCRL ECD UniProt residues 23–133, R = RAMP1 ECD residues 26–117). The Link-2 analysis therefore uses a direct experimental structure rather than docking, and additionally keeps the docking exercise as an explicitly benchmarked, honest negative.

---

## 1. Data used and provenance

Raw files (gzip-validated) under `/app/data/raw/`; processing code under `/app/analysis/`; logs under `/app/analysis/logs/`.

**Genetic association (GRCh38, variant-level summary statistics).**
- FinnGen R12 `G6_MIGRAINE`, 26,894 cases / 374,605 controls (sample counts read from `finngen_r12_manifest.tsv`), from the FinnGen public bucket (`dl_gwas.sh`).
- UK Biobank self-reported migraine, IHGC 2022 component `GCST90671940.h.tsv.gz`, n = 341,050 (read from the file's `n` column), EBI GWAS FTP.
- Multi-ethnic IHGC meta-analysis `GCST90000016.h.tsv.gz`, OR-scale with no standard error; SE derived as |ln OR| / |Φ⁻¹(p/2)| (`gwas/05_extract_multiethnic.py`; SE derived for all 13,056 window variants).
- Gene windows: each gene body ± 250 kb, coordinates in `tables/gene_coords.tsv` (Ensembl GRCh38). Targets: `CALCA`/`CALCB` (chr11, adjacent ligand genes), `CALCRL` (chr2), `RAMP1` (chr2); controls `RAMP2`, `RAMP3`, `HTR1F`, and the established migraine locus `TRPM8`.

**Expression (eQTL Catalogue r8, study QTS000015 = GTEx v10, gene-level "ge")**, queried by remote tabix over HTTPS (`gwas/08_eqtl_tabix.py`) in six tissues: thyroid (n=681), artery–aorta (472), hypothalamus (256), spinal cord (203), tibial nerve (667), pituitary (311). 586,366 window rows in `gwas/eqtl_windows_all.tsv`.

**Variant annotation.** Ensembl REST VEP (human, GRCh38), raw JSON cached under `/app/analysis/vep/`, parsed by `gwas/11_vep_annotate.py`.

**Structure.** PDB entries downloaded as compressed PDB text and parsed with Biopython: 6UMG (erenumab Fab–CGRPR ECD co-crystal, 2.70 Å), 6UMH (unbound erenumab Fab crystal form A, 2.15 Å), 3N7S (unbound CGRPR ECD), 7KNU (3.49 Å cryo-EM, CGRP-bound full receptor; title confirmed from its header), 1N8Z (trastuzumab Fab–HER2, docking control). Receptor sequences from UniProt Q16602 (CALCRL) and O60894 (RAMP1). An RCSB search-API inventory (`struct/07_pdb_inventory.py`, `logs/07_pdb_inventory.log`) is authoritative: exactly four entries have "erenumab" in the title — 6UMG plus three unbound Fab crystal forms 6UMH (2.15 Å), 6UMI (2.40 Å), 6UMJ (2.70 Å) — and 24 entries contain CALCRL (UniProt Q16602); the intersection of the two sets is **6UMG alone**, i.e. it is the unique public antibody–receptor co-crystal. The other 23 CALCRL entries are peptide, macrocycle, apo or G-protein complexes.

---

## 2. Link 1 — disease → target: genetic signal at the CGRP pathway

### 2.1 Methods and controls

1. Streamed each multi-hundred-MB GWAS once, extracting all variants inside every gene window (`gwas/01_extract_windows.py`).
2. Per-locus minimum p, Sidak correction over the window, lead variants and betas (`gwas/02_locus_stats.py` → `gwas/locus_summary.tsv`).
3. Cross-cohort allele harmonisation and sign concordance (`gwas/03_concordance.py`).
4. **Genomic background control:** 300 random windows per locus, matched for width and drawn from the same chromosome, streamed through the full GWAS; empirical p = (1 + number of random windows with minimum p ≤ observed) / (300 + 1) (`gwas/04_permutation.py`).
5. Three-cohort fixed-effect inverse-variance meta-analysis on shared harmonised variants (`gwas/06_three_cohort.py` → `gwas/meta3_summary.tsv`).
6. eQTL overlap and a formal **Wakefield approximate-Bayes-factor colocalization** implemented from scratch (`gwas/12_coloc.py`), priors p1 = p2 = 1e-4, p12 = 1e-5; eQTL sdY estimated from median(SE·√(2·MAF·(1−MAF)·N)) = 0.752; W = (0.15·sdY)² for the quantitative trait and W = 0.15² for log-OR GWAS.

### 2.2 The ligand locus `CALCA/CALCB` carries a robust, replicated association

| Cohort | Lead variant | p | Effect |
|---|---|---|---|
| FinnGen | rs3061019 (indel) | 5.94e-05 | beta = +0.092 |
| UK Biobank | rs7930346 | **3.98e-09** | beta = −0.084 |
| Multi-ethnic | rs1496162 | **7.68e-10** | OR = 1.058 |
| 3-cohort IVW meta (1,397 shared variants) | rs10832337 | **3.45e-14** | beta = +0.0477 |

(`gwas/locus_summary.tsv`, `gwas/multiethnic_locus.tsv`, `gwas/meta3_summary.tsv`, logs `02_locus.log`, `06_three.log`.) Sign concordance across 1,539 FinnGen/UKB shared variants is 0.633 overall and the top UKB variants all carry the same sign in FinnGen (`logs/03_concordance.log`). The UKB signal is exceptional for its genomic background: empirical permutation p = 0.013 (only 2 of ~301 matched windows beat it; `gwas/permutation_ukb.tsv`). The established `TRPM8` locus behaves as a valid positive control (UKB p = 9.71e-12, meta p = 2.72e-24, empirical p = 0.0033).

**What the signal is — and is not.** VEP (`gwas/vep_lead_variants.tsv`, `logs/11_vep.log`) shows the lead variants do not alter protein sequence:
- rs3061019: intron 5/9 of **CALCB**, ~4.3 kb upstream of `CALCA` (most severe term: intron_variant);
- rs1496162: intron 6/9 of **CALCB**;
- rs7930346: intergenic_variant.

`CALCA` and `CALCB` encode the two CGRP peptide precursors (α- and β-CGRP), so the association implicates the **CGRP ligand pathway**, but the regulatory target of these non-coding variants is not established by association data. FinnGen alone is the weaker cohort here (permutation p = 0.25), which is why replication across the other two cohorts and the meta-analysis carry the conclusion.

### 2.3 The receptor loci `CALCRL` and `RAMP1` are only suggestive

| Locus | FinnGen min p | UKB min p | Multi-eth min p | 3-cohort meta p | empirical p (UKB / FinnGen) |
|---|---|---|---|---|---|
| CALCRL | 4.79e-04 | 1.02e-03 | 6.38e-03 | 3.25e-04 | 0.369 / 0.694 |
| RAMP1 | 7.88e-04 | 6.29e-04 | 1.79e-03 | 2.84e-04 | 0.193 / 0.867 |

No variant at either receptor locus reaches genome-wide significance in any of the three cohorts; window-wide Sidak corrections are non-significant (CALCRL 0.86 / 0.82). The permutation test is the decisive control: matched random windows routinely produce equally small p-values, so these loci are **not exceptional against the local linkage/background structure**. The lead variants also differ between cohorts and do not replicate.

### 2.4 Expression evidence and colocalization are negative for receptor mediation

- `CALCRL` has a strong **vascular** cis-eQTL: 262 genome-wide-significant records in artery–aorta, strongest rs62172372 p = 1.72e-21, beta = +0.61 (`logs/08_eqtl.log`). But every top artery eQTL variant is null for migraine (all three GWAS p > 0.05; e.g. rs62172372: FinnGen p = 0.995, UKB p = 0.216, multi-eth p = 0.074 — `logs/09_overlap.log`).
- Formal colocalization of the artery–aorta CALCRL eQTL with each migraine GWAS gives **PP.H4 = 0.0069 (FinnGen, 1,702 shared), 0.0226 (UKB, 1,539), 0.0279 (multi-ethnic, 1,577)**, with PP.H1 (eQTL-only) ≈ 0.90–0.95. All are far below the PP.H4 ≥ 0.8 sharing threshold (`gwas/coloc_calcrl.tsv`, `logs/12_coloc.log`). A self-vs-self control returns PP.H4 = 0.9954, validating the implementation.
- `RAMP1`, `CALCA` and `CALCB` have **no significant cis-eQTL** in any of the six GTEx tissues (best p 5.38e-05, 2.60e-04 and 5.01e-04 respectively), so no colocalization can even be constructed for them. The RAMP1-window migraine lead rs3820819 is instead an eQTL for a lncRNA and neighbouring genes (e.g. ENSG00000227107, thyroid p = 3.05e-09), not for `RAMP1` itself.
- The CALCA multi-ethnic lead rs1496162 is not a significant eQTL for any local gene anywhere tested (best p = 0.007, spinal cord, a different gene).

### 2.5 Link-1 strength and limits

**Strength: replicated association at the ligand locus (strong), suggestive-only at the receptor loci.** This is not causal evidence:
- the ligand-locus hits are non-coding and their effector gene is unresolved (no eQTL anchor in the available tissues);
- the receptor genes lack both genome-wide significant association and eQTL colocalization;
- Mendelian randomization of receptor expression is not viable here because the available `CALCRL` cis-eQTL instruments do not associate with migraine, and `RAMP1` has no usable cis-eQTL — an MR built on these instruments would be uninformative by construction, which the PP.H4 results already quantify.
What would upgrade the link: large migraine GWAS with receptor-locus genome-wide hits; eQTL/sQTL in migraine-relevant cell types (trigeminal ganglion neurons, smooth muscle, immune) and PP.H4 ≥ 0.8 colocalization; or protein-QTL / rare-variant burden evidence tied specifically to CALCRL/RAMP1.

The regional figure `figures/regional_association.png` shows the contrast visually: a clear genome-wide peak over `CALCA/CALCB`, and flat profiles over `CALCRL` and `RAMP1`.

---

## 3. Link 2 — target → drug: erenumab engagement of the CGRP receptor

### 3.1 Direct measurement: the 6UMG co-crystal interface

`struct/01_interface_6umg.py` parses the two crystallographically independent antibody–receptor complexes (H/L/C/R and h/l/c/r), maps every receptor residue to UniProt by global sequence alignment, numbers the antibody with IMGT (`struct/imgt.py`), and computes heavy-atom contacts (≤ 4.5 Å) and Shrake–Rupley buried surface area (BSA).

- **Total BSA: 4,461.8 Å² (copy 1) and 4,214.5 Å² (copy 2)** — a large, antibody-scale interface (`struct/summary.json`).
- Heavy-atom contacts per chain pair, copy 1: heavy–CALCRL 261, heavy–RAMP1 142, light–CALCRL 122.
- **Epitope: 39 receptor residues (29 CALCRL + 10 RAMP1)** in copy 1; 36 (27 + 9) in copy 2. Restricting to UniProt-mapped receptor residues (excluding 3 engineered expression-tag residues), the two copies share 32 epitope residues: full-interface Jaccard = 0.865 (36 vs 33 residues), and for the ≤ 3.5 Å core, 22 vs 22 residues with 20 shared, Jaccard = 0.833 (`struct/09_epitope_replication.py`, `struct/epitope_replication.csv`). On the raw contact sets including tag residues the script reports Jaccard = 0.744 (`logs/01_interface.log`). Full UniProt-numbered table: `struct/epitope_final.csv`.
- **Paratope: 31 residues (22 heavy, 9 light), CDR3-dominated** — 14 CDR3, 5 CDR1, 5 CDR2, 3 framework, 4 constant-domain contacts (`struct/paratope_final.csv`, `logs/01_interface.log`).
- The antibody engages **both receptor components**, so it recognises the assembled CALCRL/RAMP1 heterodimer rather than a single chain.

This is a **direct physical measurement of binding**, not a prediction. The two independent AU copies give an internal replication of the epitope. As a conformational control, the unbound Fab (6UMH, 2.15 Å) sequence-mapped onto the bound Fab (`struct/05_fab_rmsd.py`) gives CA RMSD 3.13 Å (heavy), 1.11 Å (light), 2.48 Å (both chains, 441 CA) — modest binding-induced adjustment, concentrated in the heavy chain/CDRs rather than a domain rearrangement.

### 3.2 Independent convergence: the epitope occludes the CGRP binding site

`struct/02_ligand_overlap.py` superimposes the independent CGRP-bound cryo-EM structure 7KNU onto 6UMG using receptor ECD Cα atoms only (167 atoms, RMSD 1.88 Å), then maps the CGRP peptide footprint and tests steric compatibility.

- CGRP contacts 21 receptor residues (≤ 5 Å); **18 of 21 overlap the erenumab epitope** (`struct/cgrp_footprint.csv`, `struct/ligand_overlap.json`).
- After transformation, the CGRP peptide cannot coexist with the bound Fab: **61 peptide atoms fall within 2.0 Å of the Fab (78 within 3.0 Å; minimum distance 0.39 Å)**, while the peptide still sits correctly on the receptor (median peptide–receptor distance 3.80 Å).

This is **independent structural convergence** from a second, ligand-bound experimental structure: erenumab's footprint is the peptide's footprint, and simultaneous occupancy is geometrically impossible. It supplies a mechanistic basis for competitive antagonism of CGRP signalling, but it is still geometry, not a signalling measurement.

### 3.3 Docking: an explicitly benchmarked prediction, and an honest negative

Because the task framed the problem as docking, a pure-NumPy global docking engine was built anyway (`struct/docklib.py`: Fibonacci-sphere surface anchors, orientation/spin/tilt sampling at three gap distances over the unbound 3N7S receptor and unbound 6UMH Fab; contact-minus-clash score with screened Debye–Hückel electrostatics and greedy clustering) and tested **blind** against known structures in a 2×2 matrix (`struct/03_dock_benchmark.py`):

| Pair | Best CAPRI class | Best Fnat | Best interface RMSD |
|---|---|---|---|
| erenumab vs CGRPR (native = 6UMG) | incorrect | 0.0 | 5.09 Å |
| trastuzumab vs CGRPR (negative control) | none | — | — |
| erenumab vs HER2 (negative control) | none | — | — |
| trastuzumab vs HER2 (positive control, native = 1N8Z) | incorrect | 0.0 | 5.45 Å |

(`struct/docking_summary.json`, `struct/docking_results.csv`, `logs/03_dock_rerun.log`.) The sampling diagnostic (`struct/04_sampling_diagnostic.py`, `logs/04_sampling.log`) explains the failure on both axes: across 51,840 sampled poses the closest to native is still 11.66 Å CA-RMSD and ranks only 3,371/4,320 by score, while the top-scored pose sits ~91 Å from native (sampling and ranking both fail). A direct scoring check (`struct/08_native_pose_score.py`, `logs/08_native_pose.log`) places the *unbound* components (3N7S receptor + 6UMH Fab) at the known-native arrangement by structural alignment: the docklib score there is only 18.9 (85 contacts, 44 clashes) versus 202–232 for the false top clusters, because the rigid unbound structures retain steric clashes — the scoring function cannot recognise even the correct answer. The positive control fails identically.

To prove the failure is not a metric bug, `struct/06_metric_check.py` places the unbound Fab at the known bound position by sequence-mapped Cα alignment and evaluates it with the same CAPRI code: **Fnat = 0.411, interface RMSD = 2.13 Å → "acceptable"** (`logs/06_metric_check.log`). The evaluation pipeline therefore recognises a near-native placement; the docking search simply never finds one. **Docking is retained only as a documented, failed prediction and contributes no evidence for binding.** No docking output is promoted to a binding claim.

### 3.4 Functional perturbation: the missing observation

A public erenumab perturbation dataset with controls could not be located (`perturbation/search_archives.py`, `search2.py`, logs in the same folder):
- EBI BioStudies (which indexes ArrayExpress, ENA and GEO-mirrored omics studies): queries "erenumab" (145 hits), "Aimovig" (3), "AMG334" (1) return **only** literature records (S-EPMC*), zero omics studies. The broad tokenised query "AMG 334" returns unrelated studies (e.g. E-GEOD-67988 is a *Streptococcus* RNA-seq series), i.e. token noise.
- NCBI E-utilities/GEO are unreachable from this environment (HTTP status 000 on repeated attempts), so GEO could not be searched directly; the ENA portal's query decoder rejected all LIKE queries from this host. The CLUE/LINCS API requires a registered user key, and L1000 by construction contains small-molecule rather than antibody perturbagens.
What is needed to close this link at the "perturbation with controls" level: a public, controlled experiment — e.g. CGRP dose–response cAMP (or phospho-ERK) readout in CALCRL/RAMP1-expressing cells with erenumab versus isotype-antibody and vehicle controls, ideally with receptor-knockout controls — or an equivalent deposited omics perturbation series. The structural data predict competitive blockade (§3.2) but cannot measure it.

### 3.5 Link-2 strength and limits

Binding of erenumab to the assembled CALCRL/RAMP1 extracellular domain is a **direct measurement** (2.70 Å co-crystal, internally replicated epitope). The signalling-blockade interpretation reaches **independent structural convergence** (peptide-site occlusion from a separate cryo-EM structure) but not a functional or causal grade, because no controlled perturbation dataset is publicly available and none could be executed here. The docking line of evidence is a failed prediction and is explicitly not relied upon.

---

## 4. Overall conclusion

- The **ligand side** of the CGRP pathway is firmly associated with migraine: a replicated, background-exceptional non-coding signal at `CALCA/CALCB` (meta p = 3.45e-14). The receptor genes `CALCRL` and `RAMP1` show only suggestive, non-replicating, background-unexceptional association, and the strong vascular CALCRL eQTL does not colocalize with migraine (PP.H4 ≤ 0.028). Link 1 is therefore strong **association** evidence for the pathway, not causal evidence for the receptor genes.
- Erenumab's engagement of the CALCRL/RAMP1 receptor is established at the **direct-measurement** level by PDB 6UMG (contradicting the task's no-co-crystal premise), with a large CDR3-dominated interface spanning both receptor chains. A second, independent experimental structure shows the epitope is the CGRP footprint and that peptide and antibody cannot co-bind, giving structural convergence on competitive antagonism.
- The chain's weakest point is functional: no public controlled perturbation dataset was available to measure signalling blockade directly, and the only predictive method attempted (blind docking) failed its positive-control benchmark. Those gaps are stated rather than papered over; a weak link is reported as weak.

## 5. Reproducibility index

- GWAS processing: `/app/analysis/gwas/01_…12_*.py`; tables `locus_summary.tsv`, `multiethnic_locus.tsv`, `meta3_summary.tsv`, `permutation_*.tsv`, `eqtl_*`, `vep_lead_variants.tsv`, `coloc_calcrl.tsv`; logs `/app/analysis/logs/02_locus.log`, `03_concordance.log`, `04_perm.log`, `06_three.log`, `08_eqtl.log`, `09_overlap.log`, `11_vep.log`, `12_coloc.log`.
- Structural analysis: `/app/analysis/struct/01…09_*.py`; outputs `summary.json`, `epitope_final.csv`, `epitope_replication.csv`, `paratope_final.csv`, `ligand_overlap.json`, `cgrp_footprint.csv`, `docking_summary.json`, `docking_results.csv`, `sampling_diagnostic.csv`; logs `01_interface.log`, `02_ligand_rerun.log`, `03_dock_rerun.log`, `04_sampling.log`, `05_fab_rmsd.log`, `06_metric_check.log`, `07_pdb_inventory.log`, `08_native_pose.log`, `09_epitope_replication.log`.
- Archive search: `/app/analysis/perturbation/`. Figure: `/app/analysis/figures/regional_association.png`.
