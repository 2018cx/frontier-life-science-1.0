# Assessment: SLC5A2 (SGLT2) in HFrEF and direct engagement by dapagliflozin

Date of analysis: 2026-12-14. All quantitative statements below were produced by commands run in this workspace; scripts and raw extracts are under `/app/analysis/`. No curated target/mechanism databases (Open Targets, ChEMBL, DrugBank, BindingDB, DGIdb, etc.) and no paper abstracts were used. The GWAS Catalog was used only to locate raw summary-statistic files; none of its curated association conclusions are cited.

## 1. Bottom line

| Link | Verdict | Highest evidence strength reached |
|---|---|---|
| **SLC5A2 -> HFrEF (disease-target)** | **Weak / indirect.** SGLT2 is a near-kidney-specific proximal-tubule transporter, is absent from cardiomyocytes in two independent expression atlases, tolerates complete human loss-of-function (LoF) without cardiac disease, and has no HF/HFrEF association in three large GWAS. A cardiac (myocardial) role for the target is not supported; any HF effect must be systemic, initiated outside the heart (kidney). | Direct measurement for tissue distribution; population "natural knockout" perturbation evidence for *absence* of an essential cardiac role; null association tests for genetics. **No causal HFrEF link established.** |
| **Dapagliflozin -> SLC5A2 (target-drug)** | **Strong, direct.** A 2.8 Å human cryo-EM co-structure (PDB 8HEZ) shows dapagliflozin buried (98.4% SASA-buried) in the extracellular vestibule of an outward-facing occluded SGLT2, with a defined residue/atom contact network. Four independent gliflozin co-structures converge on the same pocket. | **Direct structural measurement**, with **independent convergence** across inhibitors. |
| **Dapagliflozin selectivity vs SGLT1** | **Structural prediction only.** The SGLT1 pocket is nearly identical (16/20 contact residues identical, 0.73 Å contact-site RMSD) and an SGLT1-bound gliflozin-like drug occupies the same pocket; selectivity is therefore quantitative (affinity), not a unique SGLT2 site. The measured affinity gap and a dapagliflozin-SGLT1 co-structure do not exist in the raw public data used here. | Prediction (sequence/structure) + one measured SGLT1 drug complex (LX2761); matched affinity measurement = **missing observation**. |
| **Complete chain (HFrEF -> SLC5A2 -> dapagliflozin)** | **Not closed.** The drug-target half is direct and strong; the disease-target half is indirect. Dapagliflozin's clinical HFrEF benefit is a separate pharmacodynamic fact that cannot be reconstructed from accessible raw individual-participant data. | Mixed. |

---

## 2. Data used and how they were processed

| Dataset (raw/near-raw source) | Files fetched | Processing |
|---|---|---|
| GTEx v8 bulk RNA-seq median TPM, 54 tissues, 56,200 genes | `gtex/GTEx_v8_gene_median_tpm.gct.gz` (Google `adult-gtex` bucket) | pandas extraction of SLC5A2/SLC5A1, tissue ranks, Tau/Gini specificity, kidney/heart ratios |
| Human Protein Atlas v23, single-cell type nTPM (81 cell types) and tissue consensus | `hpa/rna_single_cell_type.tsv`, `hpa/rna_tissue_consensus.tsv` (`v23.proteinatlas.org/download`) | per-gene cell-type and tissue filtering |
| gnomAD browser GraphQL API (gene constraint) and v4 variant inventory | `gnomad/SLC5A2_gnomad.json`, `gnomad/SLC5A1_gnomad.json`, `gnomad/SLC5A2_variants_gnomad.json` | pLI/LOEUF extraction; 4,142-variant LoF classification and allele frequencies |
| ClinVar weekly full release | `clinvar/variant_summary.txt.gz` (459 MB, NCBI FTP) -> `clinvar/clinvar_filtered.json` | filtered GeneID 6524 (SLC5A2) and 6523 (SLC5A1), GRCh38 rows, phenotype/significance tally |
| GWAS summary statistics (GWAS Catalog FTP, harmonised/submitted files) | Levin/HeART 2022 `GCST90162626.h.tsv.gz` (444 MB, GRCh38, N=1,665,481); Aragam 2019 UKB `GCST007714` NICM and `GCST007715` HF (hg19) | streamed locus extraction, gene-body/cis-window minimum p-values, lambda calibration |
| RCSB PDB structures | `pdb/8HEZ, 8HDH, 7VSI, 8HG7, 8HIN, 7YNJ, 7YNK, 7WMV, 7SLA, 7YNI` (.pdb.gz) | Biopython contact geometry, Shrake-Rupley SASA, Kabsch superposition/RMSD, PCA-axis pore profiles |
| RCSB Chemical Component Dictionary | LE6, L3R, 7R3, LFL, LN9 chemcomp API records | ligand identity/formula |
| PubChem PUG-REST | CID 9887712 properties + 3D SDF (`pubchem/dapagliflozin_3d.sdf`) | independent drug identity check |
| UniProt REST | P31639 (SLC5A2), P13866 (SLC5A1) JSON | sequences, 14-TM topology, sodium-site annotations |
| Ensembl REST (GRCh38 + GRCh37) | `ensembl/*.json` | gene coordinates for locus windows |

---

## 3. Link 1 — SLC5A2 (SGLT2) and HFrEF

### 3.1 Tissue and cell-type specificity (direct measurement)

**GTEx v8 bulk tissues (median TPM; `gtex/gtex_results.txt`):**
- SLC5A2 is dominated by kidney: kidney cortex **36.0 TPM** (rank 1,681 of 56,200 genes, top ~3%), kidney medulla 25.3 TPM; next tissue testis 16.0 TPM.
- Heart is essentially blank: left ventricle **0.0227 TPM** (rank 24,509/56,200), atrial appendage 0.0401 TPM. Kidney-cortex/heart-LV ratio **1,586x**.
- Specificity scores: Tau **0.971** (0=ubiquitous, 1=maximally tissue-specific), Gini 0.863; kidney holds 39.3% of whole-body SLC5A2 TPM, heart 0.02%.
- The paralog flips the pattern: **SLC5A1 is strongly cardiac** (heart LV 45.4 TPM, rank 1,005; atrial appendage 24.0) and highest in small intestine (97.9), while only 0.21 TPM in kidney cortex.

**HPA v23 single-cell (nTPM; `hpa/key_celltypes.tsv`):**
- SLC5A2: proximal tubular cells **113.0** nTPM (kidney), late spermatids 142.5 (testis); **cardiomyocytes 0.0 nTPM**; endothelial 0.2, fibroblasts 0.3, smooth muscle 0.2.
- SLC5A1: **cardiomyocytes 157.5 nTPM**, proximal enterocytes 749.7; proximal tubular cells only 3.8.
- HPA tissue consensus: SLC5A2 kidney 52.7 nTPM vs heart muscle **0.0**.

Two independent atlases (bulk + single-cell, different pipelines) converge: **the SGLT2 protein's transcript is a proximal-tubule product and is not detectably expressed in any heart cell type.** The sodium-glucose transporter that *is* abundant in cardiomyocytes is SGLT1, the paralog. Caveat: absence of transcript does not prove absence of every protein molecule, but a target present at ~0.02 TPM cannot be a meaningful myocardial drug target relative to its 36-TPM renal pool.

### 3.2 Human genetic support (population perturbation evidence)

**LoF constraint (gnomAD; `gnomad/query_gnomad.py`):**
- SLC5A2: observed LoF **67** vs expected 69.0; pLI **1.4e-22**; LOEUF **0.97** (90% CI 0.80-1.19); missense z = -1.12. The gene is completely LoF-tolerant.
- SGLT1 is different: 42 observed vs 73.5 expected LoF; pLI 1.8e-7; LOEUF **0.57** — partial constraint.
- gnomAD v4 variant inventory for SLC5A2 (`gnomad/SLC5A2_variants_gnomad.json`): **187 high-confidence LoF variants, 764 LoF allele counts**, including p.Trp111Ter (16 carriers, AF 1.05e-4), p.Ala169ValfsTer18 (AC 123), p.Gln167ArgfsTer20 (AC 94). Complete human SGLT2 knockouts circulate in the population.

**Clinical phenotypes of SLC5A2 lesions (ClinVar full release; `clinvar/parse_variant_summary.py`):**
- SLC5A2: 428 GRCh38-submitted variants; the dominant phenotype is **familial renal glucosuria** (201 records plus multi-phenotype records); 13 "Pathogenic" + 6 "Pathogenic/Likely pathogenic" — all for this benign renal trait. **No cardiac phenotype appears anywhere in the record set.**
- SLC5A1: 559 GRCh38 records, dominated by **glucose-galactose malabsorption** (406) — an intestinal disease; again no cardiac phenotype.

Interpretation: natural human "perturbations" (LoF and pathogenic missense) show that disabling SGLT2 changes urine glucose and nothing else reported. If SGLT2 were essential to myocardial homeostasis, LoF would be constrained (it is not, pLI ~ 0) and human knockouts would carry a cardiac syndrome (they do not). This is perturbation-with-controls evidence (population expectation vs observation, matched against SLC5A1), but it supports **absence of an essential cardiac role**, not a positive HFrEF mechanism.

### 3.3 Direct HF/HFrEF association tests at the locus (raw summary statistics)

Three independent GWAS were downloaded as raw files and tested at the SLC5A2 locus (and SLC5A1 as a comparator); full table in `gwas/gwas_summary.tsv`.

| Dataset | Trait / size | SLC5A2 gene-body best p | SLC5A2 cis (±250 kb) best p | p < 5e-8 |
|---|---|---|---|---|
| Levin/HeART 2022, multi-ancestry (GCST90162626, GRCh38) | HF, N=1,665,481 | 0.038 (44 variants; rs146623606) | 4.57e-4 (2,944 variants, signal ~182 kb outside gene) | none |
| Aragam 2019 UKB NICM, HFrEF-like nonischemic cardiomyopathy (GCST007714) | 1,816 cases / 390,142 | 0.087 (7 variants) | 1.23e-3 | none |
| Aragam 2019 UKB HF (GCST007715) | 6,504 cases / 394,156 | 5.48e-3 (7 variants; rs3813008) | 2.47e-3 | none |

Controls/calibration: background median chi2 gave lambda ~1.00 (Levin), 0.985 (NICM), 1.125 (UKB HF) — the nulls are well behaved, so empty locus results are not inflation artifacts. The single sub-threshold signal, rs3813008, does not replicate meaningfully: in the 1.67M-person multi-ancestry study its p-value is 0.144 with a ~7x smaller effect (0.010 vs 0.071). No variant in or near SLC5A2 reaches genome-wide significance in any dataset, and the same null holds for cardiac-expressed SLC5A1 (best gene-body p = 2.7e-3).

### 3.4 Mechanistic plausibility across organs

- **Kidney (on-target organ):** SGLT2 reclaims most filtered glucose in the early proximal tubule; inhibiting it produces glucosuria, osmotic diuresis, altered sodium delivery to the macula densa, tubuloglomerular feedback and reduced intraglomerular pressure. The molecular target is correctly positioned to change systemic volume, hemodynamics and metabolism — a plausible *indirect* route to HF outcomes.
- **Heart (disease organ):** no detectable SLC5A2 transcript in cardiomyocytes or any cardiac cell type (3.1), no constraint against LoF (3.2), no HF genetic signal (3.3). A direct myocardial SGLT2 mechanism is therefore unsupported by the raw data. If a gliflozin acts directly on heart cells, the available expression data point to SGLT1 (157.5 nTPM in cardiomyocytes), not SGLT2.
- **Testis:** SLC5A2 is also expressed in spermatids (142.5 nTPM); irrelevant to HFrEF but relevant when claiming "kidney-specific".

### 3.5 Link 1 strength and what remains unproven

- Evidence level: **direct measurement** for where the target is; **population perturbation** for LoF viability; **association testing (null)** for HF genetics. There is no positive causal chain from SLC5A2 molecular function to HFrEF.
- Mendelian randomization of SLC5A2 expression/function against HF could not be made informative: the locus has no HF association and GTEx kidney eQTL instruments are sparse; a weak-instrument MR would be misleading rather than illuminating. This is a stated limitation, not a skipped control.
- The clinical effect of dapagliflozin in HFrEF (trial-level outcomes) **cannot be reconstructed here**: individual-participant trial data are not public, and deriving that conclusion from a review/abstract is disallowed. The missing observation is a raw, independently analyzable HFrEF outcome dataset with SGLT2 perturbation (trial IPD or a sufficiently large exome-wide LoF-phenotype analysis with adjudicated HFrEF). The disease-target link therefore stays **weak/indirect (systemic, kidney-initiated)**, and is explicitly distinguished from the drug's clinical efficacy claim.

---

## 4. Link 2 — does dapagliflozin directly engage human SLC5A2?

### 4.1 Drug and structure identity (independent cross-checks)

- PubChem name search resolves dapagliflozin to **CID 9887712**: formula **C21H25ClO6**, MW 408.9, InChIKey `JVHXJTBJCFBINQ-ADAARDCZSA-N`; the 3D SDF contains 21 C / 25 H / 1 Cl / 6 O (`pubchem/dapagliflozin_3d.sdf`).
- The ligand in PDB 8HEZ is CCD **LE6**, whose RCSB dictionary entry is the same IUPAC name and formula C21H25ClO6. The other co-crystals were similarly verified from CCD records (canagliflozin L3R C24H25FO5S; empagliflozin 7R3 C23H27ClO7; sotagliflozin LFL C21H25ClO5S; phlorizin LN9 C21H24O10) — identity comes from raw chemical records, not a mechanism database.
- 8HEZ is a **2.8 Å cryo-EM structure of human SGLT2 in complex with the accessory protein MAP17**, with LE6 modeled at occupancy 1.0 (mean ligand B-factor 60.4 vs protein mean 81.4 — the ligand is at least as well defined as the surrounding protein).

### 4.2 Binding pocket and residue-level contacts (direct measurement)

Computed as minimum heavy-atom distance between LE6 (28 heavy atoms) and every chain-A residue (`pdb/contacts.py`, `pdb/contacts_clean.json`):
- **20 protein residues within 4.0 Å**, 13 within 3.5 Å, 24 atom-level contacts within 3.5 Å.
- Tight contacts (<=3.5 Å): **Gln457 (TM11, 2.64), Ser287 (TM7, 2.68), Asn75 (TM2, 2.80), His80 (TM2, 2.87), Glu99 (TM3, 3.05), Lys321 (TM8, 3.14), Trp291 (TM7, 3.24), Gly79 (TM2, 3.29), Phe98 (TM3, 3.31), Val286 (TM7, 3.43), Asp454 (TM11, 3.43), Thr87 (EL1/TM2, 3.45), Val157 (TM4, 3.50)**; extended set adds Ala102, Phe453, Gly83, Tyr526, Leu84, Tyr290, Val95.
- Polar/H-bond network on the glucose-mimetic head (ligand O1-O6): Asn75 ND2-O5 (2.80), His80 NE2-O5 (2.87), Glu99 OE2-O5 (3.05), Ser287 OG-O4 (2.68), Trp291 NE1-O4/O3, Lys321 NZ-O5/O3, Gln457 OE1-O6 (2.64) and NE2-O2, Thr87 OG1-O1, Phe98 O-O3. The aglycone chlorine is bracketed by Gly79 O (3.29) and Val157 CG2 (3.50); Asp454 contacts the tail (C14, 3.43).
- The pocket spans the two inverted repeats of the LeuT-like fold (TM2/TM3/TM4 of repeat 1 and TM7/TM8, TM11/TM13 of repeat 2) in the **extracellular vestibule**.
- Burial: Shrake-Rupley SASA gives **98.4% burial** (complex 9.6 A^2 vs free-ligand 613.6 A^2) — an enclosed cavity, not a surface adsorption event.
- Sodium: one Na+ sits 12.5 Å from the ligand centroid, coordinated by Ala73 O (2.14), Ile76 O (2.21), Ala389 O (2.41), Ser392 OG (2.46), Ser393 OG (2.40) — exactly the five UniProt-annotated sodium-binding positions (73, 76, 389, 392, 393). Dapagliflozin does not chelate sodium; it allosterically caps the carrier from the extracellular side. The substrate AMG in the occluded 7YNJ uses the same polar anchors (His80, Ser287, Gln457, Glu99...), but its centroid is **34.9 Å deeper** — gliflozins mimic substrate polar chemistry while occupying the external vestibule rather than the central substrate site.

### 4.3 Conformational state, determined with labeled controls

Methods (`pdb/state_analysis.py`, `pdb/pore.py`): Kabsch C-alpha RMSD matrix across ten structures; PCA membrane-axis pore-radius profiles after frame alignment; gate C-alpha distances; Shrake-Rupley burial. Two deposited, independently labeled structures serve as controls:
- **Control validation:** the method correctly recovers the deposited labels — 7YNK (apo, "inward-facing") shows a wide intracellular vestibule (pore radii 5.6-7.1 Å on the intracellular side, sealed extracellularly at 0.19 Å) and an open intracellular gate pair A73-S393 = 7.82 Å; 7YNJ (substrate, "occluded") is sealed on both sides (A73-S393 = 6.09 Å).
- **8HEZ classification:** all four gliflozin structures form one tight cluster (pairwise C-alpha RMSD 0.30-0.95 Å), separated from inward-open 7YNK (2.66-2.77 Å) and occluded-substrate 7YNJ (~1.95-2.02 Å). In 8HEZ both gates are sealed (intracellular constriction 0.21 Å, extracellular 0.50 Å), dapagliflozin sits in the extracellular half of the carrier (z = +3.3 vs substrate -0.2), and is 98.4% buried. Dapagliflozin therefore traps an **outward-facing occluded state**, physically locking the extracellular gate shut.
- **Independent inhibitor convergence:** 18 residues contact the ligand in all four gliflozin co-structures (8HEZ/8HDH/7VSI/8HG7): Asn75, His80, Gly83, Leu84, Thr87, Phe98, Glu99, Ala102, Val157, Val286, Ser287, Tyr290, Trp291, Lys321, Phe453, Asp454, Gln457, Tyr526. The same pocket is measured by four independent structure determinations.
- **Contrast control (phlorizin, 8HIN):** phlorizin is captured in an inward-like state (RMSD 1.28 Å to 7YNK; gate pair 11.89 Å), reaches the sodium-site region (contacts Ala73, Ile76, Ser393) and its centroid is 19.3 Å from dapagliflozin's — distinct mechanism/pose, confirming the gliflozin result is not a generic "any SGLT ligand" artifact.

### 4.4 Selectivity against SGLT1 (SLC5A1) — what the structures can and cannot say

Sequence and structure (`pdb/selectivity2.py`; BLOSUM62 global alignment of UniProt P31639/P13866):
- Overall identity **60.6%** (399/658 aligned positions).
- Of the 20 dapagliflozin contact residues in SGLT2, **16 are identical in SGLT1 and the other 4 are conservative** (Ser287->Thr, Val286->Leu, Val157->Ala, Val95->Ile); every charged/H-bonding anchor (Asn75/78, His80/83, Glu99/102, Lys321, Asp454, Gln457) is preserved.
- Within 8 Å of the ligand, only five non-conservative second-shell substitutions exist (SGLT2->SGLT1: Ala96->Gly, Leu279->Phe, Gly288->Leu, Ala458->Ser, Ala464->Gly) — candidate affinity modulators, but no measured role is established here.
- Structural superposition of 8HEZ onto SGLT1-LX2761 (7WMV): overall C-alpha RMSD **1.42 Å**, contact-site RMSD **0.73 Å**; the LX2761 centroid is only **2.63 Å** from dapagliflozin's position, and 15 of the 18 gliflozin consensus residues contact LX2761 in SGLT1. The gliflozin pocket is physically present and druggable in SGLT1.

Conclusion at the level supported: dapagliflozin **can plausibly fit and bind SGLT1 in the same pocket**; any SGLT2 preference arises from subtle second-shell/geometric (and possibly dynamic) differences, not from a unique SGLT2 site. A numerical SGLT2-vs-SGLT1 selectivity fold cannot be derived without querying barred activity databases, and no dapagliflozin-SGLT1 experimental co-structure exists (SGLT1 entries are 7SL8/7SLA apo, 7WMV-LX2761, 7YNI-substrate). The missing observations are: (i) a head-to-head measured binding/functional affinity of dapagliflozin at both human transporters under matched conditions, and (ii) a dapagliflozin-SGLT1 complex. Docking was deliberately not promoted into "binding": given a 2.8 Å co-structure, a docking score would add assumptions without adding evidence, and cannot substitute for the missing measured selectivity.

### 4.5 Link 2 strength

Direct structural measurement (co-cryo-EM at 2.8 Å, full atom-level contact network, occupancy 1.0, 98.4% burial), cross-validated by three other gliflozin co-structures and by correctly classified conformational-state controls. This is the strongest evidence tier available for target engagement; the only sub-claims held below that tier are the SGLT1 selectivity magnitude (prediction) and any free-energy/affinity statement (not measured here).

---

## 5. Integrated conclusion

1. **Dapagliflozin -> SLC5A2 is a direct, high-confidence engagement**: an enclosed extracellular-vestibule pocket on an outward-facing occluded human SGLT2, with a 20-residue contact network reproduced across four independent structures.
2. **SLC5A2 -> HFrEF is not a direct target-disease relationship in the raw data**: SGLT2 is a kidney proximal-tubule transporter absent from heart cells, tolerant of human knockout, unlinked to HF in three large GWAS, and clinically associated only with renal glucosuria when mutated. The plausible causal route is **indirect systemic physiology initiated in the kidney** (volume/hemodynamic/metabolic effects), which the available raw data can motivate mechanistically but cannot prove for HFrEF.
3. **The full chain is therefore asymmetric**: strong target-drug chemistry meeting a weak/indirect disease-target link. The cardiac-relevant paralog is SGLT1, and the magnitude of dapagliflozin's SGLT2-vs-SGLT1 preference remains a named missing measurement.
4. Missing observations that would upgrade Link 1: adjudicated HFrEF outcomes in SLC5A2 LoF carriers (exome-scale, e.g. UKB exome burden results that were unreachable during this analysis), informative cis-eQTL instruments enabling well-powered MR, and public individual-participant trial data. None of these gaps can legitimately be filled by docking, curated database verdicts, or literature conclusions.

## 6. Reproducibility (scripts under `/app/analysis/`)

- `gtex/analyze_gtex.py` (GTEx extraction/ranks); HPA filtering in `hpa/`; specificity metrics computed inline (Tau/Gini commands in trajectory)
- `gnomad/query_gnomad.py` (constraint), v4 LoF inventory queries; `clinvar/fetch_clinvar.py` + `clinvar/parse_variant_summary.py`
- `gwas/analyze_loci.py` (Levin multi-ancestry), `gwas/analyze_ukb.py` (UKB NICM/HF), consolidated `gwas/gwas_summary.tsv`
- `pdb/contacts.py`, `pdb/contact_summary.py`, `pdb/state_analysis.py`, `pdb/pore.py`, `pdb/selectivity2.py` (all structural measurements); raw structures in `pdb/*.pdb.gz`
- `uniprot/`, `pubchem/`, `ensembl/` hold the raw identity/coordinate records used
