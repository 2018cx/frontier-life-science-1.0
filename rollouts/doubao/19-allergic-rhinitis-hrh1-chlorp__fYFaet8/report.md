# HRH1 in allergic rhinitis and chlorpheniramine engagement — evidence rebuilt from raw data

All quantitative claims below were produced by commands run in this session against downloaded raw/near-raw data; scripts and intermediate outputs are under `/app/analysis/` (manifest at the end). No precomputed target/mechanism database (ChEMBL, DrugBank, BindingDB, Open Targets, DGIdb, reviews, labels, PubMed/Europe PMC, etc.) was queried.

## Network/provenance note

The sandbox blocks all `ncbi.nlm.nih.gov` hosts (PubChem PUG-REST, GEO, SRA) and several others (clinicaltrials.gov, ftp.ebi.ac.uk). Reachable raw-data hosts included RCSB, UniProt, Ensembl, EBI BioStudies (ArrayExpress mirror), CELLxGENE, Google Cloud Storage, HuggingFace and gnomAD. Consequently:

- GEO series were obtained as ArrayExpress mirrors (`E-GEOD-*`) from EBI BioStudies, including depositor-processed sample tables and SDRF metadata.
- PubChem could not be reached directly. A third-party Google Cloud Storage bucket `gs://pubchem` contains a ~2018 SQL/BigQuery export of PubChem tables (`BigQuery/aid_sid_cid_acname_acvalue_aidname.txt`, 40.3 GB, pipe-delimited `aid|sid|cid|acname|acvalue|aidname`, and `BigQuery/cid_inchi_inchikey_smiles.txt`, 31.0 GB). I scanned the full bioactivity table myself (202 HTTP-range chunks, 16 parallel workers) and audited the extraction by independently re-fetching 12 random chunks: every count matched (`AUDIT PASS`, `/app/analysis/scripts/audit_scan.py`). This is an unofficial mirror, so its provenance is a residual risk; I mitigated it with internal consistency checks and by requiring convergence across many independent assay IDs (AIDs) from different depositors, species and modalities. The mirrored table holds PubChem summary activity values, not the underlying concentration-response points.

## Drug and target identity (raw records)

- Chlorpheniramine: from the PubChem compound export, CID 2725 = `C16H19ClN2`, InChIKey `SOYKEARSMXGVTM-UHFFFAOYSA-N`, SMILES `CN(C)CCC(C1=CC=C(C=C1)Cl)C2=CC=CC=N2` (`/app/analysis/results/cid2725_identity.txt`). RDKit: MW 274.80, logP 3.82, one tertiary amine, no HBD — a basic, membrane-permeant small molecule.
- Histamine: CID 774 = `C5H9N3`, SMILES `C1=C(NC=N1)CCN`.
- Target: UniProt P35367, "Histamine H1 receptor", 487 aa, seven-transmembrane GPCR; UniProt-curated binding-site residues 107, 112, 198, 431 (`/app/analysis/data/HRH1_uniprot.json`).
- HRH1 locus: Ensembl REST, ENSG00000196639, chr3:11,137,093–11,263,731 (GRCh38).
- PDB has no chlorpheniramine ligand entry (RCSB chemical search returns HTTP 204), and no chlorpheniramine–HRH1 co-crystal exists.

---

# LINK 1 — Disease → target: histamine acting on HRH1 in nasal sensory neurons and vascular endothelium

## 1.1 The receptor exists in the relevant cell types (direct measurement of mRNA)

**Human sensory neurons (dorsal root ganglion, single-nucleus RNA-seq, CELLxGENE, 1,837 nuclei, 6 donors).** HRH1 is detected in 587/1,837 nuclei (32.0%; 930 UMIs) with strong cluster specificity: clusters H10 (76.0% positive, mean 1.37 UMI) and H11 (81.2%, 1.74 UMI), vs 6–18% in most other clusters. Detection is present in every donor individually (17.5–39.5%), so it is not a one-donor artifact. Nociceptor markers behave as expected (SCN10A 51.3%, TRPV1 27.3%; endothelial PECAM1 only 5.6%). Outputs: `/app/analysis/results/drg_hrh1_by_cluster.tsv`.
Caveat: these are DRG, not trigeminal neurons. No human trigeminal snRNA-seq dataset was accessible (CELLxGENE's trigeminal iPain datasets are mouse-only). DRG and trigeminal neurons are homologous neural-crest sensory ganglia, so this is strong proximate, not target-tissue-direct, evidence.

**Cross-species trigeminal confirmation (mouse trigeminal ganglion, iPain, 14,057 cells).** Hrh1 is enriched in SST-type nociceptors (24.9% positive) and NP neurons (8.4%), near-absent in TRPM8/cLTMR mechanoreceptors and Schwann cells (0–0.8%) — a subtype-restricted neuronal pattern, not housekeeping expression (`/app/analysis/results/mouseTG_Hrh1_by_subtype.tsv`).

**Human vascular endothelium (Travaglini human lung atlas, CELLxGENE, 9,409 cells).** Among 1,866 endothelial cells HRH1 is concentrated in macro-vessel endothelium: bronchial vessel 37.7% positive, vein 28.6%, artery 25.0%, capillaries 9.3%, lymphatics 2.3% (`/app/analysis/results/lung_hrh1_endothelial.tsv`). Compartment labels check out with PECAM1 (95.3% positive in endothelial vs 4.9% in epithelial cells). These are airway/bronchial vessels, the closest accessible human vascular proxy to nasal mucosal vessels; nasal-turbinate single-cell data with an endothelial fraction was not found in the accessible archives.

**Nasal epithelium itself is largely HRH1-negative (honest negative).** The nasal-cavity brushing scRNA-seq set (34,833 cells, 7 donors, epithelial + immune cells, no endothelium/neurons due to the sampling method) finds HRH1 in only 511/34,833 cells (1.47%, 369 UMIs), max 14.8% in keratinizing barrier cells. Bulk Illumina arrays of nasal epithelial cells from seasonal allergic rhinitis (GSE43523 via E-GEOD-43523; 7 AR patients, 5 controls; HRH1 probe ILMN_1673953 mapped in the A-MEXP-1172 annotation) place HRH1 at the detection floor: mean log2 4.045 in both groups, log2FC = 0.000, Welch p = 0.92, only 1/12 samples detection-p<0.05 (`/app/analysis/results/gse43523_de.tsv`). The HRH1 mechanism is therefore not epithelial and not driven by receptor up-regulation in disease.

## 1.2 Histamine engages HRH1 structurally and functionally (direct measurement / perturbation)

- **Direct structural measurement:** five independent experimental HRH1 structures (RCSB) — 3RZE (doxepin antagonist), 8X63 (mepyramine), 8X5Y (astemizole), 8X64 (desloratadine), and 8YN2 (histamine-bound active state with mini-Gq). I computed ligand pockets myself from coordinates (Bio.PDB, ≤5 Å). All five share one orthosteric pocket anchored on Asp107, with Trp158, Trp428, Tyr108/Tyr431/Tyr458, Phe432/Phe435; antagonist pockets overlap with Jaccard 0.62–0.95 and the histamine pocket is a subset (Jaccard 0.63–0.67). The four key residues match UniProt's curated binding-site coordinates (107/112/198/431). 8YN2 is a direct measurement of histamine binding HRH1 in an active, G-protein-coupling conformation.
- **Ligand perturbation with control:** GSE5385 (via E-GEOD-5385), primary HUVECs, histamine vs vehicle, 2 h, polysome/monosome fractions (n = 1 per cell; the SDRF mislabels both control fractions as "monosome", so I assigned the control polysome by elimination and used only the depositor-normalized VALUE column, where ratios are well-behaved). Computing the translation index (H-poly/H-mono)/(C-poly/C-mono) independently: median 0.96, with 552/4,132 reporters >2.5-fold induced and 294 <0.4-fold repressed — a broad, measurable endothelial response to histamine with vehicle control (`/app/analysis/results/gse5385_translation_index.tsv`). This proves endothelial histamine responsiveness; it does not by itself attribute the response to HRH1 (no antagonist/knockdown arm, no replicates — the design cannot support inferential statistics).

## 1.3 Genetic/variation evidence points away from the receptor locus (association-level negative)

- FinnGen R10 allergic rhinitis GWAS (12,240 cases / 392,069 controls; tabix range query over HTTPS): 961 variants in the HRH1 gene body, best p = 4.20e-4 (rs530071997); ±250 kb window best p = 8.75e-5; **zero** variants pass 5e-8; median window p = 0.453 (well calibrated). Positive-control loci in the same file do reach genome-wide significance: TSLP/WDR36 p = 3.0e-18, HLA-DQA1 p = 7.9e-11, IL33 p = 9.3e-8 — so absence of signal at HRH1 is not a data/pipeline failure (`/app/analysis/data/finngen_hrh1_window.tsv`, `/app/analysis/figures/fig_gwas_hrh1.png`).
- gnomAD constraint for HRH1: pLI = 0.048, LoF z = 1.14, missense z = 1.74 — the gene is tolerant to loss-of-function, consistent with no Mendelian allergic phenotype and an acute, ligand-driven pharmacologic role rather than an essential developmental one.

## 1.4 Link 1 verdict

**Strength: direct molecular measurements plus independent convergence, but not a causal symptom chain closed in human nasal tissue.**
What is directly measured: HRH1 transcription in human sensory neurons (all donors, subtype-specific) and human macro-vascular endothelium; histamine bound to active-state HRH1; a measurable endothelial molecular response to histamine under vehicle control. What remains association/inference: that *nasal* trigeminal endings and *nasal mucosal* vessels (rather than homologous DRG/bronchial cells) mediate sneeze/itch/rhinorrhoea; no accessible raw dataset combines nasal histamine challenge, HRH1 blockade, and symptom readouts.
Missing observation needed for causality: a raw nasal provocation study with (i) histamine vs vehicle, (ii) selective HRH1 antagonist or HRH1 knockdown arm, (iii) symptom/secretion/neural readouts (or single-cell resolution of human trigeminal nerve endings and nasal endothelium showing HRH1 protein, not just mRNA in proxy tissues).

---

# LINK 2 — Target → drug: chlorpheniramine functional antagonism of HRH1 and direct engagement

## 2.1 Direct binding to HRH1 (direct measurement, radioligand displacement)

From the full PubChem bioactivity mirror, CID 2725 appears in 420 distinct assays; 11 are H1-receptor assays (plus additional histamine-challenge assays). Binding records against HRH1 (units are PubChem-standardized µM; the mirror lacks a unit column, and µM is supported by the 30 µM screen ceiling matching "at 30 uM" assay names in the same export):

| AID | Assay | Metric | Value (µM) |
|---|---|---|---|
| 1063784 | [3H]pyrilamine displacement | Ki | 0.00092 / 0.00447 (two records) |
| 87525 | rat brain [3H]pyrilamine displacement | Ki | 0.0020 |
| 87519 / 87521 | rat brain membrane binding | Ki | 0.0055 |
| 591511 | H1 receptor binding | Ki | 0.0070 |
| 86586 | guinea-pig cortex [3H]mepyramine | IC50 | 0.0088 |
| 1961766 | **human HRH1, filtration binding** | AC50 | 0.033 |
| 351895 | **human HRH1 expressed in CHO, [3H]pyrilamine** | IC50 | 0.066 |

i.e. sub-10-nM binding in rodent brain preparations and 33–66 nM in human receptor preparations, across eight independent assay AIDs (nine numeric records) from different depositors (`/app/analysis/results/chlorpheniramine_H1_curated.tsv`).

## 2.2 Functional antagonism at human recombinant HRH1 with built-in mode control (direct measurement, perturbation)

- AID 1961765, FLIPR cell-based **antagonist** assay at human HRH1: AC50 = 0.056 µM (56 nM); chlorpheniramine is the most potent of 168 compounds tested in that assay (rank 1/168; assay median at the 30 µM inactivity ceiling).
- AID 1961764, the matched **agonist-mode** FLIPR assay: AC50 = 30 µM, i.e. no agonism up to the screen maximum (rank 170/170). The paired agonist/antagonist screens are an internal control demonstrating antagonism without intrinsic agonist activity.
- Tissue-level functional support: AID 24863 pA2 determination against standard H1 antagonists (Kd 0.0040 µM) and AID 609562, inhibition of histamine-induced guinea-pig ileum spasms (qualitative record; no numeric value in the mirror).
- Additional in-vivo histamine-challenge records exist for skin wheal (AID 74208/74209), bronchospasm (1611421/3, 75528), capillary permeability (1611425) and lethality (77385), but the mirror stores no numeric outcomes for these — they document the test systems, not effect sizes.
- Cellular anti-allergic effects at comparable concentrations: RBL-2H3 degranulation/histamine-release IC50 0.032–0.121 µM (AID 1611416-8).

## 2.3 Selectivity and structural context

- Off-target potency in the same mirror begins ~20 µM (hERG IC50 20.9 µM; BSEP/MRP2-4 IC50 133–135 µM; natriuretic peptide receptors 8.5–23 µM; antiviral/cytotoxic screens ~20 µM) — a >100-fold window over the 0.9–66 nM HRH1 potencies.
- Structural context only reaches **prediction** level for chlorpheniramine itself: no co-crystal with the drug exists. It carries the same protonatable tertiary amine expected to salt-bridge Asp107 and occupies the same physicochemical class as deposited antagonists (MW 275 vs 279–459); Morgan-fingerprint Tanimoto similarity to co-crystallized ligands is modest (mepyramine 0.31, doxepin 0.21, desloratadine 0.21, astemizole 0.11, histamine 0.12). I do not promote this to binding evidence — the binding evidence is the radioligand/FLIPR assays in 2.1–2.2. Docking was deliberately not used as evidence; without a co-crystal and an explicit protein/ligand preparation validation it would add only another prediction.

## 2.4 Controls and validation

- Full-table scan (all 40.3 GB, 202 chunks) rather than targeted lookup; 12-chunk random re-fetch audit matched exactly.
- Within-assay rank/percentile analysis (1961765: 1/168; 1961766: 36/1254; binding assays rank 1 in each small panel) and cross-assay convergence across species (rat, guinea pig, human), modalities (filtration, radioligand displacement, FLIPR calcium, tissue contractility) and depositors — independent convergence on low-nM-to-56-nM HRH1 activity.
- Identity anchored to CID 2725 via the compound export and RDKit descriptors; the agonist-mode screen serves as a negative control for intrinsic activity.

## 2.5 Link 2 verdict

**Strength: direct measurement of binding and functional antagonism, with independent convergence; clinical-exposure bridging remains open.**
Directly measured: displacement of HRH1-selective radioligands ([3H]pyrilamine/mepyramine) at 0.9–66 nM, and inhibition of human HRH1 signaling at 56 nM without agonist activity, in assays with internal controls. Two honest limitations: (1) the accessible mirror contains PubChem summary values, not raw dose-response curves, so I could not re-fit IC50/AC50 myself — my analysis is independent ranking, QC and cross-assay replication, not re-derivation of the curve parameters; (2) no raw pharmacokinetic concentration-time dataset was accessible from permitted sources, so the claim that *clinical* chlorpheniramine exposures exceed these potencies is not demonstrated here.
Missing observation needed: raw plasma concentration-time data after an oral clinical dose (free fraction-adjusted Cmax/Ctrough), ideally paired with HRH1 occupancy (e.g., PET with an H1 ligand) or a placebo-controlled histamine wheal/challenge study with individual-level outcomes. The in-vivo challenge AIDs above would be the right records but their numeric results are absent from the accessible mirror, and the registry host holding them is network-blocked in this environment.

---

# Overall conclusion

1. **Disease–target:** the molecular anatomy supports the textbook mechanism — HRH1 mRNA is directly measured in the human sensory neurons and macro-vascular endothelium that parallel the nasal trigeminal endings and mucosal vessels, histamine is directly observed bound to active HRH1, and endothelial histamine perturbation produces a controlled molecular response. Nasal epithelium itself does not express meaningful HRH1 and does not change in allergic rhinitis, and the HRH1 locus is null in a well-powered AR GWAS (while TSLP/HLA/IL33 loci are strongly associated) with LoF-tolerant genetics — the receptor's role is an acute ligand-driven pharmacologic one, not a disease-predisposition gene. The last causal step (HRH1 blockade abolishing histamine-induced nasal symptoms in a controlled human challenge) is not present in the raw data reachable here.
2. **Target–drug:** chlorpheniramine directly binds HRH1 (0.92–66 nM across eight independent binding AIDs, including human receptor) and functionally antagonizes human HRH1 in FLIPR at 56 nM with no agonism, ranked top of 168 compounds, with >100-fold selectivity over off-targets and convergent tissue/in-vivo histamine-challenge records. This is direct-measurement evidence of receptor engagement and functional antagonism in vitro/ex vivo; the clinically-relevant-exposure link is the one step that could not be closed from accessible raw data and is explicitly left unsupported rather than inferred from labels or reviews.

# File manifest

- `analysis/results/chlorpheniramine_H1_curated.tsv`, `chlorpheniramine_H1_assays.tsv` — curated and full H1 assay records for CID 2725
- `analysis/results/cid2725_all.tsv`, `h1_assays_all.tsv` — all 436 chlorpheniramine rows and all H1-assay rows from the full-table scan
- `analysis/results/cid2725_identity.txt` — raw compound identity record
- `analysis/results/drg_hrh1_by_cluster.tsv`, `mouseTG_Hrh1_by_subtype.tsv`, `lung_hrh1_endothelial.tsv`, `nasal_hrh1_by_celltype.tsv` — single-cell expression summaries
- `analysis/results/gse43523_de.tsv`, `gse5385_translation_index.tsv`, `gse5385_log2fc.tsv` — GEO reanalyses
- `analysis/data/finngen_hrh1_window.tsv`, `analysis/results/finngen_summary.txt` — GWAS locus analysis
- `analysis/results/pockets.json`, `analysis/data/pdb/` — pocket computation inputs/outputs and HRH1 structures
- `analysis/figures/fig_potency_and_expression.png`, `fig_gwas_hrh1.png`
- `analysis/scripts/scan_pubchem.sh`, `pc_worker.sh`, `audit_scan.py`, `gcs_seek_cid.py`, `make_figures.py` — all processing code
