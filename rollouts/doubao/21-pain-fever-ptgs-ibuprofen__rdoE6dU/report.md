# PTGS1/PTGS2 in acute pain and fever, and ibuprofen engagement — evidence rebuilt from raw data

Date of analysis: 2026-12-13. All quantitative statements below are produced by commands run in this workspace; intermediate tables and scripts live under `/app/analysis/`. No drug-label, review, curated-target, ChEMBL/BindingDB/DGIdb/Open Targets/STRING/KEGG/Reactome source was used for any conclusion. RCSB PDB, PubChem, UniProt, GTEx (Google Cloud `adult-gtex` bucket), GEO series matrices/counts, and NCBI GeneInfo were treated strictly as raw/near-raw data.

## Strength labels used

`association` (co-occurrence/expression only) · `prediction` (computed model, not measured) · `perturbation with controls` · `direct measurement` · `independent convergence` · `causal` (not reached; missing observations named).

## Headline verdict

| Link | What the data support | Strength reached | What is missing |
|---|---|---|---|
| 1a. PTGS/prostaglandins -> nociceptor sensitisation (pain) | PTGS1/2 are expressed in nociceptor-lineage cells and nerve tissue; inflammatory perturbation does **not** measurably induce neuron-intrinsic Ptgs2 in three controlled neuron datasets; PTGS2 induction is strong in inflammatory (myeloid) cells; one human acute-pain blood study | **Association** for neuronal presence; controlled-perturbation null for neuronal induction; no causal evidence in my data | PGE2 measured at nociceptor endings, EP-receptor electrophysiology, conditional Ptgs KO + pain phenotype with deposited raw data, MR/colocalisation |
| 1b. PTGS2 induction -> hypothalamic fever set-point shift | LPS raises Ptgs2 ~11x in mouse hypothalamus (own count-based DE, FDR 0.011; independently reproduced by deposited EDGE stats FDR 3.5e-35); human myeloid PTGS2 up to ~219x with mPGES-1 (PTGES) co-induction; human volunteer endotoxemia directionally consistent | **Perturbation with controls + independent convergence** across mouse tissue, human cells, human in vivo | No PGE2 metabolomics, no Ptger3/Ptgs2 conditional-KO telemetry, no fever-trait human genetics; mRNA induction is not yet the set-point shift itself |
| 2a. Ibuprofen directly engages the cyclooxygenases | Four X-ray co-crystals (both isoforms) show ibuprofen inside the cyclooxygenase channel, salt-bridged to Arg120 and H-bonded to Tyr355, within ~4 A of catalytic Tyr385 | **Direct measurement of binding/occupancy** | Binding is not catalysis: no independent enzyme-inhibition dose-response (raw oxygenation/absorbance traces) could be built from permitted sources |
| 2b. Isoform selectivity | Ibuprofen occupies both isoforms with the same anchor geometry; pocket substitutions Ile434/His513/Ile523 (COX-1) -> Val/Arg/Val (COX-2) measured; my docking shows no energetic preference | **Direct measurement of dual engagement** + `prediction` (non-selective) | No parallel-recombinant-enzyme IC50 ratio; my docking fails the 2 A redock bar and is explicitly not promoted to binding evidence |

---

## 1. Data used and how they were processed

### 1.1 Structural and chemical (Link 2)
- RCSB full-text entry search for "ibuprofen" returned 36 entries; entry-core metadata (own retry-wrapped queries to the RCSB REST API, `data/rcsb_titles.json`) identified four cyclooxygenase co-crystals, all downloaded as raw PDB from `files.rcsb.org`:
  - `1EQG` — ovine PTGS1/COX-1, native sequence, resolution 2.61 A, ibuprofen (CCD `IBP`) in both homodimer chains.
  - `4PH9` — murine PTGS2/COX-2 engineered construct, 1.81 A, IBP in both chains (PDB numbering = canonical PGHS + 1).
  - `4RS0` — murine COX-2 H90W peripheral mutant, 2.81 A, S-ibuprofen.
  - `8ET0` — murine COX-2 + nanobody, 2.15 A, IBP present.
- PubChem CID 3672 raw 2D/3D SDF + identity JSON (`data/ibuprofen_3d.sdf`, `data/pubchem_3672_props.json`): C13H18O2, MW 206.28, TPSA 37.3, XLogP 3.5. RDKit re-computation (`results/ibuprofen_props.json`): MW 206.28, Crippen logP 3.07, TPSA 37.3, HBD 1, HBA 1, 4 rotatable bonds; the deposited 3D conformer is the **R-enantiomer** (CIP = R), whereas 4RS0 crystallised S-ibuprofen — a limitation noted below.
- UniProt FASTA P23219 (human PTGS1, 599 aa) and P35354 (human PTGS2, 604 aa), plus chain sequences extracted directly from the PDB files for pocket mapping.
- Contact analysis (`analysis_struct.py` -> `results/struct_contacts.json`): every protein heavy atom within 4.5 A of IBP, polar contacts <=3.5 A, Tyr385-OH distance, and heme-Fe distance, computed with Biopython/NumPy from coordinates.
- Docking: AutoDock Vina 1.2.7 static binary; receptors generated with my own fixed-column PDBQT writer (RDKit hydrogenation + Gasteiger charges, `docking/make_receptor_pdbqt.py`) because ProDy/Meeko receptor prep could not build on Python 3.12; ligand PDBQT via Meeko 0.8.0. Boxes 22x22x22 A centered on the crystallographic IBP centroid, exhaustiveness 16, seed 42, identical settings per isoform.

### 1.2 Tissue and perturbation data (Link 1)
- **GTEx v8 median gene TPM** (`gtex/median_tpm.gct`, 56,200 genes x 54 tissues) from the public `adult-gtex` GCS bucket; tissue ranks and percentiles computed in `gtex_analysis.py`.
- **GSE281503** — mouse hypothalamus, 2x2 design (LPS/saline x vehicle/daridorexant, n=4 each), RNA-seq. GEO deposited only a 95 MB XLSX (942 MB worksheet XML); I streamed the XML (`geo/parse_xlsx2.py`) and extracted every gene's per-sample total gene reads, RPKM, and the deposited EDGE statistics into `geo/gse281503_per_gene.tsv`. My own DE: median-ratio size factors, log2 CPM, Welch tests, Benjamini-Hochberg FDR (`geo/rnaseq_pipeline.py`).
- **GSE333270** — human THP-1 macrophages, WT vs IRG1-KO, LPS/IFNgamma 0/6/12/24 h plus unstimulated/DMSO controls (n=3), deposited log2 gene counts keyed by Entrez ID; mapped to symbols with NCBI GeneInfo; my own Welch DE + BH.
- **GSE3284 (GPL96)** — human in-vivo experimental endotoxemia blood leukocytes, 46 samples across 0/2/4/6/9/24 h (n=7-8), Affymetrix MAS5 signal; log2(x+1), probe->gene via GEO GPL96 annotation, Welch tests per time vs baseline.
- **GSE24431** — rat L4/L5 DRG, 5 naive vs 6 day-4 CFA (Agilent, GPL4135); **GSE221834** — FACS-purified Nav1.8+ mouse sensory neurons, CFA ipsi vs contralateral n=3 (GPL6246); **GSE65613** — purified large-diameter sensory neurons, CFA muscle/paw or acid vs matched saline, n=3 (GPL6246). Same probe-annotation + Welch/BH pipeline (`geo/array_pipeline.py`, `geo/pain_extra.py`).
- **GSE120596** — human third-molar extraction under ibuprofen/placebo, 77 blood RNA-seq samples with raw gene counts; paired baseline vs post-surgery analysis and responder-class/placebo comparison (`geo/pain_extra.py`).

Controls built into every DE run: positive inflammatory controls (IL1B/IL6/TNF/TLR4), null controls (ACTB/GAPDH/HPRT/TRPV1/SCN10A where relevant), BH FDR across all tested genes, and per-gene genome-wide ranks.

---

## 2. Link 1a — do the cyclooxygenases drive nociceptor sensitisation?

### 2.1 Evidence for presence (association)
- GTEx median TPM (`gtex_analysis.py`): PTGS1 is constitutive and broad — 5.12 TPM in spinal cord (cervical C1), 4.42 in tibial nerve, 13.75 in whole blood, 146.6 in fibroblasts; PTGS2 is lower at baseline (2.94 spinal cord, 1.51 tibial nerve, 4.39 blood) but still above the 70th percentile of all genes in every relevant tissue, including 1.03 TPM in hypothalamus (71st percentile).
- Purified nociceptor-lineage neurons genuinely transcribe both genes: in GSE221834 Nav1.8+ neurons, log2-scale Ptgs2 ~6.1 and Ptgs1 ~5.4 (per-sample values in `arrays_extract.py` output); GSE65613 neurons show low but nonzero Ptgs1/2 (~1.7-2.0).

### 2.2 Controlled perturbations — and what they did not show
- **CFA does not detectably induce Ptgs2 inside sensory neurons.** GSE221834 CFA ipsi vs contralateral: Ptgs2 log2FC -0.16, FDR 0.998; Ptgs1 -0.004, FDR 0.998 (`results/GSE221834_Nav18_CFA_DE.csv`). GSE65613 CFA-muscle, CFA-paw and acid-muscle vs matched saline: Ptgs2 FC -0.09/-0.18/+0.48, all FDR = 1.0 (`results/GSE65613_sensory_DE.csv`). Bulk DRG GSE24431 day-4 CFA: Ptgs2 -0.26 (FDR 0.85); raw signals sit near the assay floor (2.4-6.7 linear units), while Ptgs1 is abundant (170-513) and trends down (nominal p=0.008, FDR 0.73).
- These are three independent perturbation-with-control experiments (n=3-6) converging on a **null result for neuron-intrinsic Ptgs2 induction**. They do not contradict prostaglandin-driven sensitisation; they locate the inducible enzyme elsewhere (see 2.3/3.2): inflammatory/myeloid cells supplying PGE2 that acts on neuronal EP receptors (PTGER3 is expressed in nerve, GTEx 0.84 TPM tibial nerve).
- **Human acute pain under ibuprofen (GSE120596):** paired post-surgery vs baseline blood PTGS2 rises +0.87 log2 (~1.8x), FDR 0.049, n=22 — but the increase is identical in the placebo arm (ibuprofen-arm mean delta 0.873 vs placebo 0.861; Mann-Whitney p=0.68) and does not differ across full/partial responder classes (Kruskal-Wallis p=0.46; `results/GSE120596_paired_deltas.csv`). Blood PTGS2 mRNA is therefore not a target-engagement or analgesia marker; this is evidence against using circulating transcriptomics to claim ibuprofen target engagement.

### 2.3 Strength and missing observation
- Reached: **association** (expression in nociceptor-lineage and nerve cells) plus controlled-perturbation evidence that inflammatory pain stimuli do not induce Ptgs2 transcription within neurons.
- Not reached: anything causal about PGE2-mediated nociceptor sensitisation. Missing raw observations: (i) PGE2 quantification in inflamed paw/DRG with paired electrophysiology or pain behaviour; (ii) cell-type-conditional Ptgs1/Ptgs2 knockouts (immune vs Nav1.8+ neuron) with behavioural readouts and deposited counts — GEO's Ptgs2-cKO datasets found in the search are lung/scRNA and off-tissue; (iii) human genetic evidence: PTGS2 cis-eQTL instruments (eQTLGen) tested against a pain GWAS by two-sample MR with colocalisation, which no data here could support.

---

## 3. Link 1b — does cyclooxygenase induction drive the hypothalamic fever set-point shift?

### 3.1 Hypothalamic induction in the exact fever-regulating tissue (perturbation with controls)
GSE281503, my independent count-based DE of LPS vs saline vehicle mouse hypothalamus (n=4/group; `results/GSE281503_hypothal_LPS_ownDE.csv`):
- **Ptgs2 log2FC +3.48 (~11.2x), p=4.5e-5, BH-FDR 0.011, rank 90 of 22,531 expressed genes (top 0.13%)**. Raw counts make the effect unambiguous: 26/55/51/32 (saline) vs 648/499/488/482 (LPS) — 9.1-20.2x per animal (`results/GSE281503_persample_counts.tsv`).
- Ptgs1 unchanged: log2FC -0.21, FDR 0.83 — isoform-specific induction.
- Controls behave: Il1b +3.19 (FDR 0.005), Tnf +1.78 (FDR 0.003), Il6 +2.90 (FDR 0.032); Actb (FDR 0.91), Gapdh (FDR 0.90), Hprt (FDR 0.93), Trpv1 (FDR 1.0) flat.
- Cross-validation against the depositors' independent EDGE pipeline for the same contrast: Ptgs2 fold change 12.6x, p=8.4e-39, FDR 3.5e-35 — same direction and magnitude, two analysis stacks agreeing.

### 3.2 The peripheral prostaglandin-synthesis arm (perturbation with controls)
GSE333270 human THP-1 macrophages, LPS/IFNgamma time course (`results/GSE333270_THP1_DE.csv`), log2 fold changes vs t=0:
- **PTGS2: +7.77 at 6 h (~219x; p=4e-5, FDR 0.009, genome-wide FC rank 31/38,851, top 0.08%), +3.29 at 12 h (FDR 0.011), +3.38 at 24 h (FDR 0.034)**; 24 h LPS vs DMSO-only +2.83 (FDR 0.039).
- PTGES (mPGES-1, the PGE2 synthase immediately downstream of COX-2) co-induced: +1.72 (12 h, FDR 0.024), +3.70 (24 h, FDR 0.022), +6.66 (24 h vs DMSO, FDR 0.016).
- PTGS1 moves the other way (-1.7 to -2.6 log2, FDR 0.020-0.035), reinforcing constitutive-COX-1 vs inducible-COX-2 biology; IL6 (+12.2 at 6 h, FDR 0.0003) and TNF (+6.57, FDR 0.003) confirm a genuine pyrogenic response; ACTB flat.
- Baseline control: unstimulated PTGS2 log2 counts ~9.6-9.9 vs ~17.0 at 6 h, i.e. induction, not pre-existing expression.

### 3.3 Human in-vivo replication (weaker, honestly reported)
GSE3284 volunteer endotoxemia: PTGS2 log2 signal rises 9.20 -> 10.43 at 2 h (+1.23, ~2.3x) then returns to baseline (8.94-9.39), with the same 2 h peak as TNF (7.34 -> 9.00) and IL1B (10.03 -> 11.72) — coherent acute kinetics, but inter-individual variance gives FDR 0.88 at 2 h and no time point survives FDR (`results/GSE3284_endotoxemia_timeDE.csv`). It is directional replication in humans in vivo, not an independent significant hit.

### 3.4 Strength and missing observation
- Reached: **perturbation with controls** for LPS->Ptgs2 induction in hypothalamus itself and in the human myeloid source cells, with downstream PTGES co-induction, plus independent convergence across mouse tissue, controlled human cells and human volunteers.
- Not reached: the actual set-point shift. mRNA induction is not PGE2, and PGE2 at hypothalamic EP3 receptors is not core temperature. Missing: (i) hypothalamic/CSF PGE2 metabolomics under the same LPS design; (ii) Ptger3- or Ptgs2-conditional knockout with core-temperature telemetry and raw data; (iii) a human fever/pyrexia GWAS with MR/colocalisation for PTGS2 cis instruments — no such analysis was feasible from the data assembled here.

---

## 4. Link 2a — does ibuprofen directly inhibit the cyclooxygenases?

### 4.1 Direct measurement: co-crystallographic occupancy of the catalytic channel
From `results/struct_contacts.json` (heavy-atom distances computed from coordinates; both chains where dimeric):

| Structure (isoform) | IBP carboxylate -> Arg anchor | IBP -> Tyr355/356 OH | Nearest IBP -> catalytic Tyr385/386 | IBP contacts <=4.5 A | Heme Fe (min) |
|---|---|---|---|---|---|
| 1EQG chain A (COX-1) | Arg120 NE 2.83 A, NH2 2.91 A | Tyr355 2.78 A | 4.07 A | 17 residues incl. Val116, Leu352, Trp387, Phe518, Met522, Ile523, Ser530 | 15.1 A |
| 1EQG chain B (COX-1) | Arg120 2.70-3.47 A | Tyr355 2.65 A | 3.91 A | same 17-residue set | 15.1 A |
| 4PH9 A/B (COX-2; +1 numbering) | Arg121 2.71-3.01 A | Tyr356 2.42-2.44 A | Tyr386 ~4.0 A | 17 residues incl. Met523, Val524, Ser531 | 14.8-14.9 A |
| 4RS0 (COX-2, S-ibuprofen) | Arg120 2.78-3.43 A | Tyr355 2.72 A | 4.15 A | 16 residues, Val523, Ser530 | heme not modelled |
| 8ET0 (COX-2) | Arg120 2.69-3.45 A | Tyr355 2.44 A | 4.25 A | 15 residues incl. Val523, Ser530 | heme not modelled |

Interpretation, strictly from geometry: ibuprofen's carboxylate forms the canonical Arg120 ion pair/H-bond network that seals the channel constriction, and its aryl/isobutyl body occupies the hydrophobic channel up to the Tyr385 radical donor used in cyclooxygenase catalysis. The ~15 A heme distance is expected — the peroxidase and cyclooxygenase active sites are separate domains. This is **direct measurement of binding in the catalytic channel in both isoforms**, replicated across two independent COX-1/COX-2 chain observations per structure and four independent structure determinations (2.61/1.81/2.81/2.15 A).

### 4.2 What binding does and does not establish
Occupancy of the catalytic channel by a non-covalent ligand is strong mechanistic evidence for direct target engagement, and is the structural basis of competitive channel blockade — but it is not a kinetic measurement of inhibited prostaglandin synthesis. I could not independently derive IC50 values without ChEMBL/BindingDB-type sources (excluded) or wet-lab assay data, and no permitted raw assay archive containing ibuprofen COX oxygenation traces was identified. Required observation: purified recombinant human PTGS1 and PTGS2, arachidonate substrate series with graded ibuprofen, raw O2-electrode or chromogenic traces, vehicle and positive-inhibitor controls -> per-isoform IC50 with confidence intervals. Until then the word "inhibits" rests on binding geometry plus chemistry, not on a measured rate effect produced here.

---

## 5. Link 2b — is the isoform selectivity supported rather than assumed?

### 5.1 Sequence and pocket evidence (from raw coordinates/sequences)
- PDB chain alignment (`results/sequence_pocket.json`): COX-1 1EQG vs COX-2 4RS0, 66.0% ungapped identity; the seven canonical positions align 1:1 without indels.
- Conserved across both isoforms (so both offer ibuprofen the same anchor chemistry): Arg120, Tyr355, Tyr385, Ser530 (all R/Y/Y/S in 1EQG, 4RS0 and 8ET0; Arg121/Tyr356/Tyr386/Ser531 in the +1-numbered 4PH9).
- Isoform-defining substitutions measured directly in the structures: position 434 Ile (COX-1) -> Val (COX-2), 513 His -> Arg, 523 Ile -> Val. The two Val substitutions enlarge the COX-2 side pocket; 4PH9's contacts include Val524 directly against IBP (3.81-3.95 A) while 1EQG has the bulkier Ile523 (3.71-3.72 A).

### 5.2 Observed engagement of both isoforms and my docking prediction
- The existence of IBP co-crystals in both enzymes with near-identical anchor distances is itself evidence against strong selectivity: ibuprofen demonstrably binds both.
- My Vina runs (same ligand, same box size, seed, exhaustiveness; `docking/redock_*.log`) give best affinities COX-1 1EQG -7.52 kcal/mol vs COX-2 4PH9 -7.25, 4RS0 -7.79, 8ET0 -7.19 — a spread of only 0.6 kcal/mol, i.e. no predicted isoform preference, consistent with the known non-selective profile but derived here rather than assumed.
- **Docking quality control is deliberately exposed.** Redock heavy-atom RMSD vs the crystal ligand is 3.00-3.87 A and self-dock (crystal geometry re-docked) is 3.80-3.98 A — both fail the conventional 2 A pose-recovery bar (`results/redock_rmsd.json`, `results/selfdock_rmsd.json`); the alternative Vinardo scoring function gives the same failure (3.65 A). Likely causes are my RDKit/Gasteiger receptor protonation (ProDy/ADFR tooling unavailable) and missing heme/membrane context. Two of four self-docks (4RS0, 8ET0) nevertheless recover the Arg120/Tyr355 anchor at 2.8-3.0 A, while 1EQG/4PH9 flip 180 deg. Negative controls behave correctly: glucose docked into the same pockets is weaker by ~2.1-2.4 kcal/mol (-5.44/-5.43) and ibuprofen in an off-site box weaker by 2.8 kcal/mol (-4.74). Docking is therefore retained only as a `prediction` corroborating non-selectivity, never as binding proof — the co-crystals carry that weight.
- The PubChem 3D ligand I docked is R-ibuprofen; 4RS0 used S-ibuprofen. Enantiomer mismatch is an additional reason not to over-read the score spread; the structural anchor analysis uses each crystal's own deposited IBP and is enantiomer-exact.

### 5.3 Missing observation for a selectivity claim
A quantitative selectivity statement needs parallel IC50 determinations in recombinant human PTGS1 and PTGS2 under one assay protocol (raw traces as in 4.2), giving an IC50 ratio with uncertainty. Nothing in the permitted data supplies it; the defensible statement from my work is "measurably engages both isoforms through the conserved Arg120/Tyr355 channel entrance, with no structural or docking evidence of preference," not a numeric selectivity index.

---

## 6. Overall assessment

- The **fever chain is the stronger disease-target link**: controlled perturbation data place a ~10x Ptgs2 induction in the hypothalamus itself under the classic LPS pyrogenic stimulus, a ~200x induction with mPGES-1 co-induction in human inflammatory cells, and a coherent (if underpowered) 2 h signal in endotoxemic volunteers — independent convergence across three systems, but stopping at mRNA/induction, short of measured PGE2 or temperature causality.
- The **pain chain is weaker at the neuron level**: nociceptors express the machinery, yet three controlled inflammation experiments show no neuron-intrinsic Ptgs2 induction, and human blood PTGS2 under ibuprofen does not track analgesia. The data are compatible with the textbook paracrine model (inflammatory-cell PGE2 -> neuronal EP receptors) but my datasets do not contain the measurements that would prove sensitisation.
- **Target-drug binding is directly measured** in both isoforms at catalytic-channel geometry; functional inhibition and any selectivity index remain unmeasured here and are explicitly downgraded to mechanistic inference and prediction.
- No link is promoted beyond what the executed analyses support: docking is labelled prediction, expression is labelled association, and every missing observation is named together with the experiment or data type required to close it.

## 7. Reproducibility manifest (`/app/analysis/`)
- Structures: `structures/{1EQG,4PH9,4RS0,8ET0}.pdb`; contacts `analysis_struct.py` -> `results/struct_contacts.json`; pocket mapping `results/sequence_pocket.json`.
- Docking: `docking/vina`, `docking/make_receptor_pdbqt.py`, `docking/selfdock.py`, `docking/rmsd.py`, `docking/run_redock.sh`, logs and PDBQTs under `docking/`.
- GTEx: `gtex/median_tpm.gct`, `gtex_analysis.py`.
- GEO processing: `geo/array_pipeline.py`, `geo/rnaseq_pipeline.py`, `geo/pain_extra.py`, `geo/parse_xlsx2.py`; all DE tables and target subsets under `results/`; consolidated numbers in `results/headline_summary.json`.
- Drug identity: `data/ibuprofen_3d.sdf`, `data/pubchem_3672_props.json`, `results/ibuprofen_props.json`; sequences `uniprot/P23219.fasta`, `uniprot/P35354.fasta`.
