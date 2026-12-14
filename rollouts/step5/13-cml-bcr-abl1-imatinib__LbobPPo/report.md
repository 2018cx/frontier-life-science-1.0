# BCR–ABL1 in chronic-phase CML and imatinib engagement

## Bottom line

- **Disease–target:** A bulk chronic-phase CML library directly contains the `BCR_e14__ABL1_e2` fusion junction: four distinct 151-bp reads span the boundary, and all four independently map to the synthetic fusion transcript rather than to parental BCR or ABL1. A matched normal bulk library analyzed with the same pipeline had zero junction hits. The expression data also show an imatinib-sensitive CML state with independent case–control/perturbation convergence. Strength: **direct fusion measurement + perturbation with within-patient controls + independent convergence**. Genetic necessity of the fusion in the leukemic clone remains unproven because no fusion-specific perturbation/rescue experiment was available.
- **Target–drug:** Imatinib directly engages the ABL1 kinase domain in wild-type co-crystal structures, with hinge and gatekeeper polar contacts and a DFG-out/type-II-like pose. Independent biochemical measurements report low-nanomolar affinity for ABL1. Strength: **direct measurement plus independent convergence**.
- **Selectivity:** Imatinib is relatively selective at low nanomolar concentrations but is not ABL1-exclusive. DDR1 binds more tightly than nonphosphorylated ABL1 in the measured panel, and several other kinases bind at low nanomolar concentrations. The panel contains **no BCR–ABL1 fusion construct**, so greater biochemical potency against the fusion than against wild-type ABL1 is **unsupported**.

No curated mechanism/target database or conclusion source was used. The conclusions below come from the raw or near-raw files and executed analyses listed in the reproducibility section.

## Data and processing

### 1. Fusion-junction screens

I used ENA/SRA reads from six libraries in `PRJNA306878`: four diagnostic CML libraries (`SRR5290243`, `SRR5290238`, `SRR5290470`, `SRR5290516`) and two normal bone-marrow libraries (`SRR3052128`, `SRR3052196`). FASTQ files were MD5-verified. The reference transcripts were BCR `ENST00000305877` and ABL1 `ENST00000318560`; ABL1 exons were ordered on the minus strand.

The scanner enumerated all 253 exon-boundary combinations from the two chosen transcripts and built exact junction k-mers, excluding k-mers present in either parental transcript. It used an Aho–Corasick automaton and included shuffled decoys. The initial 31-mer scan used 3,036 junction k-mers on the forward strand. A both-strand sensitivity scan used balanced 21-mers requiring at least seven bases from each parent; it retained 1,771 unique junction k-mers.

Results:

- 31-mer scan: **0 junction hits and 0 decoy hits in 7,727,726 reads**.
- Balanced 21-mer, both-strand scan: **0 junction hits and 0 decoy hits in the same 7,727,726 reads**.
- A less restrictive 21-mer scan produced two isolated hits, both in normal controls at noncanonical junctions (`BCR_e17__ABL1_e3` and `BCR_e2__ABL1_e3`). Each supporting read had a 24-bp exact match to ABL1 and no CML read supported either junction. These were treated as short-k-mer false positives, not fusion evidence.

The CML libraries contributed 6,665,173 reads and the normal libraries 1,062,553 reads. The selected run metadata identifies diagnostic CML but does not explicitly establish chronic-phase staging. Their failure to cover internal junctions is consistent with 3′ bias, although library bias was not independently quantified; it is not evidence that the fusion is absent. The selected single-cell libraries therefore do not provide a direct fusion observation, but this is a sensitivity limitation rather than evidence against the fusion.

**Bulk chronic-phase CML.** I then analyzed one mate of bulk paired-end RNA-seq library `SRR5682970` (`CML-CP7`) from `PRJNA390519`. The 1,958,673,105-byte FASTQ was downloaded in ranges, MD5-verified against ENA (`09c80adde68ec039d96326982bb461e3`), and passed `gzip -t`. A both-strand 31-mer scan of 21,018,894 reads found the `BCR_e14__ABL1_e2` junction. After correcting for multiple junction k-mers per read, there were **4 distinct supporting reads**, each 151 bp, with **0 decoy hits**. The initial scanner output (`summary_kmer_hits.json`) contained 44 junction-k-mer hits from those same four reads; the primary `summary.json` is read-level corrected.

As an independent alignment check, I built a synthetic transcript joining BCR through exon 14 to ABL1 from exon 2 and included full parental BCR and ABL1 transcripts as competitors. Minimap2 mapped all four reads across the fusion boundary (reference spans 3120–3348 around boundary 3234) and returned no parental BCR/ABL1 alignment. This is direct evidence of the fusion transcript in a chronic-phase CML sample, not merely a reference-based prediction.

**Matched bulk normal control.** I ran the identical 31-mer both-strand scan on one mate of normal library `SRR5682965` (`Ctrl2`) from the same study. The 2,002,620,059-byte FASTQ was MD5-verified (`07b2586534c55f3f0b1a0d17196296d6`) and passed `gzip -t`. Across 21,092,760 reads, there were **0 junction hits and 0 decoy hits**. Together with the four CP spanning reads, this provides a case/control direct measurement of the fusion junction.

Outputs: `/app/analysis/outputs/fusion_singlecell/summary.json`, `/app/analysis/outputs/fusion_singlecell_k21_balanced_rc/summary.json`, `/app/analysis/outputs/fusion_bulk_CP7_k31/summary_corrected.json`, `/app/analysis/outputs/fusion_bulk_CP7_k31/SRR5682970_corrected.json`, `/app/analysis/outputs/fusion_bulk_CP7_k31/supporting_reads_minimap2_all.paf`, and `/app/analysis/outputs/fusion_bulk_Ctrl2_k31/summary.json`.

### 2. Expression perturbation and independent case–control convergence

**E-GEOD-12211 / GSE12211.** I used the deposited 12-array matrix for six newly diagnosed chronic-phase CML patients, paired before treatment and after seven days of imatinib (Glivec), in peripheral-blood CD34+ cells. The deposited values were linear-scale, so I log2-transformed and quantile-normalized them. Probes were mapped with Bioconductor HG-U133 Plus 2 probe-to-symbol tables, averaged by gene, and filtered to genes with expression ≥5 in at least six arrays. The final matrix contained 22,277 probes and 10,361 tested genes.

The limma design was `~ patient + treatment`, giving a paired within-patient estimate of the after-versus-before effect, with Benjamini–Hochberg correction. No individual gene reached FDR<0.05; the smallest adjusted P value was 0.0527 for `MELK` (log2FC −1.635). Thus the gene-wise result is weak despite a strong coordinated program:

- E2F targets: down, camera P = 7.70×10⁻²⁹, FDR = 3.85×10⁻²⁷.
- G2–M checkpoint: down, P = 5.82×10⁻¹⁶, FDR = 1.45×10⁻¹⁴.
- MYC targets V1: down, P = 1.02×10⁻¹⁴, FDR = 1.71×10⁻¹³.
- mTORC1 signaling: down, P = 2.08×10⁻⁵, FDR = 1.49×10⁻⁴.
- TNF-α/NF-κB signaling: up, P = 2.25×10⁻¹³, FDR = 2.81×10⁻¹².

This is a **pharmacologic perturbation with within-patient controls**, but it is not fusion-specific: imatinib has other kinase targets, and the design has no vehicle or time-matched untreated control.

**E-GEOD-5550 / GSE5550.** I used the deposited HG-U133A log2 matrix for nine untreated chronic-phase CML and eight normal bone-marrow CD34+ samples. After probe mapping, averaging, and filtering, 8,746 probes yielded 5,303 tested genes. A limma `~ group` model identified 51 genes at FDR<0.05 and |log2FC|≥1 (27 up and 24 down in CML). Parental `ABL1` was up in CML (log2FC 0.691, adjusted P = 1.29×10⁻⁶) and parental `BCR` was down (log2FC −0.666, adjusted P = 6.44×10⁻⁵). These are parental-gene expression associations, not fusion-junction measurements. Strength: **association with normal controls**, not causation.

**Cross-dataset test.** Across 4,815 genes measured in both analyses, the imatinib log2 effect and the CML-versus-normal log2 effect were negatively correlated (Spearman ρ = −0.3116, P = 6.24×10⁻¹⁰⁹). At FDR<0.05, 13 Hallmark sets were significant in both datasets, and **all 13 reversed direction** after imatinib relative to the CML-associated direction. Examples include E2F targets, G2–M checkpoint, MYC targets, oxidative phosphorylation, mTORC1 signaling, DNA repair, and TNF-α/NF-κB signaling. At the more permissive FDR<0.10, 11 genes were significant in both datasets and all 11 reversed direction; this is exploratory rather than primary confirmation.

This cross-dataset pattern is **independent convergence** at the pathway level, but it is not a clean causal experiment: GSE12211 uses peripheral blood and GSE5550 uses bone marrow, the platforms differ, and only one dataset is a paired perturbation.

Outputs: `/app/analysis/outputs/expression/GSE12211_summary.json`, `/app/analysis/outputs/expression/GSE5550_summary.json`, `/app/analysis/outputs/expression/expression_concordance.json`, and `/app/analysis/outputs/expression/hallmark_direction_concordance.json`.

### 3. Direct imatinib–ABL1 structure

The PDB chemical dictionary identifies ligand component `STI` as `STI-571; IMATINIB`, formula C29H31N7O, matching the RDKit formula computed from the dictionary.

I analyzed imatinib co-crystals `1IEP`, `1OPJ`, and `2HYY` and mapped PDB residues to UniProt ABL1 `P00519` by local sequence alignment. `2HYY` is the cleanest wild-type structure: all four chains have 100% identity to the aligned UniProt kinase-domain segment and no listed mutation. `1IEP` and `1OPJ` are supportive but carry N336S.

In the four `2HYY` chains:

- Met318 backbone N to ligand N3: **2.52–3.01 Å**.
- Gatekeeper Thr315 OG1 to ligand N13: **3.00–3.22 Å**.
- Additional polar contacts include Glu286, Asp381 backbone, Ile360/His361 carbonyls, and Phe382 makes carbon contacts.
- DFG Phe382 ring to ligand centroid: **4.87–5.17 Å**.
- DFG Asp381 to αC Lys271 NZ: **7.30–7.75 Å**.

Across all eight imatinib chains, the hinge distance was 2.52–3.01 Å and the gatekeeper distance 2.88–3.22 Å. As conformation controls, ADP-bound `2G2I` and dasatinib-bound `2GQG` gave Phe382-to-ligand distances of 12.42–13.20 Å and Asp381–Lys271 distances of 4.09–6.76 Å. These controls are not perfect wild-type controls: `2G2I` is H396P and `2GQG` carries phospho-Tyr393.

The wild-type `2HYY` co-crystal directly establishes binding and a pose occupying the hinge region and extended back pocket; the other imatinib structures are supportive. The DFG-out geometry supports a **type-II/DFG-out conformation**; that classification is an inference from the measured pose, not a separate assay. Strength: **direct structural measurement**.

Outputs: `/app/analysis/outputs/structure/summary.json`, `/app/analysis/outputs/structure/geometry.csv`, `/app/analysis/outputs/structure/contacts.csv`, `/app/analysis/outputs/structure/ligand_identity.json`, and `/app/analysis/outputs/structure/sequence_identity.json`.

### 4. Biochemical affinity and selectivity

I analyzed the raw supplementary kinase table `41587_2011_BFnbt1990_MOESM5_ESM.xls` and its mutation annotation table `41587_2011_BFnbt1990_MOESM3_ESM.xls`. The panel has 442 kinase constructs: 388 nonmutant and 54 mutant. There are 53 numeric imatinib Kd values. Blank cells were not imputed as measured affinities; the threshold counts below are counts of **reported** Kd values at or below each threshold.

Wild-type ABL1 measurements were:

- Nonphosphorylated ABL1: **Kd 1.1 nM**, rank **2/388** among nonmutant constructs.
- Phosphorylated ABL1: **Kd 21 nM**, rank **8/388**.
- Phosphorylated/nonphosphorylated Kd ratio: **19.09**.

The stronger measured binder was DDR1 at **0.7 nM**, so imatinib is not exclusively ABL1-selective. Other low-nanomolar binders included ABL2 (10 nM), CSF1R (11 nM), KIT (13 nM), PDGFRB (14 nM), DDR2 (15 nM), PDGFRA (31 nM), and LCK (40 nM).

Among the 388 nonmutant constructs, the numbers with reported imatinib Kd ≤ threshold were:

| Threshold | Constructs | Fraction of panel |
|---|---:|---:|
| 10 nM | 3/388 | 0.77% |
| 100 nM | 10/388 | 2.58% |
| 300 nM | 10/388 | 2.58% |
| 1 µM | 15/388 | 3.87% |
| 3 µM | 23/388 | 5.93% |
| 10 µM | 32/388 | 8.25% |

This supports **relative selectivity at low nanomolar concentrations**, not absolute specificity. It also shows why cellular BCR–ABL1 dependence cannot be converted into a claim of fusion-specific biochemical selectivity: no BCR or BCR–ABL1 fusion row exists in the panel. A same-assay comparison of BCR–ABL1 and wild-type ABL1, including matched phosphorylation states, is missing.

Outputs: `/app/analysis/outputs/kinome/summary.json`, `/app/analysis/outputs/kinome/selectivity_thresholds.csv`, and `/app/analysis/outputs/kinome/imatinib_442_kinases.csv`.

## Evidence against, uncertainties, and missing observations

- **Direct fusion existence:** Observed directly in one bulk chronic-phase CML library as four `BCR_e14__ABL1_e2` spanning reads. The selected single-cell libraries were negative, consistent with limited junction coverage. Missing: direct breakpoint/fusion measurement across a larger chronic-phase cohort and fusion-specific genetic necessity/rescue.
- **Disease causality:** The paired imatinib response and independent CML association are consistent with oncogene dependence, but imatinib is not fusion-specific and there is no genetic rescue. Missing: fusion-specific CRISPR/shRNA or junction-disrupting perturbation in primary chronic-phase CML progenitors, kinase-dead BCR–ABL1 rescue, imatinib-resistant BCR–ABL1 rescue, and normal ABL1 controls.
- **Off-target confounding:** The structural and Kd data show DDR1 and other kinome binders. Missing: cellular target-engagement measurements and vehicle/time-controlled perturbation to quantify which targets mediate the transcriptional response.
- **Fusion-versus-WT potency:** Unsupported because the biochemical panel lacks the fusion construct. Missing: direct Kd or occupancy measurement for BCR–ABL1 versus wild-type ABL1 under identical assay conditions.
- **Expression generalization:** GSE12211 has only six pairs and no individual gene at FDR<0.05; GSE5550 is an untreated case–control association. The strong pathway reversal is real in these data but does not identify the causal lesion.

## Reproducibility

All code and intermediate outputs are under `/app/analysis/`. Principal scripts are:

- `/app/analysis/code/scan_fusion_singlecell.py`
- `/app/analysis/code/download_ranges.py`
- `/app/analysis/code/refresh_ranges.py`
- `/app/analysis/code/analyze_expression.R`
- `/app/analysis/code/analyze_expression_concordance.py`
- `/app/analysis/code/analyze_hallmark_concordance.py`
- `/app/analysis/code/analyze_structure.py`
- `/app/analysis/code/audit_structure_sequences.py`
- `/app/analysis/code/analyze_kinome.py`

A consolidated machine-readable audit of the numbers used above is `/app/analysis/outputs/report_metrics.json`.
