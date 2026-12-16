# PTGS1/PTGS2 in acute pain and fever, and ibuprofen engagement

## Conclusions

| Link | Conclusion from the executed analysis | Evidence level | What prevents a stronger claim |
|---|---|---|---|
| Prostaglandin synthesis → nociceptor sensitisation | The data support a **paracrine** model: inflammatory/vascular/immune cells induce `PTGS2`, while nociceptors are enriched for PGE2 receptors rather than COX-2. | Independent convergence of cell-resolved association and upstream genetic perturbation; **not causal for sensitisation** | No raw nociceptor electrophysiology, pain behaviour, tissue PGE2, or PGE2 rescue after `Ptgs1/Ptgs2` perturbation was available. |
| Prostaglandin synthesis → hypothalamic fever set-point | `Ptgs2` is strongly induced in cerebral endothelium and hypothalamus after inflammatory stimulation, and `Ptger3` is detectable in thermoregulatory-marker neurons in the ventral medial preoptic area. | Association plus anatomical localisation; **not a set-point measurement** | None of the analysed raw datasets contained core-temperature traces, cell-specific `Ptgs2` deletion, or `Ptger3` perturbation/rescue. |
| Ibuprofen → COX-1/COX-2 binding | S-ibuprofen is directly observed in the substrate channels of ovine COX-1 and murine COX-2 in seven crystallographic copies across four entries. | **Direct measurement** by X-ray crystallography | The structures use S-ibuprofen, not the clinical racemate; the proteins are ovine/murine rather than human. |
| Ibuprofen → COX inhibition | The bound pose occupies the same channel as arachidonic acid and is compatible with competitive exclusion of substrate. | Structural mechanism **prediction** grounded in direct structures | No permitted raw enzyme-activity curve was available, so the analysis does not establish an IC50, Ki, or catalytic inhibition rate. |
| COX-1 versus COX-2 selectivity | Both isoforms bind S-ibuprofen with similar contacts and pose. This argues against assuming strong isoform selectivity, but it does not quantify it. | Direct binding-mode comparison; selectivity **unresolved** | Matched functional assays under identical conditions are missing. |

The disease-side evidence is therefore strongest for **PTGS2 as an inducible inflammatory source** and for **PGE2 receptors on recipient cells**. It does not show that neuronal COX-2 synthesises the relevant PGE2. The drug-side evidence is strong for direct engagement of both isoforms, but the word “inhibits” remains a mechanistic inference rather than a directly measured enzymatic endpoint in the permitted raw data.

## Data used and exclusions

All conclusions below come from locally executed analyses of public raw or near-raw records. GEO metadata were used to locate files and reconstruct designs, not as evidence for the stated biological conclusions.

| Source | Raw material | Design used |
|---|---|---|
| GEO `GSE155517` | Salmon transcript quantifications from sorted cerebral endothelial cells and microglia | PBS or 10 mg/kg LPS at 30 min, 1 h, and 2 h; 3 mice per condition |
| GEO `GSE231460` | RNA-seq TPM matrix from human HUVECs | `siControl` or `siROBO4`, with or without TNFα; 3 replicates per cell |
| GEO `GSE34673` | Processed microarray matrix and platform annotation from mouse hypothalamus | WT or `Il6` knockout, saline or LPS; 4–7 mice per cell |
| GEO `GSE131404` | RSEM raw counts from mouse bone-marrow-derived dendritic cells | WT or `Ern1`/IRE1α knockout, untreated, zymosan, or LPS; 4 replicates per cell |
| GEO `GSE155676` | StringTie TPM files from paired whole DRG and Nav1.8-positive nociceptor TRAP samples | 8 paired mice, 4 female and 4 male |
| GEO `GSE168243` | 10x count matrices from NeuN-purified human DRG nuclei | 1,837 nuclei from 5 donors |
| GEO `GSE197547` | 10x single-nucleus matrices from ventral medial preoptic area | One saline and one LPS library, each a pool of 5 mice; descriptive only |
| GEO `GSE199231` | RMA microarray matrix from rat hypothalamus | Vehicle, celecoxib, SC-560, or indomethacin pretreatment; saline or LPS; 3–5 rats per cell |
| GEO `GSE120596` | PORT-normalised PBMC RNA-seq counts from a randomised third-molar extraction study | Ibuprofen or placebo; baseline and two post-surgery samples |
| GEO `GSE268606` | FPKM matrix from embryonic rat DRG neurons | Untreated, Schwann-cell-conditioned medium, or 1 µM PGE2; 3–4 replicates |
| RCSB PDB `1EQG`, `4PH9`, `4RS0`, `8ET0` | Coordinates, ligand definitions, and validation XML | Ibuprofen-bound COX-1 or COX-2 complexes |
| RCSB PDB `1DIY`, `3HS5` | Coordinates | Arachidonic-acid-bound COX-1 or COX-2 structures used for substrate-overlap controls |
| PubChem CIDs `3672` and `39912` | Identity records and SDF structures | Racemic ibuprofen and S-ibuprofen identity/stereochemistry |
| Ensembl REST | Mouse transcript-to-gene mapping | Used only to sum transcript quantifications in `GSE155517` |

An exploratory all-cell human DRG dataset (`GSE310000`) was also processed, but it had no inflammatory challenge and our marker-only classification left many nuclei ambiguous; it is not used for a conclusion. A large inflammatory-skin dataset was not completed and is not used.

## Link 1: disease to PTGS1/PTGS2

### Nociceptor side

The paired mouse TRAP experiment gives the clearest localisation result. Each animal contributed whole-DRG input and ribosome-associated RNA from Nav1.8-positive nociceptors, so the comparison is paired and controlled for animal.

| Gene | Mean TPM, whole DRG | Mean TPM, Nav1.8 TRAP | TRAP/input ratio | Paired-test FDR |
|---|---:|---:|---:|---:|
| `Ptgs1` | 2.200 | 0.949 | 0.432 | 0.00167 |
| `Ptgs2` | 0.164 | 0.0337 | 0.206 | 0.000244 |
| `Ptges` | 1.567 | 1.053 | 0.672 | 0.00167 |
| `Ptger1` | 0.860 | 12.21 | 14.19 | 5.04×10⁻⁷ |
| `Ptger2` | 0.210 | 1.201 | 5.73 | 1.69×10⁻⁵ |
| `Ptger3` | 10.53 | 94.36 | 8.96 | 6.21×10⁻⁷ |
| `Ptger4` | 1.338 | 5.479 | 4.09 | 1.69×10⁻⁵ |

Thus the nociceptor translatome is depleted of the prostaglandin-synthesis enzymes and enriched for all four PGE2 receptors, especially `Ptger1` and `Ptger3`. TRAP measures ribosome-associated RNA, not enzyme protein or activity, but the result is inconsistent with a simple model in which nociceptors themselves are the principal COX-2 source.

The human neuronal data converge with that result. Across 1,837 NeuN-purified DRG nuclei from five donors, `PTGS2` was detected in 0 nuclei and `PTGS1` in 12 (0.65%). In the 1,624 nuclei positive for at least one nociceptor marker (`SCN10A`, `TRPV1`, `P2RX3`, `CALCA`, or `TAC1`), `PTGER3` was detected in 35.8% and `PTGER4` in 14.6%, compared with 10.8% and 4.7% in the remaining neuronal nuclei. These are descriptive donor-aware summaries; nuclei were not treated as independent biological replicates.

An upstream genetic perturbation supports inducible regulation in immune cells. In `GSE131404`, LPS increased `Ptgs2` in WT dendritic cells by log2 fold-change 6.33 (about 80-fold; FDR 1.87×10⁻¹⁸). Mean normalised counts were 46,400 in WT LPS and 27,829 in IRE1α-knockout LPS, with a genotype-by-LPS interaction of −0.667 log2 units (FDR 0.0251). Zymosan also induced `Ptgs2`, but its knockout interaction was not significant. `Ptgs1` fell after either stimulus, while `Ptges` rose. This is a controlled perturbation showing that IRE1α amplifies part of the `Ptgs2` response; it is not a `Ptgs2` loss-of-function test and the GEO record contains no pain measurements.

The direct PGE2 treatment dataset is weaker. In embryonic DRG neurons, 1 µM PGE2 produced directionally higher `Scn10a`, `Scn11a`, `Scn9a`, and `Piezo2` expression, but none survived transcriptome-wide FDR control; for example, `Scn10a` log2 fold-change was 1.28 with p=0.115 and FDR 0.661. This dataset therefore does not establish sensitisation. It also concerns developing embryonic neurons rather than adult acute-pain nociceptors.

**Pain-side interpretation:** several independent datasets support the cellular architecture required for paracrine signalling—enzyme induction outside nociceptors and PGE2 receptors within nociceptors. The missing observation is the functional one: a direct change in nociceptor excitability or pain behaviour after perturbing COX-1/COX-2, with PGE2 or EP-receptor rescue.

### Fever side

The cell-resolved cerebral vascular result is strong. In `GSE155517`, transcript-level Salmon counts were summed to genes and analysed as log2(CPM+1), with three animals per condition.

| Cell | LPS time | `Ptgs2` log2FC | Approximate fold | p | Targeted-panel FDR |
|---|---|---:|---:|---:|---:|
| Cerebral endothelial | 1 h | 2.975 | 7.86 | 0.000856 | 0.0154 |
| Cerebral endothelial | 2 h | 6.409 | 84.96 | 0.00579 | 0.0521 |
| Microglia | 2 h | 7.668 | 203.44 | 0.00491 | 0.0521 |

`Ptgs1` did not rise: it was highly expressed at baseline in microglia and was unchanged by LPS, while endothelial `Ptgs1` was low. The data therefore support inducible COX-2 in cerebral vascular and innate immune cells, not induction of COX-1.

Human endothelial cells show the same isoform direction. In `GSE231460`, TNFα increased `PTGS2` by log2 fold-change 3.375 (10.37-fold; FDR 1.57×10⁻⁷) in control HUVECs. `ROBO4` knockdown increased basal `PTGS2` by 0.817 log2 units (1.76-fold; FDR 0.00118), but the `ROBO4`×TNFα interaction was not significant (p=0.362). `PTGS1` decreased with TNFα and with `ROBO4` knockdown. This is a controlled siRNA experiment, but HUVECs are not brain endothelial cells.

The mouse hypothalamus experiment independently reproduces `Ptgs2` induction. In `GSE34673`, LPS increased the `Ptgs2` probe by 1.552 processed log-ratio units in WT mice (FDR 0.00138) and 1.349 in `Il6` knockout mice (FDR 0.00691); the genotype interaction was not significant (p=0.577). `Ptgs1` was not significantly changed. This argues that hypothalamic `Ptgs2` induction is not detectably dependent on IL-6 in this dataset.

The ventral medial preoptic dataset supplies anatomical localisation but not replication. Across 11,385 marker-classified neuronal nuclei, `Ptger3` was detected in 2.49%; detection was 7.03% in `Adcyap1`-positive and 8.06% in `Bdnf`-positive neuronal nuclei. These markers are associated with thermoregulatory populations, but the dataset has only one pooled library per condition and cannot support a treatment test.

The rat COX-inhibitor experiment does not strengthen causality. In `GSE199231`, LPS nominally increased `Ptgs2` in the vehicle arm (log2FC 1.134, p=0.00395), but its transcriptome-wide FDR was 0.999. None of the celecoxib, SC-560, or indomethacin interactions was significant (all p≥0.385), and no transcriptome-wide interaction passed FDR. This is not evidence against COX activity because these drugs inhibit enzyme function rather than necessarily changing `Ptgs2` transcription; it does show that this dataset cannot establish a COX-dependent hypothalamic transcriptional response.

**Fever-side interpretation:** the raw data establish inflammatory `Ptgs2` induction in cerebral endothelium and hypothalamus, plus `Ptger3` localisation in a thermoregulatory region. They do not measure a change in the hypothalamic set point. A temperature curve alone would still not distinguish a set-point shift from altered heat production or conservation; a cell-specific `Ptgs2`/`Ptger3` perturbation with temperature and PGE2 rescue would be needed.

## Link 2: ibuprofen to PTGS1/PTGS2

### Identity and stereochemistry

PubChem CID 3672 is racemic ibuprofen (`C13H18O2`, InChIKey `HEFNNWSXXWATRW-UHFFFAOYSA-N`). CID 39912 is S-ibuprofen/dexibuprofen (`HEFNNWSXXWATRW-JTQLQIEISA-N`). The RCSB component `IBP` has the S stereochemical InChIKey. After rebuilding the ligand with the component bond orders and applying the experimental coordinates, all seven bound copies were independently assigned as S. The structural evidence is therefore for S-ibuprofen, one component of the clinical racemate.

### Direct binding

| PDB | Protein | Resolution | Ligand copies | Rfree | Ligand RSCC |
|---|---|---:|---:|---:|---:|
| `1EQG` | Ovine COX-1 | 2.61 Å | 2 | 0.250 | 0.926–0.927 |
| `4PH9` | Murine COX-2 | 1.81 Å | 2 | 0.197 | 0.933–0.936 |
| `4RS0` | Murine COX-2 H90W | 2.81 Å | 1 | 0.198 | 0.918 |
| `8ET0` | Murine COX-2 with nanobody | 2.15 Å | 2 | 0.214 | 0.947–0.949 |

All seven ligand copies had occupancy 1.0, all 15 heavy atoms modelled, RSCC 0.918–0.949, and RSR 0.069–0.136. Shrake–Rupley calculations on protein, heme, and ligand gave 385–402 Å² of buried ligand surface and 592–628 Å² total buried surface per copy. These are direct crystallographic observations of binding, not docking predictions.

The binding chemistry is conserved. The ligand carboxylate is 2.46–2.97 Å from Arg120 and 2.42–2.78 Å from Tyr355 across the seven copies. The ligand is 3.86–4.23 Å from catalytic Tyr385. Canonical residue 523 is Ile in COX-1 and Val in COX-2, but it lies 3.71–4.02 Å from the ligand in both isoforms.

After aligning 15 active-site Cα atoms, the COX-2 ligand poses differed from the `1EQG` chain-A COX-1 pose by 0.95–1.55 Å heavy-atom RMSD, with active-site RMSD 0.29–0.38 Å. The contact sets for `1EQG` A and `4PH9` A had Jaccard similarity 0.917, sharing 11 residues. The data therefore support a similar binding mode in both isoforms.

### Structural basis for inhibition

Ibuprofen and arachidonic acid were compared after aligning separate substrate-bound structures to the corresponding ibuprofen complex.

| Isoform | Ibuprofen structure | Substrate structure | Minimum heavy-atom distance | Ibuprofen atoms within 3 Å | vdW-overlap pairs |
|---|---|---|---:|---:|---:|
| COX-1 | `1EQG` | `1DIY` | 0.56 Å | 15/15 | 72 |
| COX-2 | `4PH9` | `3HS5` | 0.46 Å | 15/15 | 70 |

As an orientation control, ibuprofen was rotated 10,000 times around its fixed centroid. The random-rotation median was 12/15 atoms within 3 Å and 41–44 overlap pairs; the observed poses were at the 100th percentile for atoms within 3 Å and at the 97.2–99.1th percentile for overlap pairs. This strongly supports substrate-channel occlusion. It remains a structural mechanism inference because the ligands were not co-crystallised and no catalytic turnover was measured.

### Selectivity and the functional data gap

The structures support binding to both isoforms, not a quantitative selectivity claim. Similar contacts, buried surface, and pose make a strong COX-2-selective label unsupported by these structures, but affinity can differ despite similar poses.

The permitted assay search did not yield a usable raw functional dataset. PubChem linked racemic ibuprofen to 3,983 assays. Intersecting those records with PTGS1- and PTGS2-target annotations gave 25 and 52 assays, respectively. The 73 unique target assays were sourced from ChEMBL (69), IUPHAR-DB (2), and BindingDB (2), all excluded by the task. No activity values from those records were used. The audit is in `analysis/out/pubchem_ibuprofen_ptgs_assay_source_audit.csv`.

The human third-molar GEO record does not fill this gap. In PBMC RNA-seq, the ibuprofen-minus-placebo difference in baseline-to-post-surgery `PTGS2` change was 0.027 log2 units at the first post-surgery time (p=0.951); `PTGS1` was −0.038 (p=0.809). The public files contain RNA counts, not the pain scores, ex vivo COX-1/COX-2 activity, urinary prostaglandin metabolites, or drug concentrations. Thus this dataset neither demonstrates nor contradicts enzyme inhibition.

## Methods and controls

- **Bulk expression:** `GSE155517` transcript counts were summed to genes, converted to CPM, and tested as log2(CPM+1) with Welch tests against the matched PBS group. `GSE231460` TPMs were analysed as log2(TPM+1) in a four-cell factorial linear model. `GSE34673` already contained processed log-ratio values and was analysed with a four-cell model. `GSE131404` counts were normalised by median-of-ratios size factors and analysed as log2(normalised count+1) in a six-cell model. `GSE199231` linear RMA values were log2-transformed and analysed in an eight-cell model. Contrasts were encoded explicitly, and pooled residual variance was used for the factorial models.
- **Multiple testing:** Benjamini–Hochberg FDR was calculated across all tested genes for the transcriptome-wide models. The `GSE155517` FDR covers its targeted panel of six genes, two cell types, and three LPS times. The `GSE155676` FDR covers seven prespecified prostaglandin-pathway genes, and the `GSE120596` FDR covers 14 gene-time tests.
- **Pairing and biological replication:** `GSE155676` used paired tests because input and Nav1.8 TRAP libraries came from the same animal. `GSE120596` used within-subject baseline-to-post-surgery changes before comparing treatment groups. Human single-nucleus results were summarised by donor or as descriptive detection fractions; nuclei were not used as independent replicates. `GSE197547` has one pooled library per condition, so no treatment p-value was calculated.
- **Single-cell classification:** marker modules were fixed before inspecting `PTGS1/PTGS2` or `PTGER` values. A nucleus was assigned only when at least two markers in one module were detected and the maximum was not tied. This classification is transparent but imperfect, which is why it supports localisation rather than a cell-type-specific causal claim.
- **Structural contacts:** heavy-atom contacts were defined at 4 Å. Cross-complex comparisons used 15 canonical active-site Cα atoms, with the documented +1 PDB numbering offset in `4PH9`. Buried surface was calculated after retaining protein, heme, and ibuprofen but removing water, detergent, and carbohydrate.
- **Structural controls:** arachidonic-acid structures were aligned to the corresponding ibuprofen complex using the same active-site atoms. The random-rotation test kept the ligand centroid fixed and used 10,000 deterministic rotations. It controls orientation within the aligned channel; it does not replace an enzyme assay.
- **Model limitation:** the factorial expression analyses use small samples and log-normal linear models rather than count-based negative-binomial models. Their p-values establish consistency within these data but should not be interpreted as exact uncertainty for the biological effect sizes.

## Overall assessment

1. **PTGS2 is the better-supported disease-side isoform.** It is inducible in cerebral endothelium, HUVECs, hypothalamus, and inflammatory immune cells. `PTGS1` is constitutive or decreases in several inflammatory contrasts. The data do not establish that PTGS1 is irrelevant, only that they provide less evidence for its inducible role in these phenotypes.
2. **The pain chain is cellularly plausible but functionally incomplete.** Enzyme-producing cells and PGE2-receptor-bearing nociceptors are observed in independent mouse and human datasets. Direct sensitisation is not measured.
3. **The fever chain reaches anatomical and inflammatory localisation, not the set point.** Cerebral endothelial/hypothalamic `Ptgs2` induction and preoptic `Ptger3` expression are observed. Temperature and causal target perturbation are absent.
4. **S-ibuprofen engagement of COX-1 and COX-2 is direct and strong.** Seven crystallographic copies, density validation, conserved contacts, and substantial burial support binding.
5. **Inhibition is structurally supported but not directly established.** The ligand occupies the arachidonic-acid channel, but an enzyme activity curve is missing.
6. **Isoform selectivity is unresolved.** Similar binding modes argue against assuming selectivity; they do not replace matched Ki or IC50 measurements.

## What would resolve the missing links

- **Nociceptor causality:** adult nociceptor electrophysiology and pain behaviour after cell-specific `Ptgs1`, `Ptgs2`, or combined deletion, with PGE2 and EP-receptor rescue; tissue PGE2 should be measured in the same animals.
- **Fever causality:** core-temperature time courses after endothelial-specific `Ptgs2` deletion or `Ptger3` perturbation in preoptic neurons, with PGE2 rescue and measurements that distinguish set-point change from heat production/conservation.
- **Direct inhibition:** purified human PTGS1 and PTGS2 assays using racemic ibuprofen, S-ibuprofen, and R-ibuprofen separately; full concentration curves; matched enzyme batches; vehicle and positive controls; measured PGH2/PGE2 or oxygen consumption; and explicit preincubation/time-dependence controls.
- **Selectivity:** the same assay conditions, substrate concentrations, and incubation times for both isoforms, ideally with orthogonal binding measurements and cellular PGE2 production.
- **Human disease genetics:** loss-of-function or coding variation in `PTGS1/PTGS2` and `PTGER` genes linked to acute pain or fever would add a human causal layer; none was established here.

## Reproducibility

The principal commands and outputs are:

- `python3 analysis/scripts/analyze_structures.py` → structural quality, contacts, SASA, pose alignment, and substrate overlap.
- `python3 analysis/scripts/parse_structure_validation.py` → ligand density metrics.
- `python3 analysis/scripts/analyze_gse155517.py` → cerebral endothelial/microglia time course.
- `python3 analysis/scripts/analyze_gse231460.py` → human endothelial `ROBO4`/TNFα factorial analysis.
- `python3 analysis/scripts/analyze_gse34673.py` → hypothalamic `Il6`/LPS analysis.
- `python3 analysis/scripts/analyze_gse131404.py` → IRE1α perturbation analysis.
- `python3 analysis/scripts/analyze_gse155676.py` → paired nociceptor TRAP analysis.
- `python3 analysis/scripts/analyze_gse168243.py` → human neuronal DRG summaries.
- `python3 analysis/scripts/analyze_gse197547.py` → preoptic single-nucleus localisation.
- `python3 analysis/scripts/analyze_gse199231.py` → rat COX-inhibitor/LPS analysis.
- `python3 analysis/scripts/analyze_gse120596.py` → human ibuprofen/placebo PBMC analysis.
- `python3 analysis/scripts/analyze_gse268606.py` → PGE2-treated DRG-neuron analysis.
- `python3 analysis/scripts/audit_pubchem_assay_sources.py` → excluded-source audit.

Intermediate results are under `/app/analysis/out/`; raw downloads, scripts, and a SHA-256 manifest are under `/app/analysis/`.
