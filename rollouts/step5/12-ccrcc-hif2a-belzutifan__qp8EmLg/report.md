# HIF-2A dependence and belzutifan engagement in ccRCC

## Bottom line

**Disease → target.** The allowed workbooks support a **context-specific functional contribution of HIF-2A to a growth/viability readout in 786-O**, most clearly through rescue by wild-type HIF-2A after THOC2 or ALYREF perturbation. They do **not** establish that 786-O, A498, or another ccRCC model requires endogenous HIF-2A for basal growth: no explicitly labeled HIF-2A/EPAS1 knockout or knockdown growth arm is present in a ccRCC model. A498 has strong upstream perturbation phenotypes but no HIF-2A rescue or loss-of-function arm.

**Target → drug.** The permitted structural records do **not strictly establish direct engagement of human HIF-2A by the exact belzutifan chemical entity**. They provide strong convergent evidence: exact belzutifan is directly co-crystallized with mouse HIF-2A, human HIF-2A is directly co-crystallized with the related PT2385 ligand, and the ligand-contact pocket is conserved. The missing observation is an exact belzutifan–human HIF-2A co-complex or a direct binding measurement using purified human HIF-2A and belzutifan.

## Sources and analytical method

Only the two authorized numeric workbooks and PDB/UniProt records were used. No source paper, landing page, figure, answer database, or benchmark source was opened.

| Input | Size | SHA-256 |
|---|---:|---|
| Workbook A, `JCI201639.sdval.xlsx` | 42,982 bytes | `97d9f90e4c5ff84db624bd33488015aeda95b88afd45776580ae358731333e4b` |
| Workbook B, `JCI204613.sdval.xlsx` | 33,809 bytes | `c70388b8b782c9cf6f53d76a98156c15d906e5c21dba901ac42b8e4d02a4cee9` |

The hashes and download URLs are in `/app/analysis/input_manifest.txt`. Workbook cells were read with `openpyxl` in data-only mode. Groups were selected from explicit sheet labels and adjacent replicate cells, usually triplicates; values are reported as mean ± sample SD and ratio of means. Missing cells were not imputed. Because the workbooks do not identify whether adjacent values are technical or independent biological replicates, no population-level p-values are claimed. The sheets also omit assay-axis titles, so the normalized Figure 1 signals are described conservatively as growth/viability readouts rather than a more specific assay.

For structures, entity sequences were mapped to UniProt, heavy-atom contacts were calculated from deposited coordinates at ≤4.0 Å, and human/mouse PAS-B sequences were aligned. Ligand identity was compared using the PDB chemical-component InChIKeys, canonical structures, and a radius-2 Morgan fingerprint. No docking or other prediction was treated as a measurement.

**Grading used:** association → prediction → perturbation with controls → causal/direct measurement → independent convergence. A rescue can establish sufficiency or mediation without establishing necessity.

## 1. Disease to target

### 786-O: HIF-2A rescue supports a functional contribution, not basal necessity

Workbook A Figure 1J shows strong effects of two THOC2 and two ALYREF guides in 786-O, with much smaller effects in the HKC8 renal control:

| Model | THOC2 sg1 / sgCtrl | THOC2 sg2 / sgCtrl | ALYREF sg1 / sgCtrl | ALYREF sg2 / sgCtrl |
|---|---:|---:|---:|---:|
| 786-O | 0.300 (−70.0%) | 0.273 (−72.7%) | 0.559 (−44.1%) | 0.549 (−45.1%) |
| A498 | 0.272 (−72.8%) | 0.314 (−68.6%) | 0.393 (−60.7%) | 0.333 (−66.7%) |
| HKC8 | 0.944 (−5.6%) | 0.964 (−3.6%) | 0.815 (−18.5%) | 0.771 (−22.9%) |

Source cells and all replicate values are in `/app/analysis/selected_groups.tsv`; the formatted estimates are in `/app/analysis/selected_results.txt`.

The decisive HIF-2A experiment is workbook A Figure 1L in 786-O. Wild-type HIF-2A partially restores the readout after either upstream perturbation:

| Guide | EV mean ± SD | HIF-2A WT mean ± SD | WT / EV | WT perturbation / WT sgCtrl |
|---|---:|---:|---:|---:|
| THOC2 sg1 | 0.157 ± 0.040 | 0.337 ± 0.042 | 2.149 | 0.332 |
| THOC2 sg2 | 0.200 ± 0.046 | 0.370 ± 0.026 | 1.850 | 0.365 |
| ALYREF sg1 | 0.187 ± 0.038 | 0.350 ± 0.087 | 1.875 | 0.345 |
| ALYREF sg2 | 0.193 ± 0.015 | 0.347 ± 0.051 | 1.793 | 0.342 |

Across four guides, the mean rescue ratio is **1.917** (range **1.793–2.149**). The rescue is partial: rescued perturbations remain only **33–37%** of the matched HIF-2A-WT sgCtrl signal. Importantly, HIF-2A WT does not increase the sgCtrl signal (**WT sgCtrl / EV sgCtrl = 1.013**), arguing against a nonspecific growth-promoting effect of the expression construct.

Additional workbook A panels are directionally consistent. In Figure 3H and Figure 3I, SOCS3 + HIF-2A / SOCS3 + GFP is **2.095** and **1.903**, respectively, whereas SOCS3 + GFP / SOCS3 is **0.883** and **1.040**. Figure 3J shows no corresponding SOCS3 or HIF-2A effect (SOCS3 / EV **0.983**; SOCS3 + HIF-2A / SOCS3 + GFP **0.961**). These panels do not state a cell line, so they are not used to assign model-specific dependence.

**Grade for 786-O:** causal perturbation/rescue with controls for **HIF-2A sufficiency and mediation in this specific growth-rescue setting**. It is not a demonstration that endogenous HIF-2A is necessary for basal 786-O growth. The missing observation is HIF-2A knockout/knockdown in 786-O with matched non-targeting and HIF-2A-rescue arms and a growth endpoint.

### A498 and other models: direct HIF-2A dependence is not established

- **A498:** Figure 1J shows strong THOC2/ALYREF perturbation phenotypes, but workbook A contains no A498 HIF-2A rescue or loss-of-function arm. HIF-2A involvement is therefore plausible by similarity to 786-O, but remains an inference rather than a model-specific measurement.
- **HKC8:** This renal control has little THOC2 perturbation effect and a smaller ALYREF effect. It contains no HIF-2A functional arm and is not evidence for ccRCC HIF-2A dependence.
- **UMRC2 and other lines:** Workbook A includes ruxolitinib dose responses and expression panels for additional renal models, but no explicit HIF-2A perturbation. For example, the 5 µM ruxolitinib / 0 µM ratio is **0.342** in 786-O, **0.497** in A498, and **1.108** in UMRC2. Those drug-response differences cannot be assigned to HIF-2A because the experiment does not isolate HIF-2A; the workbook also includes JAK1-perturbation and PT2977 controls.
- **Workbook B:** Its only explicitly labeled HIF-2A KO panel is in human T-cell samples, not ccRCC. Across six donors, mean HIF-2A KO / non-targeting signal is **0.419** (donor-level range **0.094–0.717**), but there is no ccRCC growth endpoint. See `/app/analysis/hif2a_ko_audit.txt`.

No explicitly labeled HIF-2A/EPAS1 knockout or knockdown arm appears in workbook A; the label audit is `/app/analysis/workbook_A_hif_labels.txt`. Unlabeled `sg1`–`sg9` panels were not assigned to EPAS1 without metadata.

| Model/context | What is supported | Grade for HIF-2A growth contribution | Missing observation |
|---|---|---|---|
| 786-O | HIF-2A WT partially rescues THOC2/ALYREF perturbation | Causal rescue; sufficiency/mediation | Endogenous HIF-2A loss plus rescue in a basal growth assay |
| A498 | Strong upstream perturbation phenotype only | Association/inference for HIF-2A | HIF-2A loss and rescue |
| HKC8 | Renal control for upstream perturbations | No direct HIF-2A evidence | HIF-2A functional arm |
| UMRC2 and other renal lines | Drug/expression heterogeneity | No direct HIF-2A evidence | Target-specific perturbation with growth endpoint |
| Human T cells in workbook B | Verified HIF-2A KO and drug pharmacodynamics | Wrong disease/cell context | ccRCC growth causality |

**Disease-link verdict:** functional contribution is supported in 786-O in a defined rescue setting; **HIF-2A dependence/necessity is not established in any ccRCC model in the allowed data**.

## 2. Target to drug

### Cellular belzutifan data are pharmacodynamic, not physical engagement

Workbook B Figure S2B contains belzutifan, PT2399, and DMSO arms in human T cells under normoxia and hypoxia. Under hypoxia, belzutifan / DMSO ratios are:

| Readout | Belzutifan / DMSO | Change |
|---|---:|---:|
| NDRG1 | 0.135 | −86.5% |
| GLUT1 | 0.294 | −70.6% |
| VEGF | 0.407 | −59.3% |
| Cyclin D1 | 0.382 | −61.8% |
| PGK1 | 0.719 | −28.1% |
| HIF2A mRNA | 1.446 | +44.6% |
| HIF1A mRNA | 1.133 | +13.3% |

PT2399 produces a similar NDRG1 effect (**0.151** under hypoxia). These data support cellular pathway modulation with drug and comparator controls, but they are in immune cells, not ccRCC, and target-gene suppression is not a physical binding measurement. HIF2A mRNA is not reduced, so the effect should not be described as HIF-2A protein depletion. No belzutifan-treated ccRCC growth arm is present in the authorized workbooks.

### Direct structural measurements: exact drug and human target occur in different records

| PDB record | Resolution | EPAS1 construct | Co-crystallized ligand | Direct observation | Limitation |
|---|---:|---|---|---|---|
| **7W80** | 2.754 Å | Chain B, entity 2; mouse EPAS1 `P97481`; mouse ARNT partner | **72Q**, PDB synonym **Belzutifan** | 22 EPAS1 contact residues, 113 heavy-atom pairs ≤4 Å, minimum 2.931 Å; ligand occupancy 1 | Mouse, not human, HIF-2A |
| **5TBM** | 1.85 Å | Chain A, entity 1; human EPAS1 `Q99814`; human ARNT partner | **79A**, PDB synonym **PT2385** | 21 EPAS1 contact residues, 99 heavy-atom pairs ≤4 Å, minimum 2.650 Å; ligand occupancy 1 | Ligand is not the exact belzutifan graph |

Both ligands have 26 modeled heavy atoms and no ≤4 Å contacts to the heterodimer partner in the deposited models. Full residue-level contacts are in `/app/analysis/structures/structural_contacts.tsv`; summary geometry is in `/app/analysis/structures/structural_summary.json`.

The ligand distinction is chemically substantive, not merely a naming difference. Both PDB components have formula `C17H12F3NO4S`, but:

- 72Q (belzutifan) has InChIKey `LOMMPXLFBTZENJ-ZACQAIPSSA-N` and a 2,3-difluoro stereochemical graph.
- 79A (PT2385) has InChIKey `ONBSHRSJOPSEGS-INIZCTEOSA-N` and a 2,2-difluoro graph.
- Their canonical structures differ, and radius-2 Morgan Tanimoto similarity is **0.629**.

Thus 5TBM is a direct human HIF-2A–ligand structure, but it is not an exact belzutifan–human HIF-2A structure. An RCSB exact-InChIKey search for 72Q and a full-text search for “belzutifan” each return only **7W80**; the 79A search returns **5TBM** and **6E3S**. See `/app/analysis/structures/searches/summary.txt`.

The extrapolation is nevertheless strong. Human and mouse PAS-B are **70/71 identical** over the aligned domain; the sole difference is mouse Leu262 versus human Thr262. All **22/22** residues contacting belzutifan in 7W80 are identical in human HIF-2A, and 21 of those contact residues are shared with the human 5TBM PT2385 pocket. This is independent structural convergence, not a substitute for the missing exact human–belzutifan observation.

**Target-link verdict:** exact belzutifan engagement of HIF-2A is **directly measured in mouse** and **strongly supported for human HIF-2A by pocket conservation plus direct human binding of a distinct related ligand**, but the exact claim “direct physical engagement of human HIF-2A by belzutifan” is **not established** by the permitted records. The missing observation is a human EPAS1–belzutifan co-complex or a direct purified-protein binding assay with the exact compound.

## Reproduction and traceability

Run from `/app`:

```sh
python3 analysis/dump_workbooks.py
python3 analysis/analyze_workbooks.py
python3 analysis/audit_hif2a_ko.py
python3 analysis/fetch_structures.py
python3 analysis/fetch_searches.py
python3 analysis/analyze_structures.py
python3 analysis/make_manifest.py
python3 analysis/make_structure_manifest.py
python3 analysis/validate_results.py
```

Primary outputs are `/app/analysis/selected_results.txt`, `/app/analysis/selected_groups.tsv`, `/app/analysis/selected_contrasts.tsv`, `/app/analysis/hif2a_ko_audit.txt`, `/app/analysis/structures/structural_summary.json`, `/app/analysis/structures/structural_contacts.tsv`, and `/app/analysis/validation.txt`. The validation script reproduces the key structural identities, contact counts, pocket conservation, ligand mismatch, rescue ratios, and T-cell pharmacodynamic effect.
