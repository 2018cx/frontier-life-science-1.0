# HIF-2A dependence and belzutifan engagement in renal cancer

## Verdicts

**Disease → target: qualified functional contribution in 786-O; strict HIF-2A growth dependence is not established for any named ccRCC model by the supplied records.** In 786-O, HIF-2α wild-type add-back partially rescues the normalized signal after THOC2 or ALYREF guide perturbation. The add-back increases the signal 1.79–2.15-fold, but restores only 19.0–21.3% of the gap to the control. A separate guide/add-back experiment shows a larger rescue, but its workbook omits the guide targets, cell model, and assay readout. It therefore cannot establish dependence in a named ccRCC line. These results and their limits are in [workbook_analysis.log](/app/analysis/workbook_analysis.log), [786O_HIF2A_rescue.csv](/app/analysis/786O_HIF2A_rescue.csv), and [Figure6I_HIF2A_addback.csv](/app/analysis/Figure6I_HIF2A_addback.csv).

**Target → drug: direct physical engagement is established for mouse HIF-2α, not directly for human HIF-2α, by the records examined here.** PDB entry **7W80** contains belzutifan (component **72Q**) in the HIF-2α PAS-B pocket, with 24 HIF-2α residues within 4.5 Å and no ARNT residue in that shell. However, the coordinate record explicitly identifies both HIF-2α and ARNT as *Mus musculus*. All 24 pocket residues are identical in human EPAS1, which supports conservation but remains an inference. No human HIF-2α–belzutifan complex or direct human binding assay was found in the allowed records. See [structure_results.json](/app/analysis/structure_results.json), [structure_analysis.log](/app/analysis/structure_analysis.log), and [structure_verification.log](/app/analysis/structure_verification.log).

| Evidence | Method strength | What it establishes | What it does not establish |
|---|---|---|---|
| HIF-2α expression or abundance changes after upstream perturbation | Association / upstream perturbation | HIF-2α is responsive in the tested models | HIF-2A loss-of-function or growth dependence |
| 786-O HIF-2α add-back after THOC2/ALYREF guides | Perturbation with controls and partial rescue | A functional HIF-2α contribution to the deposited normalized signal | Complete dependence, physiological sufficiency, or a direct HIF-2A knockout effect |
| `FIgure 6` guide backgrounds with HIF-2α add-back | Perturbation with rescue, incomplete metadata | HIF-2α add-back alters the signal in four guide backgrounds | That the guides target EPAS1, the model is ccRCC, or the readout is growth |
| Belzutifan-treated transcription/readout panels | Cellular pharmacology | Target-associated response and incomplete HIF-2α knockout controls | Direct physical binding |
| PDB 7W80 | Direct coordinate measurement | Belzutifan binds the deposited mouse HIF-2α pocket | Direct binding to human HIF-2α |
| Human/mouse pocket alignment | Sequence/structural inference | The measured pocket is conserved | A human binding measurement |

Independent convergence is therefore **not** sufficient for either strong claim. For dependence, the missing observation is a controlled HIF-2A loss-of-function growth experiment in a named ccRCC model with validated guides and rescue. For human engagement, the missing observation is a direct human HIF-2α binding measurement or a human co-structure.

## Data and methods

Only observation-level workbook values, PDB coordinates/metadata, and UniProt sequence records were used. No source papers, figure legends, answer databases, or precomputed findings were opened. Workbook A was JCI201639 (`sha256 97d9f90e4c5ff84db624bd33488015aeda95b88afd45776580ae358731333e4b`); workbook B was JCI204613 (`sha256 c70388b8b782c9cf6f53d76a98156c15d906e5c21dba901ac42b8e4d02a4cee9`). These hashes and the source URLs are recorded in [workbook_results.json](/app/analysis/workbook_results.json).

Workbook groups were read directly by sheet and cell with `openpyxl`. For unlabelled triplicates, the analysis reports means, sample SDs, ratios, and descriptive rescue fractions without assuming that the values are independent biological replicates. For the 786-O experiment, the rescue fraction was

`[(mean HIF-2α WT) − (mean EV)] / [(mean EV sgCtrl) − (mean EV guide)]`.

For `FIgure 6`, the corresponding denominator used the sgCtrl GFP mean. Where donor identifiers provided explicit pairing, paired changes and exploratory paired t 95% confidence intervals were calculated. Those intervals are descriptive: the sheets do not identify the readout or provide multiple-testing-adjusted endpoints.

The coordinate analysis used [7W80.cif](/app/data/structure/7W80.cif) (`sha256 8d4f4943bf539639537c1336f778f3883af516f33d7d7112cfc3c22702ba7987`) and Gemmi. Heavy-atom contacts were calculated without added hydrogens; water was excluded. The closest ligand atom for each protein heavy atom within 4.5 Å was retained. Biopython and SciPy independently reproduced all 77 closest protein-atom contacts and all 24 residue assignments; the maximum inter-parser distance discrepancy was 0.0000017 Å. Human EPAS1 **Q99814** and mouse EPAS1 **P97481** sequences came from UniProt. RCSB searches for `belzutifan`, `72Q`, and `HIF-2 belzutifan` each returned only 7W80 on the analysis date; the query responses are preserved under `/app/data/structure/`.

![Evidence summary](/app/analysis/evidence_summary.png)

*Figure 1. Independent reanalysis. (A) Partial HIF-2α rescue in 786-O. (B) HIF-2α add-back in guide backgrounds whose targets and model are not encoded. (C) Closest heavy-atom contacts in the mouse HIF-2α–belzutifan pocket; residue numbers also map to human EPAS1. Points are deposited values, not assumed biological replicates.*

## Disease-to-target evidence

### 786-O: direct HIF-2α gain-of-function evidence, partial rescue

`Figure 1L` explicitly labels 786-O, empty vector (EV), HIF-2α WT, and THOC2/ALYREF guides. The following effects are recomputed from rows 8–12, columns B–G:

| Guide background | EV mean | HIF-2α WT mean | HIF-2α/EV | Control gap restored |
|---|---:|---:|---:|---:|
| sgCtrl | 1.000 | 1.013 | 1.013 | — |
| THOC2 sg1 | 0.157 | 0.337 | 2.149 | 21.3% |
| THOC2 sg2 | 0.200 | 0.370 | 1.850 | 21.3% |
| ALYREF sg1 | 0.187 | 0.350 | 1.875 | 20.1% |
| ALYREF sg2 | 0.193 | 0.347 | 1.793 | 19.0% |

Source: `python /app/analysis/analyze_workbooks.py`, followed by inspection of [workbook_analysis.log](/app/analysis/workbook_analysis.log) and [786O_HIF2A_rescue.csv](/app/analysis/786O_HIF2A_rescue.csv).

The near-unity sgCtrl groups are an important control: HIF-2α WT alone does not substantially alter the signal. In every THOC2/ALYREF guide background, add-back increases the signal, consistent with an on-target functional contribution downstream of these RNA-processing perturbations. Nevertheless, most of the control gap remains. The experiment does not test whether HIF-2α loss itself reduces 786-O growth, does not establish that overexpression is physiological, and does not encode replicate type or assay metadata. It is therefore evidence for **partial functional contribution**, not proof that 786-O growth depends on HIF-2α.

### A larger add-back effect cannot be assigned to a named model

`FIgure 6`, rows 11–12, explicitly compares `SOCS3 + GFP` with `SOCS3 + HIF-2α` in five guide backgrounds. The recomputed effects are:

| Guide background | GFP mean | HIF-2α mean | HIF-2α/GFP | sgCtrl gap restored |
|---|---:|---:|---:|---:|
| sgCtrl | 1.000 | 1.052 | 1.051 | — |
| sg3 | 0.426 | 0.954 | 2.238 | 92.0% |
| sg5 | 0.355 | 0.758 | 2.134 | 62.5% |
| sg8 | 0.344 | 0.773 | 2.247 | 65.3% |
| sg9 | 0.300 | 0.737 | 2.454 | 62.4% |

Source: [workbook_analysis.log](/app/analysis/workbook_analysis.log) and [Figure6I_HIF2A_addback.csv](/app/analysis/Figure6I_HIF2A_addback.csv).

This is a stronger rescue pattern than in 786-O, but the sheet does not identify what sg3, sg5, sg8, or sg9 target. It also omits the cell model and readout. Assigning these guides to EPAS1 or naming a ccRCC line would be a prediction, not a measurement. The experiment is consequently corroborative only at the level of “HIF-2α add-back changes a normalized signal.”

No other named renal model in workbook A has a direct HIF-2α loss-of-function growth test. SOCS3, THOC2, or ALYREF perturbation and downstream HIF-2α expression changes cannot substitute for that experiment. Thus A498, HKC8, UMRC2, XP258, UMRC6, and Caki-1 are **not established as HIF-2α-dependent from these data**; HKC8 should also not be represented as a ccRCC model merely because it appears in the workbook.

## Target-to-drug evidence

### Cellular pharmacology is useful but not direct engagement

Workbook B contains belzutifan and PT2399 measurements in immune-cell contexts, not direct ccRCC growth or binding experiments. In `Fig S2B`, belzutifan strongly reduces several normalized transcripts: under normoxia, NDRG1 is 0.189× control, GLUT1 0.231×, VEGFA 0.379×, and CCND1 0.279×. Under hypoxia, the corresponding ratios are 0.135×, 0.294×, 0.407×, and 0.382×. However, HIF-2α transcript itself rises to 1.847× control in normoxia and 1.446× in hypoxia. Moreover, `Fig S2C` does not reproduce uniform downstream suppression: hypoxic NDRG1 and VEGFA means are 1.020× and 1.023× control, respectively. These discordant observations should be retained; downstream transcription is neither a specific nor a direct binding assay.

The knockout control is also incomplete. Across six labeled patient samples in `Fig S1B`, the mean HIF-2α KO/non-targeting ratio is 0.419, with sample ratios from 0.094 to 0.717. Thus “HIF-2α KO” does not mean complete elimination in most samples, weakening target attribution based solely on that label.

`Fig S7B` does not provide a clear human G323E resistance result. Mean paired belzutifan changes are +0.292 units for G323E baseline (95% CI −1.207 to +1.790) and −0.750 units for WT baseline (95% CI −13.683 to +12.184). Both intervals are wide and include zero; the sheet also lacks species and readout metadata. Separately, `Fig 4G` shows changes in an unlabelled T-cell readout (healthy donors: −7.840 units, 95% CI −10.445 to −5.235; patient cells: −12.260 units, 95% CI −16.098 to −8.422). These are drug effects in the measured immune-cell system, not evidence of ccRCC growth dependence or direct HIF-2α binding. All values and intervals above are in [workbook_analysis.log](/app/analysis/workbook_analysis.log), [drug_transcript_contrasts.csv](/app/analysis/drug_transcript_contrasts.csv), [drug_FigS2C.csv](/app/analysis/drug_FigS2C.csv), and [drug_paired_donor_effects.csv](/app/analysis/drug_paired_donor_effects.csv).

### PDB 7W80 directly measures belzutifan binding to mouse HIF-2α

The structural evidence is much stronger than the cellular evidence, but its species scope is decisive:

| Observation | Interpretation |
|---|---|
| X-ray diffraction at 2.754 Å; R-work 0.2164 and R-free 0.2737 | Experimental coordinate model, with moderate resolution and a relatively high R-free |
| Ligand 72Q is explicitly synonymized as belzutifan; formula C17H12F3NO4S; 26 heavy atoms | The modeled ligand is belzutifan, not PT2399 |
| Ligand occupancy 1.0 and no alternate conformer; mean B-factor 59.51 Å² versus 61.10 Å² for pocket residues | A fully occupied ligand with local displacement parameters comparable to its pocket |
| 24 HIF-2α residues and zero ARNT residues within 4.5 Å | Belzutifan occupies the HIF-2α PAS-B pocket rather than an ARNT interface |
| HIF-2α His293 ND1 to ligand O1: 2.931 Å | A close polar contact consistent with ligand recognition; protonation is not measured |
| HIF-2α Gly323 CA to ligand O2: 3.505 Å | Gly323 is part of the measured pocket |
| Source is *Mus musculus*, taxonomy 10090; EPAS1 reference P97481 (EPAS1_MOUSE) | This is a mouse HIF-2α measurement, despite the title saying “HIF-2” |
| Human Q99814 and mouse P97481 are identical at all 24 contact residues | Strong pocket conservation; applicable to human only by inference |

Source: `python /app/analysis/analyze_structure.py`, [structure_analysis.log](/app/analysis/structure_analysis.log), [7W80_pocket_residues.csv](/app/analysis/7W80_pocket_residues.csv), and the independent check in [structure_verification.log](/app/analysis/structure_verification.log).

Accordingly, the strongest defensible statement is: **belzutifan directly engages mouse HIF-2α in a well-defined PAS-B pocket, and that pocket is completely conserved at the 24 measured contact residues in human HIF-2α.** The next statement—direct engagement of human HIF-2α—would require a human EPAS1 co-structure, a quantitative binding assay using human HIF-2α, or an equivalent direct human target-engagement measurement with appropriate mutant and negative controls. Conservation and downstream pharmacology do not turn that inference into a measurement.

## Reproducibility

Run from `/app`:

```sh
python /app/analysis/analyze_workbooks.py > /app/analysis/workbook_analysis.log
python /app/analysis/analyze_structure.py > /app/analysis/structure_analysis.log
python /app/analysis/verify_structure.py
python /app/analysis/make_figures.py
```

The complete cell-by-cell workbook inventory is [workbook_dump.txt](/app/analysis/workbook_dump.txt). Analysis scripts and all intermediate tables are under `/app/analysis/`; downloaded workbooks and coordinate/sequence records are under `/app/data/`.
