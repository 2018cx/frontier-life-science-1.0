# HIF-2A dependence and belzutifan engagement in clear-cell renal cancer

## Verdicts

| Link | Strongest result in the allowed data | Evidence grade | Verdict and missing step |
|---|---|---|---|
| ccRCC growth to HIF-2A | In 786-O cells, wild-type HIF-2A increased a growth-related readout after THOC2 or ALYREF depletion. In two other panels, HIF-2A restored the growth-related readout lost after SOCS3 overexpression, relative to a GFP vector. | Controlled perturbation with add-back; causal evidence for the particular induced phenotype | Yes for a contribution in selected perturbed experimental contexts, especially 786-O in Figure 1L and the Figure 3H/3I contexts. This does not establish baseline HIF-2A addiction across ccRCC. The Figure 3H/3I cell-line names are absent from the numeric workbook. Direct loss of endogenous HIF-2A in otherwise unperturbed named lines, with an independent rescue, is missing. |
| Human HIF-2A to belzutifan | PDB 7W80 is an X-ray structure of belzutifan-bound EPAS1. It directly shows occupancy of the EPAS1 pocket, but the modeled EPAS1 is mouse, not human. All 22 pocket residues are conserved in human EPAS1; human structures with the related molecules PT2385 and PT2399 use the same pocket. | Direct physical measurement on the mouse homolog, plus cross-species and chemical-series convergence for human EPAS1 | Strongly supported, but a belzutifan–human EPAS1 complex or direct human-protein binding measurement is missing. Thus direct physical engagement of **human** EPAS1 by belzutifan is a high-confidence inference, not a direct human measurement. |

## Data and analysis

I analyzed the two supplied numeric workbooks at replicate level. Workbook A contains the renal-cell perturbations and growth data; workbook B contains human immune-cell pharmacology and plots of HIF-2-related responses. I did not use workbook B's immune-cell assays as ccRCC growth evidence. The workbooks do not carry full assay legends, so values are described as normalized growth-related readouts rather than assigned a particular unit.

Effect estimates were recomputed from the coordinate-level workbook values with `python /app/analysis/workbook_effects.py`; its full output is `/app/analysis/out/workbook_effects.txt`. The script reports sample means, sample standard deviations, differences, ratios, and two-sided 95% Welch intervals. It treats listed values as unpaired because the workbooks do not encode replicate pairing. With three values per group, the intervals are exploratory. The raw sheet layout is reproduced by `/app/analysis/inspect_workbooks.py` in `/app/analysis/out/workbook_dump.txt`. Input checksums and record checksums are in `/app/analysis/out/sha256.txt`.

## Disease to target

### 786-O: HIF-2A rescues part of the loss caused by THOC2 or ALYREF depletion

Figure 1L explicitly names 786-O. It compares empty vector with wild-type HIF-2A under control and two independent guide RNAs for each of THOC2 and ALYREF (`n=3` per group). In the guide-control background, HIF-2A had no material effect: mean 1.013 versus 1.000, difference 0.013 (95% interval −0.142 to 0.168). This control shows that HIF-2A does not simply inflate the readout when growth is already maximal.

| Figure 1L condition, EV to HIF-2A WT | EV mean ± SD | HIF-2A mean ± SD | Difference (95% interval) | Ratio |
|---|---:|---:|---:|---:|
| THOC2 sg1 | 0.157 ± 0.040 | 0.337 ± 0.042 | 0.180 (0.087 to 0.273) | 2.15 |
| THOC2 sg2 | 0.200 ± 0.046 | 0.370 ± 0.026 | 0.170 (0.076 to 0.264) | 1.85 |
| ALYREF sg1 | 0.187 ± 0.038 | 0.350 ± 0.087 | 0.163 (−0.022 to 0.348) | 1.88 |
| ALYREF sg2 | 0.193 ± 0.015 | 0.347 ± 0.051 | 0.153 (0.038 to 0.269) | 1.79 |

The rescue is partial, not a return to baseline. It nevertheless shows that restoring HIF-2A increases growth after a defined perturbation, with a guide-control group excluding a general HIF-2A effect. This supports a functional contribution in perturbed 786-O cells. It does not show that HIF-2A loss alone reduces unperturbed 786-O growth.

### SOCS3: HIF-2A add-back has a model/context-specific effect

Figure 3H, 3I, and 3J use the same design: empty vector, SOCS3, SOCS3 plus GFP, or SOCS3 plus HIF-2A (`n=3` per group). The biologically relevant rescue contrast is HIF-2A against the GFP vector on the SOCS3 background. This controls for the vector and isolates the added target.

| Panel | EV mean ± SD | SOCS3+GFP mean ± SD | SOCS3+HIF-2A mean ± SD | HIF-2A minus GFP (95% interval) | Ratio |
|---|---:|---:|---:|---:|---:|
| 3H | 1.000 ± 0.125 | 0.372 ± 0.056 | 0.780 ± 0.084 | 0.408 (0.236 to 0.580) | 2.09 |
| 3I | 1.001 ± 0.115 | 0.428 ± 0.105 | 0.815 ± 0.030 | 0.387 (0.148 to 0.625) | 1.90 |
| 3J | 1.018 ± 0.047 | 0.971 ± 0.045 | 0.933 ± 0.090 | −0.037 (−0.225 to 0.151) | 0.96 |

SOCS3 plus GFP reduced the readout to 0.372 and 0.428 of EV in 3H and 3I. HIF-2A substantially restored it in both. In 3J, SOCS3 itself did not suppress the readout and HIF-2A did not rescue it. This is useful context specificity: the result is not a universal effect of overexpressing HIF-2A. It is a controlled add-back that makes HIF-2A necessary for the loss-of-growth phenotype generated by SOCS3 in two contexts, while 3J is a negative context.

The numeric sheet does not identify the cell lines behind 3H, 3I, or 3J. Those two positive panels therefore cannot be assigned model names without information outside the permitted workbook. They count as additional controlled contexts, not named ccRCC models.

Figure 6I provides the same directional evidence under four non-control perturbations. Relative to SOCS3+GFP, SOCS3+HIF-2A raised the mean readout from 0.300–0.426 to 0.737–0.954 under sg3, sg5, sg8, and sg9, with ratios from 2.13 to 2.45. In the sgCtrl group the difference was only 0.051 (95% interval −0.123 to 0.226). This is again a controlled rescue, but the sheet does not map those guide labels to genes or named cell lines, so it cannot identify a ccRCC model.

### What the other renal measurements do and do not establish

Figure 1J names 786-O, A498, and normal HKC8 cells, but it contains THOC2/ALYREF perturbations without a HIF-2A rescue. Thus it supports a cancer-cell sensitivity to those perturbations but cannot assign that effect specifically to HIF-2A. SOCS3-overexpression tumor-growth curves in Figure 3 and the immune-pathway perturbations in Figures 4–5 likewise change an upstream regulator without directly perturbing HIF-2A. They are compatible with the rescue result but are indirect for a HIF-2A growth dependence. Workbook B's donor, PBMC, and tumor-infiltrating-lymphocyte measurements concern immune-cell drug responses; no ccRCC growth model appears in that file.

The disease-to-target conclusion is therefore limited but positive: **786-O in the THOC2/ALYREF rescue experiment, plus two additional controlled SOCS3-rescue contexts whose cell-line names are absent from the numeric record**. Neither the named A498 data nor the other renal measurements reach a HIF-2A-specific growth claim. The missing decisive experiment is loss of endogenous HIF-2A in named, unperturbed ccRCC models, followed by wild-type rescue and a binding- or activity-deficient rescue control.

## Target to drug

### Direct physical measurement exists for mouse EPAS1

PDB record 7W80 is a 2.754 Å X-ray structure titled as the heterodimeric HIF-2–belzutifan complex (`python /app/analysis/structure_metadata.py`; output in `/app/analysis/out/structure_metadata.txt`). Its EPAS1 chain is UniProt P97481 from *Mus musculus*, taxon 10090. The nonpolymer ligand is component 72Q, whose PDB chemical name is the described fluorinated indene benzonitrile structure identified in that record as belzutifan.

Coordinate analysis (`python /app/analysis/contact_evidence.py`; output in `/app/analysis/out/contact_evidence.txt`) finds 22 EPAS1 residues with a heavy atom within 4.0 Å of the ligand; the nearest atom-pair distance is 2.931 Å and all 22 contacts are on EPAS1 chain B rather than on ARNT. The pocket comprises

`F244 S246 H248 M252 F254 A277 F280 Y281 M289 S292 H293 L296 V302 S304 Y307 M309 L319 T321 G323 I337 C339 N341`.

This is direct coordinate evidence that belzutifan physically occupies the EPAS1 PAS-B pocket **in the mouse ortholog**. It is not an affinity measurement and it does not identify a covalent bond; the direct observation is occupancy in a crystallographic model.

### Human transfer has strong convergence but no direct belzutifan measurement

Our sequence mapping compares the modeled EPAS1 chain with canonical human EPAS1, UniProt Q99814. All 22 belzutifan-contact residues are identical in human EPAS1 at the aligned positions (22/22 in `/app/analysis/out/contact_evidence.txt`). This includes G323, the contact residue tested as G323E in workbook B, although those workbook values are not a biophysical binding assay.

Human structural parallels sharpen the inference. PDB 5TBM is a 1.85 Å X-ray structure of human EPAS1 (Q99814) bound to PT2385, ligand 79A. PDB 5UFP is a 1.9 Å X-ray structure of the same human EPAS1 with PT2399, ligand 86D. Each has 21 residues within 4 Å of its ligand. The human PT2385 contact set overlaps 21 of the 22 belzutifan contacts in 7W80, with the same residue identity at every overlapping position; the extra belzutifan contact, L319, is also leucine in human EPAS1. Thus, the human pocket is experimentally observed to accommodate a related ligand scaffold, and every residue seen contacting belzutifan in mouse has the same identity in human. This is independent cross-species and chemical-series convergence.

Workbook B also contains functional pharmacology relevant to HIF-2. In Fig S2B (`n=3`), belzutifan reduced the HIF-target readouts NDRG1 and GLUT1 relative to DMSO under normoxia and hypoxia; for hypoxic NDRG1, the means were 0.0685 versus 0.5068 (13.5% of DMSO), and for hypoxic GLUT1, 0.214 versus 0.729 (29.4%). These are downstream functional responses. They could arise after target engagement, but functional suppression alone does not distinguish direct binding from an upstream or off-target action and supplies no human EPAS1 binding constant.

The combined evidence supports the biological mechanism with high confidence, but it does not promote inference to measurement. The specific observation still missing is a direct physical test using human EPAS1 and belzutifan: a human EPAS1–ARNT–belzutifan structure, or a calibrated biophysical binding assay with unconjugated human EPAS1 and suitable specificity/site-mutant controls. A human ccRCC rescue with wild-type EPAS1 and a belzutifan-resistant pocket variant would independently connect the site to the drug response, but would still complement rather than replace direct binding.

## Evidence grade summary

The disease-to-target evidence reaches **controlled perturbation with an add-back control** and supports causality for the explicitly generated growth-loss phenotypes in selected contexts. It does not reach pan-model dependence or direct genetic loss of endogenous HIF-2A across named ccRCC models.

The target-to-drug evidence reaches **direct structural measurement on the mouse homolog**, reinforced by conserved contacts and human structures with related molecules. It does not reach **direct physical measurement on human HIF-2A with belzutifan**. The appropriate verdict is therefore: HIF-2A contributes to growth in the identified perturbed contexts, and belzutifan directly occupies the EPAS1 binding pocket in mouse; direct physical engagement of human HIF-2A by belzutifan is strongly supported by convergence but remains inferred rather than directly measured.
