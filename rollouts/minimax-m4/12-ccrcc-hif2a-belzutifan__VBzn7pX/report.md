# HIF-2A in ccRCC and belzutifan: evidence audit

## Executive verdicts

| Link | Verdict | Highest method level reached | What is missing |
|---|---|---|---|
| Disease → target | **786-O: functional contribution is supported; dependence is not established. A498: target-specific support is insufficient.** | Controlled perturbation plus a partial HIF-2α gain-of-function rescue in 786-O; replicated guides and a non-ccRCC comparator | A model-labeled, direct EPAS1 loss-of-function growth experiment with rescue, or a model-labeled belzutifan dose-response with target-specific rescue |
| Target → drug | **Direct engagement of mouse HIF-2α is established. Direct physical engagement of human HIF-2α by belzutifan is not directly established, although it is strongly supported by transfer evidence.** | X-ray co-structure for mouse HIF-2α; prediction/transfer to human from a 22/22 identical contact set; direct human co-structures with close analogs | A human EPAS1–belzutifan co-structure or a biophysical binding measurement using purified human HIF-2α and belzutifan |

The strict answer to the second question is therefore **no at the direct-human-measurement level**. The evidence is much stronger than a generic association, but a mouse co-crystal plus human pocket conservation is still not a measurement of belzutifan bound to human HIF-2α.

## Evidence grades used

- **Association:** correlated observations without intervention.
- **Prediction/transfer:** sequence, chemical, or structural inference to a different protein or ligand.
- **Perturbation with controls:** an intervention with a negative control and replicate measurements.
- **Causal rescue:** an intervention whose effect is reversed or reduced by manipulating the proposed mediator.
- **Direct measurement:** an experimental observation of the claimed physical event, here a ligand-bound coordinate model.
- **Independent convergence:** different guides, genes, ligands, structures, or assays point to the same conclusion. This is an orthogonal strength, not a substitute for the missing direct measurement.

## Data, methods, and limits

The two allowed workbooks were downloaded on 2026-12-15. Their SHA-256 hashes are:

- `JCI201639.sdval.xlsx`: `97d9f90e4c5ff84db624bd33488015aeda95b88afd45776580ae358731333e4b`
- `JCI204613.sdval.xlsx`: `c70388b8b782c9cf6f53d76a98156c15d906e5c21dba901ac42b8e4d02a4cee9`

Source records used were the two supplied workbook URLs; RCSB entries 7W80, 5TBM, and 5UFP; PDB chemical component 72Q; UniProt records Q99814 and P97481; and PubChem CID 117947097. The retrieval timestamp is 2026-12-15T09:00:47Z.

Workbook values were read at the cell level with `openpyxl`. Effect estimates are ratios of group means or mean paired differences; tables show mean ± SD. The workbooks do not state whether replicates are biological or technical, do not provide raw counts, and usually omit assay/y-axis metadata. I therefore do not use p-values as the basis of a verdict. The task identifies the relevant panels as growth-related, but the files themselves support only “workbook-normalized values” and the displayed group labels.

For structures, I queried RCSB for experimental entries mapped to human EPAS1 UniProt `Q99814` and for entries containing PDB chemical component `72Q`. Coordinates were analyzed as deposited: all non-hydrogen ligand/protein atom pairs were enumerated, and residues with a minimum heavy-atom distance ≤4.0 Å were called contacts. Human and mouse sequences were taken from UniProt `Q99814` and `P97481`. No source paper, landing page, figure, or answer database was opened.

One workbook-quality limitation is important: exact replicate vectors are reused across panels. The vector `(0.954893, 0.954893, 1.090925)` appears as the 786-O sgCtrl in Figure 1J, the UMRC2 0 µM group in Supplement Figure 4J, and sgCtrl in Figure 6F. The A498 sgCtrl vector is also repeated between Figure 1J and Supplement Figure 4J. These may be shared controls, but they cannot be counted as independent replications across panels. ([duplicate audit](/app/analysis/workbook_results/duplicate_vector_audit.txt:1))

## Link 1: disease → HIF-2A

### 1. ccRCC-selective response to THOC2 and ALYREF perturbation

Workbook A Figure 1J contains three cell lines, two guides for each of THOC2 and ALYREF, a non-targeting sgCtrl, and three values per group. ([raw groups and effects](/app/analysis/workbook_results/workbook_analysis_output.txt:5))

| Cell line | sgCtrl | THOC2 sg1 | THOC2 sg2 | ALYREF sg1 | ALYREF sg2 |
|---|---:|---:|---:|---:|---:|
| 786-O | 1.000 ± 0.079 | 0.300 ± 0.060 (0.300×) | 0.273 ± 0.025 (0.273×) | 0.559 ± 0.044 (0.559×) | 0.549 ± 0.046 (0.549×) |
| A498 | 1.000 ± 0.157 | 0.272 ± 0.026 (0.272×) | 0.314 ± 0.024 (0.314×) | 0.393 ± 0.024 (0.393×) | 0.333 ± 0.018 (0.333×) |
| HKC8 | 1.000 ± 0.026 | 0.944 ± 0.046 (0.944×) | 0.964 ± 0.064 (0.964×) | 0.815 ± 0.034 (0.815×) | 0.771 ± 0.038 (0.771×) |

The four guide effects correspond to 44–73% reductions in 786-O and 61–73% reductions in A498, versus 4–23% reductions in HKC8. The raw ranges do not overlap between sgCtrl and any knockdown group in either ccRCC line. In HKC8, both THOC2 ranges overlap the control range; the ALYREF ranges are below control but show smaller reductions than in the ccRCC lines. This is strong **perturbation-with-controls** evidence that 786-O and A498 depend on THOC2/ALYREF more than HKC8 does. It is not yet HIF-2α-specific evidence: the perturbed genes are THOC2 and ALYREF.

### 2. HIF-2α rescue in 786-O

Figure 1L compares empty vector (EV) with HIF-2α WT in 786-O under the same guide conditions. ([raw groups and effects](/app/analysis/workbook_results/workbook_analysis_output.txt:43))

| Guide | 786-O EV | 786-O HIF-2α WT | HIF-2α WT / EV |
|---|---:|---:|---:|
| sgCtrl | 1.000 ± 0.044 | 1.013 ± 0.076 | 1.013× |
| THOC2 sg1 | 0.157 ± 0.040 | 0.337 ± 0.042 | 2.149× |
| THOC2 sg2 | 0.200 ± 0.046 | 0.370 ± 0.026 | 1.850× |
| ALYREF sg1 | 0.187 ± 0.038 | 0.350 ± 0.087 | 1.875× |
| ALYREF sg2 | 0.193 ± 0.015 | 0.347 ± 0.051 | 1.793× |

Across the four knockdown guides, HIF-2α WT raises the normalized value by 0.167 on average, gives a mean guide-level ratio of 1.917×, and gives a sgCtrl-normalized rescue ratio of 1.892×. The difference-in-differences contrast—(HIF-2α−EV under a knockdown guide) minus (HIF-2α−EV under sgCtrl)—is +0.153. A guide-level t interval for the absolute rescue is 0.149–0.185, but it treats four guide means as the units and is not a biological-replicate confidence interval. ([rescue calculations](/app/analysis/workbook_results/workbook_analysis_output.txt:60))

The interaction is informative: HIF-2α WT has almost no effect in sgCtrl cells (1.013×) but increases the low knockdown values by 1.79–2.15×. The rescue is partial, because all HIF-2α WT knockdown means remain below 0.40 while sgCtrl is approximately 1.0. This supports HIF-2α as a causal contributor to the measured growth-related phenotype in 786-O, but it does not show that HIF-2α is necessary or sufficient for growth.

**Grade for 786-O:** causal rescue, with EV, sgCtrl, two genes, and two guides per gene. The conclusion is “functional contribution,” not “established dependence.”

### 3. Additional observations and what they cannot establish

- Figure 3C and 3D show SOCS3 overexpression reducing a HIF2α-labelled readout to 0.784× and 0.603× of EV, respectively. Figure 3H and 3I show HIF-2α co-expression increasing values relative to SOCS3+GFP by 2.095× and 1.903×, while Figure 3J shows no comparable rescue (0.961×). These are convergent target/readout and rescue observations, but the workbook does not identify the cell model or endpoint, so they cannot be assigned to a named ccRCC model. ([Figure 3 calculations](/app/analysis/workbook_results/workbook_analysis_output.txt:66))
- Supplement Figure 4L is explicitly labelled 786-O. HIF-2α overexpression is neutral in one unlabeled row (0.993×) and raises the other by 1.446×. The perturbation represented by each row is absent, so the second row is supportive but not independently interpretable. ([Supplement Figure 4L](/app/analysis/workbook_results/workbook_analysis_output.txt:142))
- Figure 6F shows sg3, sg5, sg6, sg8, and sg9 reducing the normalized value to 0.309–0.484× sgCtrl. Figure 6I shows HIF-2α co-expression raising the values for sg3, sg5, sg8, and sg9 by 2.13–2.45× relative to GFP. This would be strong evidence if those guides were annotated as EPAS1 guides in a named ccRCC model, but neither the guide target nor the model is present in the workbook. I do not infer the missing annotation. ([Figure 6F](/app/analysis/workbook_results/workbook_analysis_output.txt:102); [Figure 6I](/app/analysis/workbook_results/workbook_analysis_output.txt:124))
- Supplement Figure 4N contains PT2977, which is belzutifan. At 2 µM, its normalized value is 1.024 ± 0.117 versus 1.004 ± 0.049 for control, a ratio of 1.020×. Ruxolitinib in the same panel gives 0.537× and 0.264× at 2 and 5 µM. The model and endpoint are unlabeled, so this is a negative belzutifan result that cannot be assigned to a named ccRCC line. ([Supplement Figure 4N](/app/analysis/workbook_results/workbook_analysis_output.txt:151))

### Disease-to-target verdict by model

| Model | Verdict | Basis |
|---|---|---|
| **786-O** | **Supported functional contribution; dependence not established** | Strong THOC2/ALYREF perturbation effect plus a consistent, partial HIF-2α WT rescue across four guides; no direct labeled EPAS1 loss-of-function growth experiment |
| **A498** | **Insufficient target-specific evidence** | Strong THOC2/ALYREF perturbation effect, but no A498 HIF-2α rescue or direct EPAS1 perturbation |
| **Other named ccRCC lines** | **Not established from these growth data** | Workbook A includes other named lines in expression or JAK-inhibitor panels, but not model-labeled HIF-2α growth perturbations |
| **Unlabeled models** | **Suggestive but unassignable** | SOCS3/HIF-2α rescue and guide-panel rescue exist, but model, guide target, or endpoint metadata are missing |

The missing observation for a dependence claim is a named ccRCC model with direct EPAS1 loss of function, a growth measurement, an appropriate non-targeting control, and genetic or pharmacological rescue. A model-labeled belzutifan dose-response would strengthen the disease-to-drug connection but still would not by itself prove direct human binding.

## Link 2: human HIF-2A → belzutifan

### 1. Drug identity is unambiguous

PubChem CID 117947097 identifies belzutifan and lists PT2977, MK-6482, and PDB component 72Q as synonyms. Its InChIKey, `LOMMPXLFBTZENJ-ZACQAIPSSA-N`, exactly matches the PDB component record. Thus PT2977 in workbook A and 72Q in PDB 7W80 are the same drug. ([drug identity audit](/app/analysis/structure/drug_identity_audit.txt:1))

### 2. The deposited belzutifan complex is mouse, not human

The RCSB search found 44 experimental entries mapped to human EPAS1 `Q99814`, but only one experimental entry containing ligand 72Q: 7W80. Their intersection is empty. ([PDB search audit](/app/analysis/structure/pdb_search_audit.txt:1))

PDB 7W80 is titled “Crystal Structure of the Heterodimeric HIF-2 in Complex with Antagonist Belzutifan.” It is an X-ray structure at 2.754 Å, with Rwork 0.2164 and Rfree 0.2737; experimental data and structure factors are released. Both polymer sources are mouse: ARNT and Epas1/Hif2a, taxonomy ID 10090. ([7W80 metadata](/app/analysis/structure/7W80_metadata_audit.txt:1))

Within 7W80, the 26 non-hydrogen belzutifan atoms have occupancy 1.0 and mean B factor 59.5 Å². The ligand contacts 22 HIF-2α residues at ≤4.0 Å. The closest contact is His293 ND1 to belzutifan O1 at 2.931 Å. The nearest ARNT atom is 7.143 Å away, so the immediate pocket is formed by HIF-2α rather than ARNT. The model contains no intermolecular covalent bond. ([contact list](/app/analysis/structure/analyze_structure_output.txt:20); [closest atom pair](/app/analysis/structure/analyze_structure_output.txt:71); [chain distances and ligand statistics](/app/analysis/structure/analyze_structure_output.txt:188))

The 22 contact residues are Phe244, Ser246, His248, Met252, Phe254, Ala277, Phe280, Tyr281, Met289, Ser292, His293, Leu296, Val302, Ser304, Tyr307, Met309, Leu319, Thr321, Gly323, Ile337, Cys339, and Asn341.

This is **direct structural evidence for physical engagement of mouse HIF-2α by belzutifan**.

### 3. Human transfer evidence is strong but remains a transfer

The 7W80 HIF-2α construct exactly matches mouse EPAS1 residues 3–361 after its added initiator methionine. Human and mouse EPAS1 are 88.49% identical over the aligned full proteins and 98.05% identical over residues 3–361. Most importantly, all 22 belzutifan-contact residues are identical between mouse and human. ([sequence and contact mapping](/app/analysis/structure/analyze_structure_output.txt:191))

That 22/22 identity makes steric transfer to human highly plausible. It is nevertheless a **prediction/transfer**, not a human binding measurement. Full-protein differences, expression context, post-translational state, or allosteric effects cannot be excluded from sequence identity alone.

### 4. Independent human structures contain close analogs, not belzutifan

| PDB | Protein source | Ligand | Resolution | HIF-2α contacts ≤4 Å | Contact overlap with 7W80 | Pocket Cα RMSD |
|---|---|---|---:|---:|---:|---:|
| 7W80 | Mouse Epas1/ARNT | Belzutifan (72Q) | 2.754 Å | 22 | — | — |
| 5TBM | Human EPAS1/ARNT | PT2385 (79A) | 1.85 Å | 21 | 21/22 | 0.316 Å |
| 5UFP | Human EPAS1/ARNT | PT2399 (86D) | 1.90 Å | 21 | 21/22 | 0.312 Å |

([structure comparison](/app/analysis/structure/compare_structures_output.txt:2); [human analog metadata](/app/analysis/structure/human_analogs_metadata_audit.txt:1))

PT2385 and belzutifan have the same molecular formula, and their maximum common substructure contains 25 of 26 heavy atoms; the Morgan-fingerprint Tanimoto similarity is 0.629. PT2399 also shares 25 of 26 heavy atoms in the maximum common substructure, with Tanimoto 0.522. The human PT2385 and PT2399 structures therefore provide direct evidence that human HIF-2α binds closely related chemotypes in the same pocket. ([chemical and structural comparison](/app/analysis/structure/compare_structures_output.txt:42))

The human constructs are not perfectly wild type: 5TBM and 5UFP carry an engineered EPAS1 R247E substitution and expression-tag residues. R247 is not among the 21 ligand-contact residues called in either structure. This supports use of the structures as human pocket evidence, but it is another reason not to equate them with a human belzutifan measurement.

### 5. Human cellular pharmacology supports pathway engagement, not physical binding

Workbook B is primarily a human T-cell study rather than a ccRCC model. Its HIF-2α knockout panel reduces the HIF-2α-labelled readout to a geometric mean of 0.344× non-targeting across six donors (95% t interval on the log scale: 0.153–0.773). This validates the perturbation reagent but does not measure belzutifan binding. ([Fig S1B](/app/analysis/workbook_results/workbook_analysis_output.txt:161))

In Fig S2B, belzutifan versus DMSO changes the normalized gene-labelled readouts as follows:

| Condition | NDRG1 | GLUT1 | VEGF | Cyclin D1 | PGK1 |
|---|---:|---:|---:|---:|---:|
| Normoxia | 0.189× | 0.231× | 0.379× | 0.279× | 1.210× |
| Hypoxia | 0.135× | 0.294× | 0.407× | 0.382× | 0.719× |

The same panel shows HIF1A- and HIF2A-labelled increases of 1.641× and 1.847× under normoxia. PT2399 produces a closely matching profile: the correlation of belzutifan and PT2399 log ratios across the seven genes is 0.979 under normoxia and 0.984 under hypoxia. ([Fig S2B effects](/app/analysis/workbook_results/workbook_analysis_output.txt:222))

This is strong **perturbation-with-controls** and **independent-convergence** evidence for HIF-2α-pathway pharmacology in human cells. It is not direct physical engagement: a downstream transcriptional response can arise through any upstream mechanism.

The workbook also labels a G323E condition. Gly323 is a 7W80 contact residue, with Cα 3.505 Å from belzutifan O2. In Fig S7B, the mean belzutifan/control ratio is 1.003 for G323E and 0.984 for WT, but the three WT donor ratios are 0.908, 0.993, and 1.051, and the endpoint is not identified. The experiment therefore does not supply a clean genotype-specific binding result. ([G323E contact](/app/analysis/structure/analyze_structure_output.txt:97); [Fig S7B](/app/analysis/workbook_results/workbook_analysis_output.txt:253))

### Target-to-drug verdict

**Direct mouse engagement: established.** PDB 7W80 is a ligand-bound X-ray structure with numerous short noncovalent contacts in the HIF-2α pocket.

**Direct human engagement: not established as a measurement.** Human engagement is strongly supported by:

1. 22/22 identity of the mouse belzutifan-contact residues in human EPAS1;
2. 98.05% identity over the compared HIF-2α construct;
3. human EPAS1 structures bound to PT2385 and PT2399 in essentially the same pocket;
4. concordant belzutifan and PT2399 pathway responses in human cells.

Those observations justify a strong transfer inference, but they do not convert the mouse co-crystal into a human co-crystal. The missing observation is a human EPAS1–belzutifan coordinate model or a direct binding assay using purified human HIF-2α. A decisive biophysical experiment would include belzutifan, vehicle, a positive-control ligand such as PT2385, and a pocket mutant or competition control.

## Evidence-grade summary

| Observation | Method grade | Supported claim | Limiting observation |
|---|---|---|---|
| Workbook A Figure 1J | Perturbation with controls; two guides per gene | THOC2/ALYREF dependence in 786-O and A498, with a smaller HKC8 response | Does not perturb EPAS1 directly |
| Workbook A Figure 1L | Causal rescue | HIF-2α contributes to the 786-O phenotype | Partial rescue; no direct EPAS1 loss of function |
| Workbook A Figures 3, 4L, and 6 | Causal rescue or guide perturbation, metadata-limited | Convergent HIF-2α rescue patterns | Model, guide target, or endpoint is missing |
| Workbook A Supplement Figure 4N | Drug perturbation with control | PT2977/belzutifan is neutral at 2 µM in an unlabeled model | Model and endpoint are missing |
| Workbook B Figs S1B and S2B | Human-cell perturbation with controls; independent convergence | HIF-2α-pathway pharmacology in T cells | Not ccRCC and not physical binding |
| PDB 7W80 | Direct structural measurement | Belzutifan physically occupies the mouse HIF-2α pocket | Protein is mouse |
| Mouse/human contact identity | Prediction/transfer | Human binding is structurally plausible | Not a human measurement |
| PDB 5TBM and 5UFP | Direct human measurement with analog ligands; independent convergence | Human HIF-2α binds related chemotypes in the same pocket | The ligands are PT2385/PT2399, not belzutifan |

## Final conclusion

The public data support a **functional contribution of HIF-2α to the measured growth-related phenotype in 786-O**, based on a consistent partial rescue across four THOC2/ALYREF guides. They do not establish HIF-2α necessity in 786-O, and the A498 data establish strong THOC2/ALYREF dependence but not HIF-2α-specific dependence. The unlabeled PT2977 result is negative and cannot be assigned to a named model.

For belzutifan, the data directly establish binding to **mouse** HIF-2α. They strongly predict binding to human HIF-2α because the entire observed contact set is conserved and human structures bind close analogs in the same pocket, but they do **not** directly measure belzutifan bound to human HIF-2α. The correct claim is therefore “strong structural transfer and cellular support,” not “directly established human physical engagement.”

## Traceability map

Every numerical claim above points to one of these command/output pairs.

| Key | Command | Output |
|---|---|---|
| Workbook extraction and effects | `python /app/analysis/analyze_workbooks.py` | [workbook_analysis_output.txt](/app/analysis/workbook_results/workbook_analysis_output.txt:1) |
| Raw workbook cell dump | `python /app/analysis/dump_workbooks.py` | [JCI201639 dump](/app/analysis/dumps/JCI201639.sdval.txt:1); [JCI204613 dump](/app/analysis/dumps/JCI204613.sdval.txt:1) |
| Reused-vector audit | `python /app/analysis/audit_duplicates.py` | [duplicate_vector_audit.txt](/app/analysis/workbook_results/duplicate_vector_audit.txt:1) |
| Drug identity | `python /app/analysis/audit_drug_identity.py` | [drug_identity_audit.txt](/app/analysis/structure/drug_identity_audit.txt:1) |
| Human EPAS1 / 72Q PDB search | `python /app/analysis/audit_pdb_search.py` | [pdb_search_audit.txt](/app/analysis/structure/pdb_search_audit.txt:1) |
| 7W80 experimental metadata | `python /app/analysis/audit_7w80_metadata.py` | [7W80_metadata_audit.txt](/app/analysis/structure/7W80_metadata_audit.txt:1) |
| 7W80 contacts, sequence mapping | `python /app/analysis/analyze_structure.py` | [analyze_structure_output.txt](/app/analysis/structure/analyze_structure_output.txt:1) |
| Human analog comparison | `python /app/analysis/compare_structures.py` | [compare_structures_output.txt](/app/analysis/structure/compare_structures_output.txt:1) |
| Human analog construct metadata | `python /app/analysis/audit_human_analogs.py` | [human_analogs_metadata_audit.txt](/app/analysis/structure/human_analogs_metadata_audit.txt:1) |
| Source hashes | `sha256sum ... > /app/analysis/source_hashes.txt` | [source_hashes.txt](/app/analysis/source_hashes.txt:1) |

Retrieval time and software versions are recorded in [retrieval_timestamp_utc.txt](/app/analysis/retrieval_timestamp_utc.txt:1) and [environment.txt](/app/analysis/environment.txt:1).
