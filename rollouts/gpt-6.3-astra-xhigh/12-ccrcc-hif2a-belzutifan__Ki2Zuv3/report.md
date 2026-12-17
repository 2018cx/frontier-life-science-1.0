# How far do the measurements connect ccRCC, HIF-2α and belzutifan?

**786-O has the strongest functional evidence.** Adding wild-type HIF-2α partly restores a depressed readout under four upstream guide conditions, with little effect in the guide control. It restores **19% of the average deficit** after control adjustment. This is a controlled rescue, consistent with a contribution to growth **if the readout measures growth**. The workbook never names that endpoint. It does not demonstrate that unperturbed 786-O requires endogenous EPAS1. A498 is a candidate from indirect responses; no other named model has a comparable HIF-2α rescue. Strictly, no model here has both an identified growth endpoint and a demonstrated requirement for EPAS1.

**Direct engagement of human HIF-2α by belzutifan is strongly predicted, but not established by these records.** The exact drug is resolved against **mouse** HIF-2α. Human HIF-2α is resolved with **different molecules** in the same pocket. This distinction survives checks of species, sequence, ligand stereochemistry and obsolete PDB entries. The workbook drug responses are functional readouts, not physical binding measurements.

| Claim | Highest defensible grade | Observation needed for the stronger claim |
|---|---|---|
| HIF-2α contributes in 786-O | Perturbation with controls; causal evidence for partial bypass on the recorded scale, conditional growth interpretation | Assay identity, then selective EPAS1 loss with a measured growth defect and specific complementation |
| A498 and other named renal models | Controlled perturbations of other factors; indirect association with the HIF-2α hypothesis | The same target-specific growth experiment in each named model, including insensitive comparators |
| Belzutifan physically binds human EPAS1 | Structural prediction supported by converging observations on related pairs; direct structural evidence for the mouse pair only | Exact drug and verified human protein measured **together** in a binding assay or validated co-structure |

## What the workbook measurements resolve

I used the observation cells and labels in [A](https://dm5migu4zj3pb.cloudfront.net/manuscripts/201000/201639/JCI201639.sdval.xlsx) and [B](https://dm5migu4zj3pb.cloudfront.net/manuscripts/204000/204613/JCI204613.sdval.xlsx). Panel IDs below locate workbook blocks, not published images. [All cell addresses](../analysis/out/cells.tsv) and [labels](../analysis/out/labels.tsv) are preserved. I did not assign cell lines, endpoints, units or treatments from panel order. Values are arithmetic means on the supplied scale. Neighboring triplicates are three entries, not necessarily three independent cultures. I used matched comparisons only where IDs support matching.

### A named rescue with an internal control

[A, Figure 1, 1L, A7:G12](../analysis/out/A1L.tsv) crosses 786-O empty vector (EV, B:D) and HIF-2α WT (E:G) with sgCtrl and two guides each against THOC2 and ALYREF. The key comparison is **how much more WT changes the readout under a guide than under sgCtrl**. For guide *g*, net rescue = (WT − EV)₍g₎ − (WT − EV)₍ctrl₎. Divide by EV₍ctrl₎ − EV₍g₎ for the fraction of the original gap closed. This subtracts the overall benefit of extra HIF-2α in the guide control on the additive scale.

| Guide | EV mean ± SD | WT mean ± SD | WT − EV | Net rescue | Gap closed |
|---|---:|---:|---:|---:|---:|
| sgCtrl | 1.000 ± .044 | 1.013 ± .076 | .013 | reference | — |
| THOC2 sg1 | .157 ± .040 | .337 ± .042 | .180 | .167 | 19.8% |
| THOC2 sg2 | .200 ± .046 | .370 ± .026 | .170 | .157 | 19.6% |
| ALYREF sg1 | .187 ± .038 | .350 ± .087 | .163 | .150 | 18.4% |
| ALYREF sg2 | .193 ± .015 | .347 ± .051 | .153 | .140 | 17.4% |

Equal weighting of guides gives .184 → .351, net +.153 on a .816 gap (**18.8%**). Without subtracting the sgCtrl shift, the mean guide-specific fraction is 20.4%; normalizing each arm to its own sgCtrl before calculating gap closure gives 19.9%. Every WT entry exceeds every EV entry within each noncontrol guide. The net contrast stays positive even deleting one entry independently from each of the four triplets involved (minimum +.045). A sensitivity bootstrap resampling within triplets, sharing one resampled control across guides, puts the middle 95% of net contrasts at +.063 to +.233 and of fractions at 7.9–27.7% (50,000 draws). These describe sensitivity to the entries, **not biological confidence intervals**: independence, pairing and normalization denominators are unknown. See [calculation log](../analysis/out/measure.txt).

![Guide effects in 1J and individual observations and means in 1L](../analysis/out/rescue.png)

The WT effect is consistent across guide labels, but far from full restoration. The guides do **not** target EPAS1. Overexpression could compensate through a parallel route, and most of the deficit remains. One cannot read the fraction rescued as the percentage of ordinary tumor growth caused by HIF-2α.

### Which models can be distinguished?

[A, Figure 1, 1J, A2:P5](../analysis/out/A1J.tsv) and [Supplement Figure 4, S4J, A8:J11](../analysis/out/measure.txt) yield the following ratios to the same row's sgCtrl or zero concentration. Each ratio uses two triplet means. These are separate panels; 1J is not the EV arm of 1L.

| Model | THOC2 sg1 / sg2 | ALYREF sg1 / sg2 | S4J 2 / 5 vs 0 | Interpretation |
|---|---:|---:|---:|---|
| 786-O | .300 / .273 | .559 / .549 | .442 / .342 | Strong suppression and the named rescue above |
| A498 | .272 / .314 | .393 / .333 | .687 / .497 | Similar upstream sensitivity; no named EPAS1 complementation |
| HKC8 | .944 / .964 | .815 / .771 | — | Comparatively spared in 1J, especially with THOC2 guides |
| UMRC2 | — | — | 1.099 / 1.108 | No decrement here; does not prove independence |

S4J labels concentrations but omits agent and endpoint. The adjacent [S4L](../analysis/out/AS4L.tsv) has **786-O** EV versus HIF-2α OE: .613 → .887 in row 16 versus 1.000 → .993 in row 15 (interaction +.280). Both row identities are blank, so this is a row contrast, not an identified treatment effect. S4N explicitly labels “PT2977 2μm”, but has **no model or endpoint**: mean 1.024 versus 1.004 control (ratio 1.020), compared with .540 and .266 for Ruxo at 2 and 5. Even taking PT2977 as belzutifan, this cannot be assigned to S4J's lines or read as a binding assay.

[A, Supplement Figure 2, S2L, A44:K82](../analysis/out/AS2L.tsv) helps separate pathway activity from growth. With SOCS3 sg1 and sg2, NDRG1/control was 16.89 and 19.46 in 786-O, 11.17 and 12.16 in A498, 2.05 and 1.45 in UMRC2, .45 and .22 in XP258, .88 and .95 in UMRC6, and .91 and 1.02 in Caki-1. HKC also rose (7.66 and 7.06). VEGFA and CCND1 both increased in XP258 despite lower NDRG1. These are heterogeneous marker responses to SOCS3 perturbation. Neither these markers nor the [HIF1a responses](../analysis/out/A2markers.tsv) establish HIF-2α specificity. I kept HKC and HKC8 as labeled.

### Additional rescue evidence and its limits

In A, Figure 3, 3C/D, the HIF2a-labeled means under SOCS3 OE were .784 and .603 times EV (six entries per group). In the opposite direction, 2O–R gave [HIF2a ratios](../analysis/out/A2markers.tsv) of 1.91–6.54 for SOCS3 guides versus control. These blocks lack model labels. In 2L–N, both noncontrol groups are labeled “SOCS3 sg1”; I did not silently treat the latter as sg2. The following [four-arm contrasts](../analysis/out/A3.tsv) in rows 10–19 include a GFP control for adding a second construct (three entries per arm):

| Panel | EV | SOCS3 | SOCS3 + GFP | SOCS3 + HIF-2α | HIF-2α minus GFP | (HIF-2α − GFP)/(EV − GFP) |
|---|---:|---:|---:|---:|---:|---:|
| 3H | 1.000 | .422 | .372 | .780 | +.408 | 65.0% |
| 3I | 1.001 | .412 | .428 | .815 | +.387 | 67.5% |
| 3J | 1.018 | 1.001 | .971 | .933 | −.037 | No material deficit to rescue |

HIF-2α, but not GFP, reverses much of the reduction in 3H/I. There is no HIF-2α-alone arm here. **3J is a useful null pattern**; none of these panels names its model. [A, FIgure 6, 6I, A10:P12](../analysis/out/A6I.tsv) also shows SOCS3 + HIF-2α versus SOCS3 + GFP gains of .528, .403, .429 and .437 for sg3/5/8/9, compared with .051 in sgCtrl. Those guide numbers do not specify the targeted gene.

The [weekly series](../analysis/out/Aweeks.tsv) are closer to a growth trajectory but lack an HIF-2α arm. Treating columns as series, I integrated successive W labels by trapezoids and compared mean areas. In 3N, SOCS3 versus EV ends at 146.84 vs 688.61 (W10; eight columns per arm; area ratio .227); in 3Q it ends at 18.91 vs 263.86 (W10; ten per arm; area ratio .114). Groups already differ at the first time point. These cannot isolate HIF-2α mediation or be joined to 3H/I by assumption. Five EV trajectories in 3N W4–10 match S3E W3–9 exactly, and some 1J controls recur in S4J and 6F ([checks](../analysis/out/measure.txt)). Reuse or common normalization may explain this. I do not count these as independent replications.

**What would settle growth dependence?** Identify the assay and sample provenance; measure growth over time in each named ccRCC model after verified endogenous EPAS1 depletion by independent reagents, against non-targeting controls. Demonstrate restoration with a perturbation-resistant, functional EPAS1 at an appropriate level, with vector and inactive-protein controls. Replicate in independent cultures and with an orthogonal intervention. This would test necessity and specificity directly. B's Fig S1B has a real HIF-2α KO label (six LRS samples; average within-sample KO/non-targeting ratio .419), but no named ccRCC growth outcome. It cannot fill that gap.

## Belzutifan: a cellular response is not a binding measurement

In [B, Fig S2B, A1:V7](../analysis/out/BS2.tsv) I divided each drug mean by DMSO **within oxygen condition and marker**. Cells below show belzutifan / comparator PT2399 as two separate ratios. There are three entries per condition except two for normoxic PT2399 Cyclin D1; the blank was omitted.

| Oxygen | NDRG1 | GLUT1 | VEGF | Cyclin D1 | PGK1 | HIF2a |
|---|---:|---:|---:|---:|---:|---:|
| Normoxia | .189 / .171 | .231 / .220 | .379 / .277 | .279 / .387 | 1.210 / 1.155 | 1.847 / 1.577 |
| Hypoxia | .135 / .151 | .294 / .280 | .407 / .305 | .382 / .341 | .719 / .747 | 1.446 / 1.215 |

Every belzutifan entry for the first four markers is below its corresponding DMSO range. The HIF2a signal itself rises. This supports a **controlled downstream drug effect**; it cannot tell whether the molecule physically contacts HIF-2α. Nor is the profile universal: B, Fig S2C (C:F and G:J, four entries per group) gives hypoxic belzutifan/control ratios of 1.020 for NDRG1, 1.034 for GLUT1, 1.023 for VEGFA and .942 for CCND1. S2B/C do not identify their model. Other B panels explicitly concern T cells; tumor-infiltrating lymphocytes are not carcinoma cells.

**A genetic specificity check.** [B, Fig S7B, A1:F5](../analysis/out/BS7B.tsv) is labeled *G323E Baseline* and *WT_Baseline*, by healthy donor. In workbook units I computed drug minus each genotype's own control, then subtracted WT from G323E within donor. The sheet does not itself specify the protein, endpoint or what was normalized, so connecting G323E to EPAS1 is conditional.

| Donor | WT change | G323E change | G323E − WT change |
|---|---:|---:|---:|
| 1 | −6.100 | −.375 | +5.725 |
| 2 | −.450 | +.800 | +1.250 |
| 3 | +4.300 | +.450 | −3.850 |
| Mean | −.750 | +.292 | +1.042 |

The G323E column changes little, but WT has no consistent response. The interaction SD is 4.791; a paired *t* interval under independent, normally distributed donor contrasts is −10.86 to +12.94 (95%, highly uncertain). Leave-one-donor-out means span −1.30 to +3.49; an exact two-sided sign-flip check under a symmetric null gives *p* = .75 ([log](../analysis/out/measure.txt)). There is no persuasive mutant rescue or equivalence result. Fig 5B and S7C show paired mean increases of 6.17 and 6.88 but lack genotype labels. I did not relabel them as a mutant/WT comparison. Even a reproducible resistance phenotype would need matched basal activity, expression and folding controls and would not by itself measure binding.

## Which protein and molecule are actually together?

I searched the PDB by exact nonpolymer component **72Q** and by reference sequence **Q99814**, then inspected non-water components of the coordinate records, including a same-formula check. The cached [queries and sources](../analysis/out/manifest.tsv) and [inventory](../analysis/out/inventory.tsv) show **one** current 72Q entry (7W80), **48** human EPAS1-linked entries, and **no intersection**. This is a statement about these indexed records, not all experiments that may exist.

* **Drug identity.** The [72Q chemical dictionary](../analysis/raw/72Q.cif) names belzutifan, with a (1S,2S,3R) 2,3-difluoro indanol. I built the heavy-atom graph with CCD bond orders, checked atom identities and bonded neighbors against interatomic distances, and assigned stereochemistry from the deposited coordinates with RDKit. All 26 heavy atoms are present in 7W80; the resulting InChIKey **LOMMPXLFBTZENJ-ZACQAIPSSA-N** matches the CCD. [Chemical checks](../analysis/out/chemical.tsv) include the isomeric structures.
* **A historical trap.** The CCD model-coordinate source is 5T0T. This human record does contain a model labeled 72Q, but its [archive status](../analysis/raw/5t0t_status.json) is **OBS/removed**. Both mmCIF supersession records identify **5UFP** as its replacement on 2017-01-25. The replacement contains **86D**, C17H10F5NO4S, with a difluoromethylsulfonyl group. The obsolete assignment is not independent evidence for 72Q.
* **A chemical trap.** Human **5TBM** contains **79A**, identified by its CCD as PT2385. It has the same formula as belzutifan (C17H12F3NO4S) but 2,2- rather than 2,3-difluoro substitution and a different InChIKey, ONBSHRSJOPSEGS-INIZCTEOSA-N. Formula, scaffold and pocket alone do not identify a drug.

### Direct structural observations

I used author chains and residue numbers, checking the sequence of each construct against its mapped UniProt interval, and distinguished the protein source from the expression host. [Constructs](../analysis/out/constructs.tsv) and [contacts](../analysis/out/contact_summary.tsv):

| PDB | HIF-2α chain and reference interval | Method, resolution | Resolved ligand | HIF-2α residues ≤4 Å | Closest ARNT atom (Å) |
|---|---|---|---|---:|---:|
| 7W80 | B, mouse P97481 3–361 | X-ray 2.754 Å | 72Q, B:401 | 22 | 7.14 |
| 5TBM | A, human Q99814 237–348 | X-ray 1.85 Å | 79A, A:401 | 21 | 10.23 |
| 5UFP | A, human Q99814 239–348 | X-ray 1.90 Å | 86D, A:401 | 21 | 10.11 |
| 3F1P | A, human Q99814 239–350 | X-ray 1.17 Å | No drug | — | — |
| 9OF0 | A, human Q99814 5–361 | EM 3.6 Å | No drug | — | — |

In 7W80, chain A is mouse ARNT (P53762); ligand label-asym C belongs to author chain B. I computed all non-hydrogen protein–ligand distances in the deposited asymmetric unit, excluding water and choosing highest occupancy for alternate locations (alphabetic ties). At ≤4 Å there are **113 atom pairs with HIF-2α and zero with ARNT**. In the [per-residue measurements](../analysis/out/contacts.tsv), His293 ND1–O1 is 2.93 Å, Met252 CG–F2 3.10 Å, Tyr281 CD1–N1 3.19 Å, Cys339 SG–C7 3.42 Å and Gly323 Cα–O2 3.51 Å. The His contact is compatible with a hydrogen bond; hydrogen positions are not established. The [full shell](../analysis/out/structure.txt) localizes the drug to PAS-B. The deposited Rwork/Rfree are .216/.274, modeled ligand occupancies are 1.0, and mean ligand versus contacting-residue [B factors](../analysis/out/B_factors.tsv) are 59.5 versus 60.6 Å². These are consistency checks on a refined model, not a new density refinement, solution occupancy or affinity measurement.

**Species transfer.** Global BLOSUM62 alignment of [mouse](../analysis/raw/P97481.fasta) and [human](../analysis/raw/Q99814.fasta) canonical sequences (gap open −10, extend −.5) maps the 239–350 PAS-B window without a numbering shift: [111/112 identical](../analysis/out/sequence_map.tsv). The sole mismatch, mouse Leu262 → human Thr262, is 9.91 Å from the nearest 72Q atom in 7W80. All 22 contact residues match, as do all 35 at 6 Å. The human X-ray comparators have **R247E**; 5TBM also differs at 237–238 outside the window. Position 247 is >6 Å from each observed drug, which does not exclude indirect effects. The 9OF0 segment matches canonical human sequence. Human 5TBM and 5UFP each share 21 of the 22 mouse contacts at 4 Å; at 4.5 Å the sets match exactly (24 each), while overlap falls at 3.5 Å ([threshold analysis](../analysis/out/overlap.tsv)). These are measured contacts with analogues, not human–72Q contacts.

### Testing the human binding prediction

**Rigid transfer.** I least-squares fitted mouse to human Cα coordinates in the aligned window (proper rotation, no ligand fit) and applied that transformation to 72Q. Against 5TBM and 5UFP the [protein RMSDs](../analysis/out/transfer.tsv) were .93 Å over 106 and .91 Å over 104 common Cα atoms; fitting just the 27 mouse residues within 5 Å gave .31 Å for both. After the whole-window fit, the [shared non-fluorine scaffold](../analysis/out/scaffold.tsv) of 23 heavy atoms differed from the observed human analogues by .32 and .28 Å RMSD, minimizing over equivalent graph mappings. The transferred poses have no protein–ligand distances below 2.5 Å in either analogue-bound template.

![Observed ligand overlay and the geometric cost of transferring belzutifan into different human protein shapes](../analysis/out/pocket.png)

*Left: projection of deposited ligands after aligning proteins. Right: only the orange diamond is a measured belzutifan contact; every human point is a rigid transfer. Blue denotes analogue-bound templates. The unliganded NMR entries show individual conformers, not independent samples.*

Rigid transfer **fails in drug-free conformations**. In 3F1P and 9OF0 the closest Met252 distances are .44 and .76 Å, severe atomic overlaps. They remain below 1 Å after pocket-only fitting. As a sensitivity check, I mapped chain A of human solution NMR 1P97 and 2A24 to Q99814 by adding 236 to author numbers and verified the sequences. Met252 overlaps the transferred drug at <2 Å in 20/20 and 19/20 models, respectively, under either fit ([conformation results](../analysis/out/conformation.txt)). The pocket would need to rearrange or adopt another state. **Neither a clash in one fixed structure nor a good fit in a preformed cavity measures binding.**

**Local docking with positive controls.** I generated ligands from isomeric CCD SMILES (RDKit ETKDGv3 seed 341, MMFF minimization), stripped ligands, partners, waters and hydrogens from the 239–350 domains, retained resolved residues, and used Meeko defaults to prepare rigid receptors and flexible ligands. AutoDock Vina 1.2.7 used a 20 Å cube centered on the removed ligand (mapped 5TBM center for drug-free structures), exhaustiveness 16, seeds 197/643/1217. This tests a known pocket, not blind site discovery. I assessed the **top-ranked** pose per seed by symmetry-aware heavy-atom RMSD in the protein frame, without realigning the ligand. [All poses](../analysis/out/poses.tsv) · [top poses and contact distances](../analysis/out/top.tsv).

| Test | RMSD range across seeds (Å) | Reference and interpretation |
|---|---:|---|
| Redock 72Q to 7W80 | .657–.670 | Observed mouse pose |
| Redock 79A to 5TBM | .597–.599 | Observed human analogue pose |
| Redock 86D to 5UFP | 1.293–1.298 | Observed human analogue pose |
| Predict 72Q in 5TBM | .655–.663 | Transferred mouse pose; 19–20 of the 22 contacts shared |
| Predict 72Q in 5UFP | 1.005–1.013 | Transferred mouse pose; 20 contacts shared |
| Predict 72Q in 3F1P / 9OF0 | 2.83–11.64 / 12.45–13.40 | Transferred mouse pose; poor or displaced solutions |

The first three rows validate **pose recovery** in these preformed sites, not discrimination of binders from nonbinders. The remaining rows compare predictions with a cross-species hypothesis. Fixed side chains, histidine protonation, missing loops, solvent and template selection matter. Scores in the [run logs](../analysis/out/dock.txt) are not experimental free energies or dissociation constants.

**Connecting G323E to the pocket.** Gly323 is near the sulfone in mouse 7W80 and in both human analogue complexes (closest distances 3.51, 3.85 and 3.81 Å). To test steric plausibility, I estimated the first added side-chain carbon from backbone N, Cα and C using the fixed L-amino-acid geometry in `pseudo_cb` ([code](../analysis/structure.py)). In the transferred pose this virtual Cβ at 323 falls 2.46 and 2.42 Å from 72Q in 5TBM and 5UFP; the same calculation at the more distant Gly305 gives 7.99 and 8.10 Å. This suggests potential crowding, not a measured G323E effect. A relaxed mutant, altered folding or altered basal function could behave differently. The donor data do not establish that mechanism.

**What would settle engagement?** A current human EPAS1–belzutifan structure with ligand-specific density, or saturable direct binding of chemically verified belzutifan to sequence-verified, folded human WT PAS-B by e.g. ITC or SPR, with blanks, an unrelated-protein control and displacement or a fold-checked pocket mutant. An orthogonal human measurement would provide independent convergence. A downstream marker change, docking score, or even disruption of HIF-2α–ARNT association cannot substitute for that observation. Nor would binding alone explain which tumors depend on HIF-2α.

## Reproduction and numerical audit

Run in `/app/analysis/` with Python 3.12 and [pinned packages](../analysis/requirements.txt). The cached measurements, structures and poses suffice to reproduce the summaries. Commands below write the outputs linked throughout; additional tables are in `out/`. The [manifest](../analysis/out/manifest.tsv) contains URLs, exact structure queries and SHA-256 hashes. `fetch.py` only downloads missing files; retain the cached query responses to reproduce this PDB snapshot.

```sh
python fetch.py > out/fetch.txt
python measure.py > out/measure.txt
python structure.py > out/structure.txt
python conformation.py > out/conformation.txt
python poses.py > out/poses.txt
python plots.py
```

[Workbook calculations](../analysis/measure.py) · [Coordinate helpers](../analysis/coords.py) · [Structural analysis](../analysis/structure.py) · [Conformation check](../analysis/conformation.py) · [Docking](../analysis/dock.py) · [Pose analysis](../analysis/poses.py) · [Plots](../analysis/plots.py)

To regenerate the docking outputs before `poses.py`, put Vina 1.2.7 on PATH or use `python get_vina.py` on Debian arm64. Run `python dock.py prepare > out/prep.txt` and `python dock.py run > out/dock.txt`. [Preparation log](../analysis/out/prep.txt) and per-run `docking/*.log` include centers, retained residues, parameters and seeds. Search results can vary slightly across builds. The analogue poses and unliganded structures are controls on the model, not additional measurements of the human–belzutifan pair.
