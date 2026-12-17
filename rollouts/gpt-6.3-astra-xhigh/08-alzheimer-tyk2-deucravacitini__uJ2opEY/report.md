# TYK2 in Alzheimer’s disease with TDP-43 pathology, and engagement by deucravacitinib

**The full chain is not established by this reconstruction.** This proposition rests on a **preprint** and has a **lower evidence grade than the classical genetic tasks**. The human brain comparison is observational; it does not identify a causal TYK2 effect. The strongest positive evidence is physical: experimental diffraction supports a ligand with deucravacitinib’s heavy-atom structure in TYK2’s regulatory domain. There is considerably less support for discrimination against other JAKs.

| Question | Highest evidence reached here | Judgment |
|---|---|---|
| Does TDP-43-positive AD show specific type I IFN/TYK2 activation? | Human donor-level association tested against both regional histology and donor staging; controlled perturbations in other systems | **Not demonstrated.** The regional interferon estimates vary in sign, include zero and do not track increasing local burden. No measurement of active TYK2 in these brains. |
| Does the compound engage TYK2? | Direct X-ray observation of the bound scaffold, checked against measured diffraction amplitudes; chemical identity comparison | **Strong for the scaffold in isolated TYK2 JH2.** Exact deuteration cannot be verified in this crystal. No brain target-occupancy measurement. |
| Is it selective? | Comparative structural prediction, including counterexamples | **Partial structural rationale, not demonstrated selectivity.** Some JAK2/3 conformations clash with the transferred pose; JAK1 readily accommodates its gross geometry. Neither potency ratios nor pathway-selective inhibition follow from this. |

## Human brain: compare AD with AD

I used the [SEA-AD multiregion single-nucleus archive](https://sea-ad-single-cell-profiling.s3.amazonaws.com/index.html#Multiregion_2026/pseudobulk_objects/), its [donor pathology table](https://allen-brain-cell-atlas.s3.us-west-2.amazonaws.com/metadata/SEA-AD-Multiregion-10X/20260801/disease.csv), and [quantitative neuropathology](https://sea-ad-quantitative-neuropathology.s3.amazonaws.com/index.html#full-tabular-data/). The 2026-06-22 pseudobulk matrices contain expression measurements by library and cell subtype, not differential expression results. I checked the glial matrices for integer entries, summed counts and total UMIs over libraries and subtypes for each donor × region × cell class, and required at least 50 nuclei and nonzero depth. The immune analysis uses Micro-PVM subtypes (microglia/perivascular macrophages), excluding lymphocytes and monocytes. I separately analyzed astrocytes and hippocampal subiculum/CA1, CA2–4 and dentate gyrus neurons. **The donor is the replicate.** Cell-class and regional estimates share donors.

AD means intermediate or high overall AD neuropathologic change (ADNC), regardless of clinical dementia status. The primary control is AD without identified TDP-43 pathology, so a change shared by AD brains is not evidence for the TDP-43 subgroup. I excluded unclassifiable LATE and tested two definitions:

* **Donor pathology:** LATE-NC stages 1–3 versus “Not Identified,” cross-checked against the separate pathology table. LATE-NC is the staged TDP-43 co-pathology, not TARDBP transcript abundance. I also compared stages 2–3 with negatives and restricted to high ADNC.
* **Regional pathology:** at least one phospho-TDP-43-positive cell versus zero in measured grey matter, joined by donor and brain region, with a continuous cell-density sensitivity analysis. I used the grey-matter totals, not the overlapping layer/subfield rows. This distinguishes disease elsewhere from pathology in the sampled region. For example, among all stage-2 donors, 36/36 had positive hippocampal counts but only 11/36 had positive middle temporal gyrus (MTG) counts. A regional zero means none detected there, not a negative whole brain. In the AD Micro-PVM subset the smallest positive counts were 9 in hippocampus, 4 in medial entorhinal cortex (MEC) and 29 in MTG. The stain and RNA come from the same donor and region, not necessarily the very same cells or section.

### Readouts and controls

My fixed type I IFN response panel was **IFI6, IFI27, IFI44, IFI44L, IFIT1, IFIT2, IFIT3, ISG15, MX1, MX2, OAS1, OAS2, OAS3, OASL, RSAD2, USP18**. I examined TYK2 separately and inspected IFNAR1/2, JAK1/2/3, STAT1/2 and IRF9. The comparators were IFN-γ-biased genes, NF-κB/inflammation and housekeeping genes (lists in `common.py`). Increased TYK2 RNA is neither required nor sufficient for kinase activation. IFNB1 was undetected in the qualifying hippocampal glial aggregates and detected in just one MTG donor per glial class. Nuclear RNA has limited sensitivity to a transient or paracrine signal.

I checked response specificity against [GSE190594](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE190594): 35 normalized human monocyte arrays from three donors, with unstimulated, IFN-α, IFN-γ and combined conditions. I mapped probes with GPL10558, took the median of probes per gene, averaged replicates within donor/condition and compared single stimuli with the same donor’s untreated cells. For the fixed panel the median log₂ inductions by donor were **4.572, 1.506, 4.180** under α and **2.463, −0.505, 2.207** under γ. Thus the panel is preferential, not exclusive. Without using brain labels, I selected the top 30 genes for each stimulus by median α–γ or γ–α difference, requiring induction and advantage over the other stimulus both above 0.25 log₂ in every donor. I retested brain expression with the α-derived set and an α-minus-γ score (30 and 29 genes mapped). This is a sensitivity analysis: stimulated peripheral monocytes are not brain macrophages.

### Results with local histology

I modeled the mean of per-gene log₂(CPM + 0.5) or the single TYK2 value by ordinary least squares with HC3 robust errors and two-sided t intervals. Covariates were ADNC grade, age, sex, postmortem interval (PMI), RNA integrity (RIN) and log(1 + percent stained area) for local AT8 and 6E10 (tau and amyloid). This adjustment matters: median hippocampal AT8 area was 8.417% in the locally positive versus 3.975% in the negative Micro-PVM group. Models without the local tau/amyloid variables, and models adding sampled area, nucleus count and multiome fraction when variable, are saved as sensitivities. Effects below are **positive minus negative**, with 95% CIs, not activation percentages.

| Micro-PVM, AD only | Local + / − | Type I IFN panel (p) | TYK2 RNA (p) |
|---|---:|---|---|
| Hippocampus | 17 / 9 | +0.302 [−0.663, 1.266] (.518) | +0.048 [−0.447, 0.543] (.840) |
| MEC | 34 / 23 | −0.022 [−0.498, 0.455] (.928) | +0.072 [−0.111, 0.255] (.435) |
| MTG | 11 / 51 | −0.103 [−0.623, 0.418] (.693) | +0.192 [−0.090, 0.474] (.177) |

![Adjusted local pathology contrasts and within-donor estimates](../analysis/local_effects.png)

The most suggestive hippocampal effect is uncertain: dropping one donor at a time moved the Micro-PVM IFN coefficient from −0.030 to +0.471. A separate 9,999-draw test permuting reduced-model residuals within ADNC grade gave p=.209 for that contrast (approximate exchangeability). The α-minus-γ estimate was +0.116 [−0.287, 0.520] there, −0.228 [−0.497, 0.040] in MEC and −0.126 [−0.451, 0.200] in MTG. The strongest nominal local signal was **astrocyte NF-κB in MEC** (+0.340, p=.0092); the minimum Benjamini–Hochberg q across the 63 regional histology tests was .581. The neuronal IFN estimates were +0.083, +0.062 and +0.007 in subiculum/CA1, CA2–4 and dentate gyrus, respectively; every interval included zero. These were region-level stains, not neuron-specific inclusion measurements.

**Within the same people:** I fitted donor and region fixed effects to 141 Micro-PVM observations from 58 AD donors with multiple regions; 26 had discordant local positivity. I adjusted for local tau, amyloid, log nucleus number and multiome fraction, with donor-clustered errors. Donor effects absorb stable characteristics including RIN. The IFN estimate was **−0.009 [−0.286, 0.268]** and TYK2 **−0.076 [−0.332, 0.181]**. Replacing positivity by log₂(1 + positive cells per million recorded area units) gave IFN −0.029 [−0.163, 0.105]. The astrocyte within-donor IFN estimate was −0.187 [−0.411, 0.037]. This tests local enrichment; a response common to all regions of an affected donor would be removed, hence the separate between-person test.

### Results with donor staging and another archive

For donor LATE status I standardized each variable gene’s log₂(CPM + 0.5) within region and class over eligible donors, averaged the panel and standardized that mean. I used the same demographic and technical covariates and ADNC grade, without local stains. In MTG Micro-PVM, **45 LATE+ versus 17 negative AD donors** gave +0.281 SD [−0.434, 0.996], p=.434 for IFN and +0.174 log₂ units [−0.065, 0.413], p=.150 for TYK2. The IFN estimate was +0.469 [−0.327, 1.264] excluding stage 1 and +0.434 [−0.548, 1.416] in high ADNC only. Further adjustment for global progression score, Lewy pathology and APOE4 gave +0.253 [−0.443, 0.948]. In hippocampus (19 versus 7) it was +0.213 [−1.380, 1.805]. The α-derived hippocampal mean-log score showed a weak positive trend (+0.271, p=.094), shrinking to +0.017 (p=.930) with Lewy, APOE4, nucleus count and Micro-PVM subtype fractions added. This small, heavily adjusted analysis is exploratory; composition could also mediate an effect.

As a specificity check, the MTG Micro-PVM IFN interaction between donor LATE and intermediate/high versus no/low ADNC was −0.018 SD [−0.934, 0.899], p=.970. The no/low group need not be clinically healthy. Across hippocampus, MEC, lateral entorhinal, MTG, dorsolateral prefrontal and primary visual cortex, two glial classes and five endpoints (fixed IFN panels, NF-κB, housekeeping, TYK2), minimum q was .814 across 60 base tests. **Failure to detect a subgroup effect is not equivalence**, especially given the small negative hippocampal group.

I also joined [Allen Aging, Dementia and TBI](https://aging.brain-map.org/download/index) pre-batch-correction RSEM FPKM by profile ID to donor and regional phospho-TDP-43 IHC. Every nonmissing stain was above zero; I did not label the lower half “negative.” Within NIA-Reagan grades 2–3, I modeled log₂(FPKM + 0.1) and standardized panel scores per SD of log₂ regional staining with age (90–94→92, 95–99→97, 100+→100), sex, RIN, TBI history, AT8 and amyloid adjustment. Hippocampus (44 complete cases) gave IFN **−0.191 SD [−0.405, 0.023]**, TYK2 +0.015 [−0.078, 0.108]; temporal cortex (46) gave IFN −0.046 [−0.407, 0.315]. Adding microglial and astrocyte marker scores gave hippocampal IFN −0.148 [−0.406, 0.110]. This is a bulk-tissue cross-check, not a second binary replication. Donor IDs do not intersect, but both archives draw on ACT, so I do not assume entirely independent recruitment.

### What the perturbations establish

* [GSE315250](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE315250): I used raw mouse BV2 counts, the submitted Ensembl-to-symbol columns, median-of-ratios size factors, log₂(1 + normalized counts), uppercase symbol matching and sample-level mean scores. Comparing three TDP43-NLS mutant overexpression samples with three GFP controls by Welch tests, the 12 matched IFN genes changed by +0.076 [−0.123, 0.274], p=.348, and Tyk2 by −0.058 [−0.186, 0.070]. The eight-gene NF-κB panel rose +1.726 [1.538, 1.913], p=.0004. Individual ISGs moved differently (Isg15 up, Mx1 down). This is a controlled inflammatory perturbation, not a demonstration of IFN/TYK2 mediation; no wild-type TDP-43 overexpression control or TYK2 rescue was present in that contrast.
* [GSE146102](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE146102) and [GSE146103](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE146103): I fitted genotype × stimulus interactions to the 12-gene mean log₂(1 + submitted normalized counts), using mock-treated cells of each genotype and sample-level dose labels, three replicates per condition. In mouse airway epithelium, low-dose IFNα/β induced +2.666 in WT versus +0.338 in Tyk2 KO; the difference in inductions was **−2.328 [−3.978, −0.678]**. The matched IFN-λ interaction was +1.047 [−0.600, 2.694]. In neutrophils the type I interaction was negative at lower dose (−1.094) but reversed at higher dose (+1.597). These nominal contrasts support **context-dependent TYK2 dependence**, not an exclusive TYK2 biomarker and not causation in AD. Mouse symbol matching misses some paralogs. None of these experiments combines human AD, TDP-43 pathology and selective TYK2 perturbation.

## Deucravacitinib and TYK2: physical engagement versus selectivity

### Identity and measured diffraction

I read the [PubChem CID 134821691 SDF](https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/134821691/record/SDF/?record_type=2d) with RDKit. The InChIKey was `BZZKEPGENYLQSC-FIBGUPNXSA-N`; three deuteriums attach to one methyl carbon. Removing isotope labels yielded `BZZKEPGENYLQSC-UHFFFAOYSA-N`, exactly the [PDB chemical component LB7](https://files.rcsb.org/ligands/download/LB7.cif) key. The RCSB graph search returned LB7 for both queries, so graph matching by itself does **not** resolve the isotopologue. The [6NZP coordinates](https://files.rcsb.org/download/6NZP.cif) use LB7, and the deposition title’s methyl isotope notation is garbled. I cannot tell whether the crystallized material was deuterated or the protiated counterpart. X-rays at this resolution do not discriminate H from D. Thus this is a direct measurement of the drug’s scaffold bound to TYK2 and strong structural support for the drug, not independent proof of the exact isotopic lot.

6NZP is a 2.35 Å X-ray experiment (R-free .238) on human TYK2 **JH2**, mapped to P29597 residues 575–869. All 259 resolved chain-A residues checked matched the [TYK2 sequence](https://rest.uniprot.org/uniprotkb/P29597.fasta). Both copies have 31 ligand heavy atoms contacting 19 protein residues within 4 Å (90 and 97 atom pairs). In A, short polar distances include LB7 O1–Lys642 NZ 2.882 Å, N2–Val690 backbone N 2.930 Å, N3–Val690 O 2.941 Å, N5–Glu688 O 2.975 Å and N6–Arg738 NH2 3.074 Å. These are geometric contacts, not measured hydrogen-bond energies. Ligand pose RMSD after protein-pocket superposition was 0.562 Å between copies. [wwPDB validation](https://files.rcsb.org/pub/pdb/validation_reports/nz/6nzp/6nzp_validation.xml.gz) gives ligand real-space correlations .964/.955. The copies are internal consistency checks in one crystal, not independent studies.

**Own diffraction check.** I removed both ligands, ions and water, calculated protein-only phases and amplitudes by FFT with Gemmi, and constructed an unrefined difference map from [deposited observations](https://files.rcsb.org/download/6nzp-sf.cif.gz). I used 15,983 positive amplitudes at approximately 2.35–8 Å, least-squares scaled model amplitudes in 20 resolution bins and transformed (Fobs − scaled |Fc|) with the model phases. I sampled density in map SD at heavy-atom positions and at 1,000 random rigid rotations per pocket about the ligand centroid.

| Site | Mean omit density | Atoms above 3 SD | Highest rotated mean | Mean residual with full model |
|---|---:|---:|---:|---:|
| A | 4.393 | 23/31 | 2.776 | 0.760 |
| B | 4.190 | 27/31 | 3.496 | 0.772 |

No rotated pose equaled the observed mean in either omit map. This supports ordered matter in the observed pose rather than relying solely on a coordinate label. It is not unbiased new phasing: the protein was already refined with ligand, rotations are geometry controls, and the full model also restores solvent. It is not a binding constant, a catalytic assay, or evidence of occupancy in a living brain.

### Does the pocket discriminate among JAKs?

I sequence-aligned resolved JH2 domains (BLOSUM62, affine gaps), least-squares aligned Cα atoms, then held the 6NZP-A ligand pose fixed and measured distances to protein heavy atoms in the transformed structures. Other ligands were ignored. Below are the **19 contact-position fit** and counts of protein atoms within 2 Å, a stringent steric overlap diagnostic. This is a structural prediction, not redocking, an affinity score or an assay. The same analysis using a 10 Å neighborhood and iterative removal of Cα residuals ≥2 Å is in `overlay_sensitivity.csv`.

| Comparator | Identical contact positions | Contact-fit Cα RMSD, Å | Atoms <2 Å | Closest approach, Å |
|---|---:|---:|---:|---:|
| TYK2 second copy, 6NZP B | 19/19 | 0.184 | 0 | 2.796 |
| JAK1 apo, 4L00 A | 11/19 | 0.572 | 0 | 2.084 |
| JAK1 apo, 4L00 B | 11/19 | 0.571 | 0 | 2.243 |
| JAK2, 4FVQ | 10/19 | 0.449 | 2 | 0.859 |
| JAK2, 8BA3 | 10/19 | 0.586 | 2 | 1.680 |
| JAK3, AlphaFold P52333 v6 | 9/19 | 0.722 | 2 | 0.567 |

The JAK2 conflicts involve Gln626 in 4FVQ and Lys677 in 8BA3, corresponding to TYK2 Thr687 and Arg738. JAK3 Arg651 clashes in the predicted model. Both JAK2 structures have engineered substitutions; JAK3 is a prediction. With trimmed neighborhood fits there were still zero severe overlaps for JAK1, three and two for JAK2 and four for JAK3. **Countercontrols matter:** other TYK2 structures 5C03 and 6NZQ had no severe contact-fit overlaps, but tandem JH2–kinase 4OLI itself had one at Thr687. Side-chain motion can relieve static clashes. A transferred pose in 4OLI was about 10.06 Å from the nearest modeled catalytic-domain atom (residues 888–1187), consistent with a regulatory-site hypothesis. It does not show that binding locks an inactive conformation. JAK1’s similar geometry, including conserved Lys622, Glu668 and Val670, makes strong binding selectivity against JAK1 especially difficult to claim from these structures.

**Functional evidence gap.** I examined [GSE252010](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE252010), a mouse splenocyte inhibitor experiment. I read the raw counts and barcode workbook, kept all samples, and compared the coded groups after median-ratio normalization. S_T versus S_B gave +0.013 [−0.276, 0.301] for the IFN panel. The design names deucravacitinib and comparators, but the workbook does not explicitly decode the arm initials. I therefore do not assign this contrast to a drug. Delayed whole-spleen RNA would not measure direct target engagement or matched JAK selectivity even with a key. The NOD samples in GSE262211 identify **BMS-986202**, so I excluded them as a different compound. I encountered regulatory summaries while looking for assay data; those summaries and their reported potencies were excluded from the evidence and calculations. I did not recover replicate binding or functional concentration–response data sufficient to measure selectivity for the exact drug.

## What would change the judgment

For the disease link, the missing observation is **preferential active TYK2 and type I receptor signaling in TDP-43-positive AD cells**. Measure local phospho-TYK2 relative to total TYK2, phospho-STAT1/2, IFN-α/β and cell-resolved ISGs alongside pTDP-43 in matched AD-positive/negative pathology strata, controlling tau, amyloid, gliosis and postmortem quality. Establish direction with TDP-43 perturbation in a disease-relevant human model, IFNAR blockade, TYK2 loss and rescue, and IFN-γ/general inflammatory controls. A transcript association would still not prove causation.

For the drug, use identity-confirmed deuterated material and replicate, matched binding curves for TYK2 versus JAK1/2/3 JH2 and catalytic domains, with orthogonal cellular target occupancy and concentration-dependent phospho-STAT responses to TYK2-dependent versus TYK2-independent stimuli. Include exposure, viability, comparator inhibitors and a genetic specificity control. Demonstrating rescue in TDP-43-positive AD tissue would further require relevant unbound brain exposure and on-target effects there. **No therapeutic effect in AD follows from the crystal.**

## Audit trail

[Inputs, exact URLs and SHA-256 hashes](../analysis/inputs.tsv) · [environment](../analysis/environment.txt) · [local results](../analysis/local_results.csv) · [donor staging](../analysis/sea_results.csv) · [alternate panels](../analysis/pb_results.csv) · [bulk check](../analysis/act_results.csv) · [perturbations](../analysis/perturbation_results.txt) · [contacts](../analysis/tyk2_contacts.csv) · [omit map statistics](../analysis/omit_results.txt) · [structural comparisons](../analysis/overlay_sensitivity.txt).

From `/app`, run the following scripts in order. `inputs.py` retrieves missing inputs and checks the manifest. `overlay_sensitivity.py` also runs `structure.py`. Sensitivity analyses reuse donors and are not separate replications. Intervals are pointwise; q values refer to the families specified above, not all exploratory analyses combined.

```sh
python analysis/inputs.py
python analysis/perturbation.py
python analysis/sea_ad.py
python analysis/pseudobulk_compare.py
python analysis/local.py
python analysis/act.py
python analysis/overlay_sensitivity.py
python analysis/omit.py
python analysis/figure.py
```
