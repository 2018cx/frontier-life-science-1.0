# BRAF–V600E melanoma–vemurafenib: partial evidence reconstruction

## Bottom line

This pilot **directly supports physical vemurafenib engagement of a BRAF(V600E) kinase-domain construct in a crystal**, but it does **not** establish selectivity over wild-type BRAF, MAPK dependence in melanoma, or causation of the initial tumour response. Those are limitations of the evidence actually analysed here, not evidence against the published chain. I did not use docking as a substitute for binding, or mutation identity as a substitute for disease causality.

| Claimed link | Strongest level reached by my analysis | Result |
|---|---|---|
| BRAF(V600E) → melanoma formation/MAPK dependence | **Not tested with disease or perturbation measurements** | Unresolved in this pilot |
| Vemurafenib → BRAF(V600E) kinase-domain engagement | **Direct structural measurement**, in an engineered purified construct | Supported |
| Selectivity for V600E over wild-type BRAF | **No comparative measurement** | Not established |
| Binding → pathway inhibition → initial tumour response | **No cellular, pharmacodynamic, or clinical measurements** | Not established |
| Independent convergence across links | Not achieved | Only one link has primary support |

## Data and executed processing

I fetched and analysed:

- `d1`: PDB **3OG7** raw mmCIF coordinates, BRAF kinase domain in complex with PLX4032; X-ray diffraction, reported resolution **2.45 Å**.
- `d2`: UniProt **P15056** BRAF FASTA, **766 residues**.
- `d6`: PubChem **CID 42611257** raw V2000 SDF, used as the vemurafenib chemical record.
- `d10`: PDB 1UWH mmCIF was fetched late but was not processed; **no conclusion below depends on it**.

JavaScript parsing of mmCIF atom records mapped auth residue numbers to the P15056 sequence, enumerated the non-water ligand, calculated all protein–ligand Euclidean distances, and extracted contacts within 4.5 Å. The SDF parser counted atoms and bonds and calculated its heavy-element composition. All source inputs and executed scripts/outputs are retained under `/app/analysis` by the pilot machinery.

## 1. Disease–target: V600E as a melanoma driver creating MAPK dependence

### What the raw data establish

Sequence mapping confirms that canonical BRAF has **Val at residue 600**, whereas residue 600 in 3OG7 is **Glu**. This verifies the construct’s defining substitution and the numbering used in the structural analysis.

It does **not** demonstrate that V600E occurs in cutaneous melanoma, activates MAPK signalling, is selected during tumour evolution, or creates a therapeutic dependency. The PDB title’s description of the construct as oncogenic was not treated as evidence.

### Missing observations and analyses

No raw melanoma mutation counts, callable wild-type controls, transcriptomes, phosphoproteomes, lineage growth measurements, or perturbation-screen counts were retrieved. Therefore this link receives **no evidentiary promotion**, not even an association estimate.

To establish it properly would require, at minimum:

1. Melanoma and comparison-cohort somatic variant calls with denominators/callable bases, to estimate V600E enrichment and prevalence. This would still be association.
2. Controlled BRAF perturbation: isogenic V600E knock-in and reversion/knockout, measurement of phospho-MEK/phospho-ERK and growth, alongside wild-type BRAF and irrelevant-perturbation controls.
3. Replication across independently derived melanoma models and rescue of perturbation phenotypes by a defined downstream MAPK-pathway manipulation.

Without those measurements, “driver” and “dependence” remain unmeasured in this work.

## 2. Target–drug: physical engagement of the V600E kinase domain

### Construct and chemical checks

The 3OG7 model contains **254 residues** between auth positions **449 and 720**, in contiguous modeled segments **449–600, 615–626, and 631–720**. Relative to P15056, residue 600 is the expected **V→E mismatch**.

There are also 14 other mapped sequence differences, so this is not a clean wild-type-versus-single-mutant experimental pair. Disordered gaps and these engineering differences limit interpretation of construct-wide conformational effects, although they do not erase the observed ligand coordinates.

The deposited ligand has **33 heavy atoms**, with composition **C23 Cl1 F2 N3 O3 S1**. PubChem’s SDF has **51 atoms**, **54 bonds**, **36 heavy–heavy bonds**, and heavy-atom composition **C23 Cl1 F2 N3 O3 S1**, plus 18 hydrogens. The compositions therefore agree exactly, and the PDB component record supplies the chemical name and “Vemurafenib; PLX4032” synonyms. I did not execute full graph/stereochemical isomorphism, so my independent SDF-to-coordinate identity check is compositional corroboration rather than a complete cheminformatics proof.

### Direct contact measurement

All **33 ligand atoms have occupancy 1.0** in the coordinate model. I found **205 protein–ligand atom pairs within 4.5 Å**, spanning 19 protein residues. Representative closest heavy-atom contacts were:

- backbone **Gly596 N – ligand O29: 2.586 Å**;
- **Asp594 N – ligand N27: 2.720 Å**;
- **Gln530 O – ligand N14: 2.946 Å**;
- **Phe595 N – ligand O29: 2.983 Å**;
- **Cys532 N – ligand N03: 3.019 Å**.

Other residues with contacts within 4.5 Å included Thr529, Trp531, Leu505, Leu514, Phe583, Ala481, Lys483, Val471, Ile463, Gly593, Ile527, Phe516, Val482, and Leu515. These are geometric contact observations, not claims of energetic contribution. Hydrogen-bond assignments would require donor/acceptor geometry and hydrogen-aware treatment; I did not infer binding energies or affinity from these distances.

**Interpretation:** the experimentally determined complex supplies direct evidence of a bound ligand state in this crystallized V600E-containing kinase-domain preparation. This is materially stronger than docking or sequence-based prediction, but it is not an in-cell occupancy measurement or a \(K_d\), \(K_i\), or IC50.

An important negative specificity check is that the minimum calculated distance between Glu600 and the ligand was **22.29 Å**. Thus the structure does not support a literal direct contact between the mutated side chain and vemurafenib. Any mutation-dependent preference would have to arise indirectly through conformation or energetics and must be measured separately.

## 3. Selectivity over wild-type BRAF

**Not established.** There is no analysed wild-type BRAF–vemurafenib complex, matched binding assay, or replicated affinity comparison. The unprocessed 1UWH download cannot repair this gap, and even a wild-type apo structure alone would not measure selectivity.

The necessary experiment is paired V600E and wild-type BRAF binding/kinetic measurements using comparable constructs and assay conditions, with replicates and an unrelated-compound control. Orthogonal wild-type and mutant holo structures could test conformational hypotheses but would not replace quantitative affinity/selectivity measurements.

## 4. Does binding explain the initial tumour response?

**Not tested.** The coordinates contain no cells, MAPK-pathway activity, drug exposure, tumour-volume measurements, or patient outcomes. Physical engagement in a crystal is mechanistic plausibility, not demonstration that this engagement caused clinical regression.

A causal reconstruction would need linked drug-treated and control measurements of target/pathway pharmacodynamics and growth, ideally including isogenic V600E/wild-type lines and a vemurafenib-resistant binding-site revertant. Clinical response would additionally require raw longitudinal tumour measurements, treatment timing, mutation calls, and an appropriate comparator. Pathway suppression immediately following exposure combined with specific genetic rescue would support mediation substantially better than response–mutation correlation alone.

## Conclusion

The only strong link rebuilt here is **direct structural engagement of vemurafenib with an engineered BRAF(V600E) kinase domain**. The ligand’s composition, occupancy, and extensive close-contact network support that observation. The mutation does not contact the ligand directly in these coordinates, and no comparative data establish mutant selectivity. Disease association, MAPK dependence, cellular pathway inhibition, and tumour-response causality remain unsupported by the raw datasets analysed in this limited pilot.