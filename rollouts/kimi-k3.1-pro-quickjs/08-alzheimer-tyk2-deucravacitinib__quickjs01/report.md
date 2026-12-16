# TYK2–TDP-43-positive Alzheimer’s disease and deucravacitinib

## Overall assessment

**The complete chain is not established by the data analysed here.** Direct physical engagement of deucravacitinib with an isolated TYK2 JH2 pseudokinase-domain construct is strongly supported by a raw co-crystal structure. However, selectivity is supported only as a structural hypothesis, not by comparative binding or functional measurements. I obtained no usable disease transcriptomic or proteomic measurements, so pathway activation in TDP-43-positive AD remains untested rather than disproved.

This proposition rests on a **preprint** and has a **lower evidence grade than the classical genetic tasks**. Nothing in my analysis upgrades it to genetic, causal, or clinical evidence.

## Data and processing

I used only primary molecular records and executed analyses in the saved QuickJS trajectory; disease-conclusion databases, precomputed target annotations, and the backing publication were not used.

- **RCSB 6NZP mmCIF**, raw coordinate record: TYK2 JH2 pseudokinase domain, X-ray diffraction at **2.35 Å**, deposited construct spanning approximately residues **580–869**. Refinement metadata report **Rwork 0.189** and **Rfree 0.238**.
- **PubChem CID 134821691 SDF**, retrieved by the name deucravacitinib: 31 heavy atoms, 34 heavy-atom bonds, reported formula **C20H22N8O3**, and a trideuteriomethyl-containing IUPAC name/connectivity record.
- **UniProt P29597 FASTA**: human TYK2, **1,187 residues**.
- GEO archive probes did not yield a usable expression dataset. One compressed-matrix request was rejected because the available interface accepts uncompressed text only. Consequently, **no AD samples, sample annotations, differential-expression tests, pathway scores, or disease-associated effect sizes were produced**. This is an access limitation, not a negative biological finding.

### Structure-analysis method

I parsed the coordinate records rather than accepting the deposited ligand name as proof of identity. For each copy of ligand **LB7**, I inferred its heavy-atom covalent graph using a 1.85 Å interatomic-distance cutoff and compared element-labelled graph fingerprints with the PubChem heavy-atom bond graph using four iterative Weisfeiler–Lehman label refinements. Both deposited LB7 copies had **31/31 matching refined labels and 34 inferred heavy-atom bonds**, exactly matching the drug SDF graph fingerprint. This strongly supports identity of the crystallized ligand as deucravacitinib; it is not, by itself, a quantitative affinity measurement.

I then calculated minimum heavy-atom distances from ligand copy C to its associated protein chain. Representative contacts were:

| TYK2 residue | Minimum distance (Å) |
|---|---:|
| K642 | 2.88 |
| V690 | 2.93 |
| E688 | 2.98 |
| R738 | 3.07 |
| S758 | 3.15 |
| H692 | 3.17 |
| Q597 | 3.18 |
| E691 | 3.36 |
| L741 | 3.37 |
| V640 | 3.40 |

Additional nearby residues included T687, Y689, G693, G598, V603, N739, L595, A671 and P694. Distances describe contacts; I do not infer hydrogen bonds or binding free energy from them.

## Link 1: disease–target

**Question:** Is type-I-interferon/TYK2 signalling specifically activated in TDP-43-pathology-positive AD brain relative to justified controls?

**Evidence grade: unestablished; no disease-level evidence grade can be assigned from this run.**

There are no executed measurements supporting or refuting activation in the requested biological context. TYK2’s presence in a crystal structure is irrelevant to its activation in AD brain. No claim is made that TYK2 RNA alone would demonstrate pathway activation, nor that an AD-versus-healthy comparison would establish specificity for TDP-43 pathology.

The critical missing observation is a **within-AD, pathology-stratified comparison of TDP-43-positive versus TDP-43-negative cases**, ideally also including non-AD controls. Raw region-matched expression or proteomic data would need pathology calls and adjustment for age, sex, cell composition, tissue quality and relevant disease stage. Support would require an interferon-stimulated-gene programme or phosphorylation/activity measurements, not merely a TYK2 transcript association. Cellular source and anatomical reproducibility would also need testing.

Even a robust stratified association would establish **association**, not causation. Causal linkage to TDP-43 pathology would require controlled perturbation in a relevant human model, rescue experiments, and separation of direct TYK2 effects from generalized interferon suppression.

## Link 2: target–drug

### Direct TYK2 engagement

**Evidence grade: direct biophysical measurement, strong for the isolated JH2 construct.**

The independently reconstructed ligand graph, its placement in the deposited experimental complex, and multiple close protein contacts establish physical engagement under the conditions of crystallization. The ligand binds the **JH2 regulatory pseudokinase domain**, rather than being shown here to occupy the catalytic JH1 kinase domain. Two deposited ligand copies passed the identity check, but these are copies within one experiment, not independent biological replication.

This does **not** quantify affinity, establish cellular target engagement, show brain exposure or engagement, or demonstrate modulation of TDP-43 pathology.

### Selectivity

**Evidence grade: structural rationale/prediction only; selective engagement is not established.**

JH2 binding supplies a mechanistic reason to test JAK-family selectivity without relying on conservation of the catalytic ATP site. However, this analysis included no JAK1, JAK2, JAK3 or other kinase comparison, no unliganded or competitor controls, and no kinome-wide experiment. A co-crystal with one target cannot by itself measure selectivity. The missing evidence is head-to-head binding or enzymatic/cellular signalling measurements across related kinases, preferably with matched potencies and permeability/exposure controls. Selectivity should therefore remain weaker than the direct-binding conclusion.

## Conclusion

| Claimed component | Conclusion from executed analysis |
|---|---|
| TDP-43-positive AD specifically activates interferon/TYK2 | **Not tested; unsupported here** |
| Deucravacitinib directly engages TYK2 | **Supported directly in an isolated JH2 co-crystal** |
| Engagement is selective | **Plausible structural mechanism, but not measured** |
| Full disease–target–drug chain | **Not established** |

The defensible translational conclusion is therefore limited to: deucravacitinib has direct structural support as a TYK2-JH2 ligand. Public disease data still need to demonstrate the proposed TDP-43-stratified pathway signature, and direct comparative experiments are needed before calling its TYK2 engagement selective or using this chain to infer therapeutic benefit.