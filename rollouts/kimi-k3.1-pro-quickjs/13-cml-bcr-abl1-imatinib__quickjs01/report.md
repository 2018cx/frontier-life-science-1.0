# BCR–ABL1 in chronic-phase CML and engagement by imatinib

## Overall assessment

The executed analysis supports **direct physical engagement of an ABL kinase-domain construct by STI-571/imatinib**, based on the experimental 1IEP X-ray coordinates. That result is deliberately narrow: it concerns the crystallized mouse ABL kinase domain, not a demonstrated affinity for human BCR–ABL1, and it supplies no IC50, Kd, or kinome-wide selectivity measurement.

The analysis does **not independently establish the CML disease-target link**, does **not fully compute a DFG-out conformational assignment**, and does **not support biochemical selectivity for BCR–ABL1 over wild-type ABL or selective engagement across the broader kinome**. These are limitations of the evidence actually processed here, not negative findings about BCR–ABL1 biology.

## Data and processing

Raw text was retrieved from the permitted coordinate, sequence, and compound endpoints; JavaScript calculations used the returned coordinate and sequence strings.

- **PDB 1IEP**: mouse c-Abl kinase domain with STI-571, chains A and B, X-ray diffraction at **2.10 Å**. `DBREF` maps the construct to ABL1_MOUSE/P00520 residues 229–515. The `SEQADV` records examined identify N-terminal cloning artifacts.
- **PDB 2G1T**: human ABL1 kinase-domain coordinates at **1.80 Å**, used as a nucleotide/Mg-containing structural comparator.
- **UniProt P00519 FASTA**: human ABL1, **1,130 amino acids**. The extracted 229–515 segment contains **D381-F382-G383**, establishing the local numbering context used in the coordinate analysis.
- **PDB 2GQG** (dasatinib-bound ABL) and **1OPJ** (autoinhibited ABL) were retrieved as possible conformational controls, but were not processed in time; no geometric conclusion is attributed to them.
- **PubChem CID 5291 2D SDF** was retrieved, but a compound-to-coordinate identity audit was not completed. It is therefore not used to assert an exact graph match.
- An attempted GEO matrix retrieval returned HTTP 404. Consequently, no expression, perturbation, patient-cohort, or dependency data entered the analysis.

For 1IEP chain A, non-hydrogen atoms were parsed directly from fixed-width PDB fields. Protein–ligand Euclidean distances were calculated from Cartesian coordinates; contacts below 4.0 Å were retained. Chain-A STI has **37 heavy atoms**, with the PDB element counts **C29 N7 O1**.

## Target–drug link: direct engagement, but no affinity measurement

The strongest result is an **experimental direct measurement**, not docking or a prediction: STI-571 is present in the ABL kinase-domain crystal asymmetric unit, and calculated coordinates place it against functionally relevant kinase residues.

Selected minimum chain-A heavy-atom contacts are:

| Protein atom/residue | Ligand atom or closest contact | Distance |
|---|---|---:|
| Thr315 OG1 | N13 | 2.88 Å |
| Met318 backbone N | N3 | 2.90 Å |
| Glu286 OE2 | N21 | 3.00 Å |
| Ile360 O | N51 | 2.67 Å |
| Asp381 N | O29 | 2.90 Å |
| His361 O | C52 | 3.16 Å |
| Phe382 CD2 | C11 | 3.40 Å |

The full contact calculation also found contacts to Met290, Val299, Ile313, Phe317, Gly321, Lys271, Leu248, Tyr253, Val256, and other pocket residues. Thus the conclusion of physical engagement comes from both ligand presence in experimental density-based coordinates and a coherent residue-contact network. The Thr315 contact is especially relevant to the proposed binding pose, but a short atom-pair distance alone is not treated as proof of a particular hydrogen bond.

**Strength: direct measurement for this crystallized ABL construct.** The structure does not yield a binding constant, kinetic parameter, intracellular occupancy, or evidence that the complete BCR–ABL1 fusion is bound with identical geometry. A matched biochemical experiment with purified wild-type ABL and fusion kinase would still be required for that comparison.

## Bound conformation

The 1IEP pose includes ligand contacts to both **Asp381 and Phe382 of the DFG motif**. In the separate human 2G1T nucleotide/Mg-containing structure, Asp381 instead has a calculated minimum **2.03 Å contact to Mg**.

These observations show that the DFG region participates differently in the two experimental complexes, but my executed analysis did **not** calculate DFG side-chain torsions, activation-loop displacements, or a quantitative active-versus-inactive comparison with 2GQG/1OPJ. Therefore, describing 1IEP as an inactive, DFG-out-like pose is chemically plausible, but **DFG-out is not treated as a conformational assignment independently demonstrated by my computation**. The missing observation is an explicit coordinate-based DFG/activation-loop comparison against parsed active and inactive controls.

## CML disease–target link

No raw CML-versus-control molecular measurements, fusion-junction observations, clonality measurements, BCR–ABL1 perturbations, or appropriate rescue experiments were analyzed. ABL1 sequence and ABL kinase structures cannot by themselves show that a BCR–ABL1 fusion exists in CML cells, drives chronic-phase disease, or is required for clonal survival.

**Strength reached here: none beyond structural target context; no disease association or causal estimate was produced.**

To elevate this link, the minimum missing evidence would be raw fusion detection in patient samples with disease-stage and control samples, followed by BCR–ABL1-selective perturbation with viability/apoptosis readouts, non-targeting and BCR–ABL1-negative controls, and rescue by perturbation-resistant BCR–ABL1. Kinase-dead and inhibitor-resistant rescue constructs would be needed to test specifically whether leukemia dependence requires fusion kinase activity. Without those observations, neither correlation nor clinical response should be relabeled as demonstrated causation.

## Selectivity subclaim: unsupported by the executed data

No biochemical values were obtained for:

1. purified BCR–ABL1 versus wild-type ABL under matched substrate, ATP, phosphorylation-state, and construct conditions;
2. imatinib binding or inhibition across a broader kinase panel;
3. appropriately controlled comparisons separating fusion-specific potency from ABL-domain inhibition.

Accordingly, there is **no supported claim here that imatinib is more biochemically potent against BCR–ABL1 than wild-type ABL**, and no quantitative kinome selectivity profile. The direct co-structure establishes a binding pose, not selectivity. Likewise, any cellular preference in BCR–ABL1-dependent cells could arise from dependency, pathway context, drug accumulation, or inhibition kinetics and would not by itself demonstrate fusion-specific biochemical potency.

## Conclusion

The evidence tiers must remain separate:

- **ABL–imatinib engagement:** supported by direct experimental structural measurement in the 1IEP mouse ABL kinase-domain complex.
- **Human BCR–ABL1 engagement and affinity:** not directly measured in this analysis.
- **DFG-out assignment:** plausible from the examined pose but not fully established by the executed geometric calculations.
- **Wild-type-versus-fusion potency and broader kinome selectivity:** unsupported because the necessary raw comparative measurements were not analyzed.
- **BCR–ABL1 as the causal driver of chronic-phase CML:** not independently evaluated here; patient-fusion evidence plus controlled perturbation and rescue remain required.