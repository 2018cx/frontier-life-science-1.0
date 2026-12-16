# Evidence audit: PTGS1/PTGS2, acute pain and fever, and ibuprofen

## Scope and overall result

The two links do **not** have the same evidence strength:

1. **Disease–target:** the executed analysis provides **no pain- or fever-phenotype evidence** for the proposed prostaglandin/cyclooxygenase mechanism. Structural substrate accommodation is mechanistic context, not evidence of nociceptor sensitisation or a hypothalamic set-point shift.
2. **Target–drug:** atomic coordinates provide **direct measurements of ibuprofen–protein binding in crystallo** to both COX-1 and COX-2 orthologues. This independently supports dual-isoform engagement, but **does not itself measure catalytic inhibition, potency, or isoform selectivity in solution**.

Consequently, the complete causal chain is not established by these data.

## Raw data and processing

I fetched and parsed fixed-column PDB coordinates directly:

| Entry | Raw-data identity | Relevant content |
|---|---|---|
| [4PH9](https://files.rcsb.org/download/4PH9.pdb) | Mouse prostaglandin G/H synthase 2, UniProt cross-reference Q05769, 1.81 Å | Two modeled ibuprofen molecules, chains A and B; heme also present |
| [1EQG](https://files.rcsb.org/download/1EQG.pdb) | Sheep prostaglandin H2 synthase-1, UniProt cross-reference P05979, 2.61 Å | Two modeled ibuprofen molecules, chains A and B |
| [1DIY](https://files.rcsb.org/download/1DIY.pdb) | Sheep PGHS-1, 3.00 Å | Arachidonic acid (`ACD`) in chain A; used as a substrate-pocket comparator |
| [1PTH](https://files.rcsb.org/download/1PTH.pdb) | Sheep PGHS with modified Ser530 and salicylate | Checked as a comparator; it did not contribute ibuprofen-binding evidence |

I also fetched the human P23219 FASTA record; its header identifies `GN=PTGS1`. No numerical human/animal conservation claim was made from this record.

JavaScript analyses are saved under `/app/analysis`. The parser selected `ATOM` and `HETATM` records, identified ligands from residue names, checked covalent graphs, and calculated Euclidean protein–ligand atom distances from the coordinates. I did not dock ibuprofen or use a precomputed target/activity table. Each 4PH9 and 1EQG ibuprofen molecule had 15 modeled non-hydrogen atoms consistent with the deposited `C13 H18 O2` graph. Ligand names or entry titles alone were not treated as evidence; the contact measurements below came from the coordinates.

An attempted compressed GEO matrix was outside the supported raw-text formats, so no expression or disease-series measurements entered the analysis. An attempted stereochemical calculation selected a carboxyl carbon incorrectly; its output was discarded, and no ibuprofen enantiomer assignment is made.

## Link 1: cyclooxygenase/prostaglandin synthesis → nociceptor sensitisation and fever set-point

### Evidence obtained

The 1DIY coordinates directly show arachidonic acid accommodated in the sheep COX-1 pocket. In my chain-A calculation:

- Arg120 NH1–substrate O1: **2.36 Å**
- Tyr355 OH–substrate O1: **3.09 Å**
- Tyr385 OH–substrate C13: **2.84 Å**
- Ser530 OG–substrate C13: **2.73 Å**

Additional contacts included Val349, Leu352, Phe381, Trp387, Ile523, Gly526, Ala527 and Met522. This is direct structural evidence for **substrate accommodation in that crystalline complex**. It is not a measurement of substrate turnover, PGH2/PGE2 production, or downstream physiology.

### Evidence against or missing

None of the fetched coordinate files contains:

- nociceptor firing, sensitisation, pain behavior, or clinical pain measurements;
- hypothalamic neuronal activity, body-temperature trajectories, or thermoregulatory set-point measurements;
- prostaglandin concentrations or synthesis flux paired with either phenotype;
- PTGS1- or PTGS2-specific perturbations, controls, or rescue experiments.

Thus these observations do not even establish a disease association, let alone causality. Calling the disease–target link “causal” from the enzyme names or an active-site substrate complex would be unsupported.

**Evidence strength:** structural/mechanistic plausibility only; **no association, perturbation, or causal evidence was generated for acute pain or fever**.

### What would establish the link

Pain and fever require separate controlled perturbation experiments. At minimum, each should measure a prostanoid such as PGE2/PGH2 alongside the phenotype, independently perturb PTGS1 and PTGS2, and include vehicle/wild-type and non-target controls. A useful pain experiment would combine neuronal sensitisation/firing and pain behavior; a fever experiment would combine hypothalamic measurements with temperature and a demonstrated set-point change. Genetic or otherwise target-validated perturbation followed by prostanoid add-back/rescue would be needed for a strong causal claim. Simply observing prostaglandin elevation during pain or fever would remain association.

## Link 2: ibuprofen → COX-1/COX-2 engagement, inhibition and selectivity

### Direct binding measurements

**COX-2, 4PH9:** ibuprofen was modeled in both protein chains. In chain A, Tyr356 OH–IBP O2 was **2.42 Å** and Arg121 NE–IBP O1 was **2.97 Å**. In chain B, the corresponding closest contacts were Tyr356 OH–IBP O1 **2.44 Å** and Arg121 NH2–IBP O1 **2.71 Å**. Other measured pocket contacts included Val350, Ser531, Ala528, Gly527, Leu532, Val117, Met523, Val524, Trp388, Leu360 and Leu353.

**COX-1, 1EQG:** again, ibuprofen was modeled in both chains. In chain A, Tyr355 OH–IBP O1 was **2.78 Å** and Arg120 NE–IBP O2 was **2.83 Å**; in chain B, Tyr355 OH–IBP O1 was **2.65 Å** and Arg120 NH2–IBP O1 was **2.70 Å**.

These are direct coordinate-based binding observations, independent across the two deposited complexes and repeated across their two protein chains. They are not docking scores or inferred drug–target relationships.

### Comparison with the substrate pocket

The same sheep COX-1 residue frame allows a meaningful comparison with 1DIY. Ibuprofen in 1EQG chain A contacted Arg120 at **2.83 Å** and Tyr355 at **2.78 Å**, the two carboxylate-region residues also closely contacted by arachidonic acid. It additionally contacted Val349 (**3.51 Å**), Ala527 (**3.40 Å**), Ile523 (**3.71 Å**) and Met522 (**3.63 Å**). This supports a **shared active-site recognition region** and makes substrate-competitive inhibition structurally plausible.

However, no experiment here measured enzyme rate before and after ibuprofen addition. Occupancy—even at the substrate site—is not a kinetic inhibition constant. Therefore:

- **Binding/engagement:** direct measurement in crystallo, with convergence across two entries and both chains.
- **Catalytic inhibition:** mechanistic prediction from active-site occupancy, not direct measurement.
- **Cellular or human in-vivo target engagement:** not measured.

### Isoform selectivity

The data support **observed binding to both isoforms**, not binding to only one. They do not support a numerical selectivity ratio or equal potency: different species, resolutions, constructs and crystallisation conditions preclude deriving relative affinity from contact distances or ligand-atom counts. Crystal binding can also differ from engagement at physiological concentrations.

Accordingly, “nonselective inhibitor” would be too strong as an unqualified pharmacological conclusion from this run. The defensible statement is **dual-isoform crystallographic engagement, with inhibition and comparative potency still unmeasured**. A same-assay dose–response study using matched active human COX-1 and COX-2 preparations, substrate-concentration controls, and orthogonal binding measurements would be required to establish direct reversible inhibition and calculate selectivity. Enantiomer-resolved testing would additionally be needed for stereochemical potency claims.

## Conclusion

The strongest link is **ibuprofen directly engages both cyclooxygenase isoforms in the experimentally determined complexes**. The substrate comparator strengthens the hypothesis that this engagement can obstruct the catalytic pocket, but inhibition remains unmeasured here. The proposed causal route from prostaglandin synthesis through nociceptor sensitisation and hypothalamic set-point change to acute pain and fever is **not demonstrated by the available raw measurements**. No part of this analysis justifies upgrading structural plausibility to clinical causality or inferring isoform potency selectivity from the structures.