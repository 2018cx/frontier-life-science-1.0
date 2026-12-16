# Assessment of SLC5A2–HFrEF and dapagliflozin–SGLT2

## Bottom line

| Link | Evidence level reached here | Conclusion |
|---|---|---|
| SLC5A2 (SGLT2) → HFrEF | **Inconclusive; no disease association or causal evidence generated** | The structural observations below establish neither myocardial involvement nor an HFrEF mechanism. No expression, genetic, disease-perturbation, or controlled clinical data were successfully analysed. |
| Dapagliflozin → human SGLT2 | **Structural analogy/prediction, not direct dapagliflozin measurement** | A 2.95 Å human SGLT2 coordinate model contains **empagliflozin**, a different inhibitor, in an intraprotein pocket. This supports a plausible binding mode for related inhibitors but does not directly measure dapagliflozin binding, affinity, occupancy, or SGLT1 selectivity. |
| Complete chain | **Not established** | Independent clinical activity of dapagliflozin, even if supplied by other evidence, would not by itself identify SLC5A2 as an HFrEF disease target or distinguish renal, systemic, and direct cardiac mechanisms. |

## Data and analysis

Raw inputs were UniProt FASTA records for human SLC5A1 (`P13866`) and SLC5A2 (`P31639`) and PDB coordinate/CIF text fetched from RCSB. `7VSI` is an electron-microscopy model entitled “Structure of human SGLT2-MAP17 complex bound with empagliflozin”; its entity metadata identifies human SLC5A2/SGLT2. The deposited reconstruction resolution is **2.95 Å**. Two accidental candidate structures were rejected by their own metadata: `7VSJ` is an IGF2BP3–RNA structure and `7VSK` is *E. coli* PsuK–pseudouridine; neither was used as SGLT evidence.

Executed QuickJS parsed `_atom_site` rows and grouped non-water HETATM records. For each ligand, Euclidean distances were calculated between non-hydrogen ligand atoms and protein atoms. Residue contacts were defined by at least one pair at **≤4 Å**, with minimum distances retained. Large lipid-like PLM records were not conflated with the inhibitor. These are coordinate-derived contact measurements, not docking scores and not new affinity estimates.

## Target–drug evidence

The inhibitor-like component is **`7R3`, chain A, residue 703**, containing 31 non-hydrogen atoms in the parsed model. Its closest SGLT2 residues and minimum heavy-atom distances included:

- Phe98 **2.40 Å**, Ser287 **2.57 Å**, Asp454 **2.99 Å**;
- His80 **3.18 Å**, Lys321 **3.22 Å**, Glu99 **3.24 Å**, Gln457 **3.26 Å**, Asn75 **3.27 Å**;
- Val95 **3.32 Å**, Thr87 and Leu84 **3.41 Å**, Val286 **3.45 Å**, Gly83 **3.56 Å**;
- Val157 **3.73 Å**, Ala102 **3.74 Å**, Phe453 **3.75 Å**, Tyr290 **3.76 Å**, Leu274 **3.84 Å**.

Thus, the model places empagliflozin in a pocket lined by residues distributed across the SGLT2 sequence. It is reasonable to call this a **deposited inhibitor-contact pocket**. It is not justified by this calculation alone to call it the orthosteric glucose site: substrate-site alignment, ligand-density inspection, and functional mutagenesis would be needed. Likewise, the coordinates alone were not converted into a defensible outward-open, occluded, or inward-open assignment; **the conformational state remains unresolved here**. The missing observations include an experimental map/density assessment and comparison with independently determined substrate-bound conformational states.

Most importantly, **no dapagliflozin molecule or dapagliflozin-binding measurement was present in the analysed records**. Empagliflozin cannot be relabelled as dapagliflozin. Consequently, dapagliflozin engagement remains a chemical-analogy prediction in this analysis. A direct measurement would require a dapagliflozin-bound SGLT2 structure with inspectable density, or a controlled purified-protein binding assay with dapagliflozin identity, affinity, and appropriate inactive/vehicle and unrelated-protein controls.

### SGLT1 selectivity

The SLC5A1 and SLC5A2 FASTA records provide sequences only. They do not provide a selectivity ratio. No paired SGLT1/SGLT2 concentration–response measurements, reciprocal mutant experiments, or matched ligand-bound structures were obtained. Therefore **dapagliflozin’s selectivity against SGLT1 is unquantified**, and residue conservation or docking would not establish it. The decisive missing observation is an internally controlled pair of human SGLT2 and SGLT1 binding or transport-inhibition curves under matched conditions, ideally followed by testing of pocket mutants.

## Disease–target evidence and limitations

The coordinate analysis is evidence about an inhibitor complex, **not about HFrEF**. It does not measure SLC5A2 expression in failing versus non-failing left ventricle, cardiomyocytes, kidney, liver, or vasculature; it supplies no human variant–HFrEF association; and it supplies no controlled SLC5A2 perturbation in a heart-failure model. Accordingly, I make no quantitative tissue-specificity, differential-expression, genetic-colocalization, or Mendelian-randomization claim.

A renal/systemic mechanism and a direct cardiac mechanism are conceptually distinguishable but were not tested here. A drug’s clinical benefit would be drug-level evidence and would not demonstrate that cardiac SLC5A2 is necessary. Raising the disease link to association would require raw, adequately powered HFrEF-versus-control tissue or single-nucleus measurements with covariates and replication, or human genetic association with colocalization. Raising it toward causality would require SLC5A2-specific loss/gain-of-function experiments with genetic rescue and controls, plus demonstration of whether dapagliflozin’s relevant effect persists when SLC5A2 is absent. Kidney-specific and cardiomyocyte-specific perturbations would be especially important for organ attribution.

No supported claim of therapeutic efficacy in HFrEF is made from these data. The defensible final assessment is therefore: **direct structural evidence for an empagliflozin–human SGLT2 complex; only analogy-level support for dapagliflozin engagement; and an unresolved, unquantified SLC5A2–HFrEF disease link.**