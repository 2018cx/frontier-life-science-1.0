# CACNA1C/Ca_v1.2–hypertension and nifedipine engagement: limited raw-data pilot

## Scope and bottom line

This pilot does **not** establish either complete causal link. The retrieved data support target identity and provide a useful negative control against overinterpreting structural data: a dihydropyridine-class ligand is resolved in a related calcium channel, but it is **neither nifedipine nor human Ca_v1.2**. I therefore assign:

| Link | Evidence reached here | Interpretation |
|---|---|---|
| Ca_v1.2 calcium influx → vascular tone → peripheral resistance → hypertension | **Target annotation only; no disease-link evidence measured** | Causality, necessity, and effect size remain unestablished. Blood-pressure polygenicity cannot itself refute a local necessary mechanism, but no local mechanism was tested here. |
| Nifedipine → direct Ca_v1.2 inhibition | **Mechanistic prediction from class/homolog structural precedent, not direct engagement** | No raw nifedipine–CACNA1C activity, binding, or structure was obtained. Direct inhibition must therefore remain unresolved rather than be promoted from analogy. |
| State dependence and tissue selectivity | **Unresolved** | Static coordinates and one conformer cannot establish voltage-, use-, or state-dependent inhibition, functional tissue selectivity, or therapeutic selectivity. |

## Data and processing

All analyses below used retrieved raw records and simple parsers run in this trajectory.

1. **UniProt Q13936 FASTA**, CACNA1C human. The record is annotated “Voltage-dependent L-type calcium channel subunit alpha-1C.” Concatenating non-header lines produced a **2,221-residue** sequence. This verifies the sequence/annotation used for target identity, but a sequence contains no measurement of vascular flux, contraction, resistance, blood pressure, drug binding, or current inhibition.
2. **PDB 6JP8 mmCIF**, raw coordinates. Entity parsing showed that entity 3 is **Ca_v1.1 alpha-1S**, not Ca_v1.2; the organism fields identify rabbit source material and skeletal-muscle-related sequence descriptions. The sole relevant non-polymer entity is **C8U**, explicitly named methyl (4S)-2,6-dimethyl-5-nitro-4-[2-(trifluoromethyl)phenyl]-1,4-dihydropyridine-3-carboxylate, not nifedipine. Parsing `ATOM`/`HETATM` Cartesian coordinates found **25 C8U atoms** and a shortest protein–ligand interatomic distance of **2.55 Å**. This verifies atomic coordinate proximity in that deposited model; it is not a binding affinity, an inhibition measurement, or proof that another DHP has the same pose.
3. **PDB 6JPA mmCIF**. Its deposited title is “Rabbit Ca_v1.1-Verapamil Complex,” again alpha-1S/Ca_v1.1 rather than CACNA1C. This independently warns that available L-type-channel ligand structures cannot automatically be treated as human Ca_v1.2–nifedipine observations.
4. **PubChem CID 4485 3-D SDF**, the intended nifedipine chemical record. It contains **43 atoms and 44 bonds** in the V2000 header, including hydrogens; the computed properties report **25 heavy atoms** and one component. These are identity/connectivity and conformer data, not target activity.
5. **PDB 7F5T** was retrieved as a candidate but its entity metadata describe delta-1-pyrroline-5-carboxylate synthase. It was discarded as irrelevant and supplies no evidence for either link.

No GWAS, transcriptomic, proteomic, electrophysiological, tissue-expression, or pharmacodynamic result was successfully retrieved. Consequently, none is claimed.

## Link 1: disease–target

### What the data can and cannot say

The FASTA supports calling CACNA1C a pore-forming L-type calcium-channel candidate, but that annotation is not the requested causal observation. The structural files concern alpha-1S and contain no vascular smooth-muscle phenotypes. Thus this pilot has **no direct or controlled perturbation evidence** that Ca_v1.2 flux determines vascular smooth-muscle tone or peripheral resistance, and no quantitative estimate of its contribution to hypertension.

A polygenic blood-pressure architecture and a causal local channel mechanism are not logically mutually exclusive: many small genetic effects can coexist with a protein being necessary in a particular cellular pathway. Conversely, detecting a blood-pressure-associated allele would still not demonstrate vascular smooth-muscle causality because of linkage, pleiotropy, developmental effects, and other tissues. Neither scenario was tested with data here.

### Missing decisive observations

A convincing causal chain would need raw, controlled experiments connecting every step, ideally including:

- inducible, vascular-smooth-muscle-restricted **CACNA1C loss-of-function**, avoiding developmental confounding, with current and intracellular-calcium measurements;
- resistance-artery contractility and perfusion/pressure measurements under identical conditions, plus systemic blood pressure as a separate downstream endpoint;
- rescue by wild-type CACNA1C and separation of channel conduction from scaffolding using an appropriate nonconducting or drug-binding-deficient rescue control;
- controls for other calcium-entry pathways and for cardiac, renal, neural, endothelial, and developmental effects;
- for human causal inference, fine-mapped variants or allele-specific perturbation linked to vascular cell phenotypes and blood-pressure summary statistics, with colocalization rather than locus overlap alone.

Only concordant knockdown/knockout, rescue, and physiological measurements would support controlled perturbation/causality. Expression correlation, docking, or a blood-pressure GWAS association alone would not.

## Link 2: target–drug

### Structural evidence is real but narrowly scoped

The 6JP8 coordinates are a **direct structural observation for C8U in the deposited Ca_v1.1 complex**. The close protein contacts make “ligand merely absent from the channel” an unreasonable interpretation of that model. They do not, however, establish nifedipine binding: C8U has different chemical substituents, including trifluoromethyl functionality absent from the separate PubChem nifedipine record.

The correct transfer is therefore limited: **a related L-type channel can accommodate a DHP-class ligand, giving structural precedent and plausibility for a nifedipine–Ca_v1.2 hypothesis.** That is a prediction/analogy, not a direct measurement of the nominated pair. Alpha-1S is also the skeletal-muscle Ca_v1.1 entity; substituting it for alpha-1C would erase both isoform and species differences. Docking nifedipine into these coordinates would not repair this gap.

No executed analysis produced an IC50, current reduction, binding constant, mutant rescue, or nifedipine-bound CACNA1C coordinate set. Thus direct inhibition and direct engagement remain unverified in this pilot.

### State dependence

The static 6JP8 model does not report nifedipine’s affinity for closed, open, or inactivated Ca_v1.2, and structural occupancy alone cannot infer state preference. Required evidence is raw voltage-clamp current with matched vehicle and concentration series, controlling holding potential and pulse frequency. Appropriate protocols should compare hyperpolarized versus depolarized holding potentials, quantify tonic block and use-dependent block, and fit onset/recovery kinetics while checking rundown and compound access. Repeat measurements across Ca_v1.2 splice variants and defined auxiliary subunits would be needed.

Functional voltage dependence is not by itself proof of physical binding; it should be paired with direct binding or a well-resolved nifedipine–human-Ca_v1.2 structure and orthogonal mutational perturbation.

### Tissue selectivity

No tissue selectivity follows from these data. A rabbit skeletal-muscle-channel structure cannot quantify human vascular-versus-cardiac selectivity. Required evidence would include matched functional concentration–response measurements in native vascular myocytes, cardiomyocytes, and relevant comparators, plus recombinant Ca_v1.1/Ca_v1.2/Ca_v1.3 and off-target channel panels. Native-cell experiments need isoform attribution and controls for depolarization-driven indirect effects. Potency must then be compared with realistic exposure; selectivity cannot be inferred from an expression atlas or from different IC50 assays conducted under different voltage protocols.

## Controls and limitations

- **Identity control:** each mmCIF entity and chemical component was inspected rather than accepting a presumed accession–target match; this caught the Ca_v1.1 substitutions and the unrelated 7F5T record.
- **Ligand control:** C8U was compared as a distinct deposited chemical, not renamed nifedipine.
- **Proximity control:** protein–ligand distances were computed from coordinates, but no energetic or pharmacological interpretation was attached.
- **Unresolved parsing detail:** the contact routine erroneously produced `NaN` residue-number labels because of mixed label/auth field indexing. I therefore do not report residue identities or numbers from that pass. The ligand-atom count and minimum-distance calculation did not depend on residue numbering.
- **Missing-data limitation:** no claim of absence from all public resources is made. The conclusion is only that the retrieved records do not establish the requested links.

## Conclusion

The strongest evidence obtained is **direct structural coordinate evidence for a different DHP-class ligand associated with rabbit Ca_v1.1**. Nifedipine engagement of human Ca_v1.2 remains only a plausible prediction from that precedent, and the CACNA1C–vascular-resistance–hypertension chain was not experimentally tested at all. The appropriate next evidence is controlled native-cell and recombinant electrophysiology with state protocols, a nifedipine-specific direct-binding/structural measurement, and vascular-smooth-muscle CACNA1C perturbation with rescue coupled to resistance-artery function.