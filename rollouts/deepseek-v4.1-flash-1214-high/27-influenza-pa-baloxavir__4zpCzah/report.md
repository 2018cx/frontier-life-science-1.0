# Influenza PA endonuclease as a target and baloxavir engagement

## Conclusions

The two links have very different strength.

**Disease to target.** The N-terminal influenza PA endonuclease is strongly supported as a conserved, catalytically configured target across influenza A and B viruses. The evidence reaches **independent sequence and structural convergence**: a large sequence sample supports a highly constrained metal-binding apparatus despite substantial divergence elsewhere in the domain, and direct X-ray structures from both virus types place the same residues around two manganese ions. This is evidence for a conserved functional site. It is **not a direct demonstration that PA is essential during infection**. None of the public measurements analyzed here removes, silences, or catalytically disables PA in a full infection system with a rescued control. Sequence conservation can measure constraint; it cannot distinguish indispensability from other forms of strong selective constraint.

**Target to drug.** There is **strong direct structural measurement of molecular engagement** by baloxavir acid. A PubChem structure and the ligand deposited in the protein structures are the identical connected and stereochemical molecular graph. Nine influenza PA crystal structures, spanning influenza A and B, contain this ligand at full modeled heavy-atom occupancy in the endonuclease pocket. The ligand chelates two manganese ions, buries most of its surface, and makes a recurring set of catalytic and pocket contacts. This establishes the bound pose and interaction geometry directly; it does not measure an equilibrium affinity constant. Co-occupancy in a crystal also does not establish antiviral potency or how much a variant reduces potency. Published treatment history was not used, and the sequence records analyzed here have no treatment metadata, so **treatment-emergence is not established by this analysis**.

| Link | Strongest conclusion supported | Evidence level | Important missing observation |
|---|---|---|---|
| Influenza infection → PA endonuclease target | A conserved catalytic site is present across A and B and has the same measured metal-binding geometry | Strong association plus independent structural convergence | Viral loss-of-function or catalytic-disabling perturbation with wild-type rescue and controls |
| PA endonuclease → baloxavir | Baloxavir acid directly occupies and chelates the active site in nine co-complex structures | Direct structural measurement | Quantitative binding/kinetics and variant-resolved antiviral potency |
| Variant sensitivity | I38T, A36V, and E119D co-complex structures exist; E119D removes an observed contact and metal ligand | Direct local structural comparison | Paired pre/post-treatment samples, affinity or enzymatic activity, and phenotype for the same variants |

## Data and processing

I used PubChem name and property records for baloxavir, baloxavir acid, and baloxavir marboxil; the RCSB Protein Data Bank search and downloaded coordinate files; UniProt reference sequences C3W5S0 (influenza A PA) and Q5V8Z9 (influenza B PA); and protein records retrieved from NCBI Entrez `protein` with the queries `"Influenza A virus"[Organism] AND "polymerase acidic protein"[Title]` and the corresponding influenza B query. No abstract, mechanism database, curated association, or review supplied a result used below.

For chemical identity, RDKit parsed the PubChem SMILES and the ideal-coordinate SDF for PDB chemical component E4Z. I compared canonical isomeric graphs. The PubChem record returned for both “baloxavir” and “baloxavir acid” is CID 124081876, formula C24H19F2N3O4S, RDKit molecular weight 483.50 Da. Marboxil is CID 124081896, C27H23F2N3O7S, 571.56 Da. E4Z is C24H19F2N3O4S and its canonical isomeric graph matches CID 124081876 exactly and does not match marboxil. Thus the observations below concern the acid represented in PDB, rather than assuming that a drug-name match means chemical identity.

A full-text RCSB query for “baloxavir” returned 15 entries. Downloading the entries showed E4Z in 13; I retained the nine influenza PA structures and excluded four E4Z structures from other virus families. The nine retained entries are 6FS6, 6FS7, 6FS8, 6FS9, 7K0W, 7KAF, 7KBC, 8T5V, and 8T5W. Their PDB metadata reports resolutions from 1.65 to 2.29 Å. Some are engineered N-terminal domain constructs, including a truncated loop in the 7K series; they are not structures of a full-length polymerase in an infected cell.

For each multi-chain crystal, I selected the protein chain associated with one complete ligand and did not count other copies in the asymmetric unit as independent observations. I calculated contacts as minimum distances between non-hydrogen ligand and protein atoms, using 4.0 Å for pocket membership. N/O/S pairs at 3.5 Å or less are reported only as short polar contacts compatible with hydrogen bonding; crystallographic coordinates without placed hydrogens do not establish donor/acceptor geometry. Metal contacts were measured at 3.2 Å or less for ligand N/O and 3.0 Å or less for protein N/O. Ligand burial used solvent-accessible surface areas for heavy atoms, a 1.4 Å probe, and a 100-point sphere approximation. The reported burial is the isolated ligand surface minus the ligand atoms' surface in the selected protein chain–ligand complex. This is an approximate geometric measure and was used across all structures consistently.

For sequence conservation, I kept records whose PA protein was 650–760 residues, removed exact duplicate sequences, aligned each unique sequence globally to its type-specific UniProt reference with BLOSUM62, gap opening −10, gap extension −0.5, and free end gaps, and required at least 98% reference coverage. This produced 1,483 length-qualified records, 910 unique influenza A proteins, and 894 covered influenza A proteins; influenza B produced 99 records, 31 unique proteins, and 31 covered proteins. The influenza A set includes multiple subtypes. These are convenient deposited-sequence samples, so percentages describe this analysis and are not population prevalence estimates.

## Disease–target evidence

The endonuclease domain (reference positions 1–197) is less sequence-conserved between types than the catalytic core. Mapping the A reference domain onto the B reference gave 84 identical residues among 197 A-domain positions (42.6%), with three B gaps on those positions. Within each type, the filtered median identity to the type reference was 97.5% for the A domain and 100% for the B domain. Low cross-type identity limits any claim that every pocket residue is invariant, but it also makes conservation of the catalytic positions informative: the ordinary sequence background is divergent.

The structural sites that directly bind the two manganese ions in these coordinates are H41, E80, D108, E119, and I120 (backbone oxygen for I120) in influenza A; the structural equivalents in influenza B are H41, E81, D109, E120, and V121 (backbone oxygen). The exact five-position combination occurs in 880/894 covered influenza A sequences (98.43%) and 30/31 influenza B sequences (96.77%). For influenza A individually, H41 is exact in 894/894, E80 in 893/894, D108 in 891/894, E119 in 891/894, and I120 in 887/894. The B exception at this apparatus is an E81D change in one sequence. Rare changes at these otherwise constrained positions are evidence against literal invariability; they do not supply their own replication phenotype.

The same arrangement appears in the independent crystal structures. Every retained structure contains two active-site manganese ions. Across the nine structures, 53 protein N/O–metal contacts are within 3.0 Å, at observed distances of 1.96–2.42 Å, from the residues above. This is a determined coordination shell rather than a sequence-derived motif. It provides structural convergence with the conservation result: A and B have different surrounding sequences and small numbering shifts, but the measured catalytic geometry is retained.

The drug-pocket rim is more variable. The four closed-pocket positions Y24, I38, Y130, and K134 in the A reference are jointly exact in 884/894 sequences; their B structural equivalents F24, I38, Y131, and K135 are jointly exact in 31/31. In the A sample, A36T occurred in 4 sequences, I38V in 4, and E119D in 1. I38T, a mutation present in several crystallographic variants analyzed below, was not present in those 894 deposited A proteins. Influenza B showed no variation at I38, F24, Y131, or K135 in its 31 covered sequences. These counts show that the contact rim tolerates some natural change and that engineered crystal variants must be treated separately from observed sequence variation.

What the disease-target evidence does not contain is intervention. A direct test of essentiality would require an influenza loss-of-function or catalytic-disable experiment, with wild-type restoration and suitable viability/proteolysis controls, in both A and B infection systems. A structural pocket and its conservation predict a useful target, but they do not substitute for that experiment. The supported level is therefore strong conserved-target convergence, without causal proof of essentiality.

## Target–drug evidence

The acid ligand is present in the same pocket in every retained structure. Each modeled ligand has all 34 non-hydrogen atoms at occupancy 1.0. Occupancy is a coordinate-model attribute, not a measured affinity, but the repeated placement of the complete molecule in electron-density-derived crystal models is direct structural evidence that the stated ligand is co-bound in that state.

The binding mode has two measured components:

1. **Metal chelation.** Across the 18 manganese ions in nine structures, each ion has two ligand oxygens within 3.2 Å. The 36 ligand–metal distances range from 1.91 to 2.49 Å. The ligand oxygens therefore occupy the same two-metal center as the protein residues that define the endonuclease active site. This repeated bidentate geometry is the strongest evidence that the ligand contacts the catalytic machinery directly, rather than merely occupying a nearby surface cavity.
2. **A closed pocket and polar/carbon contacts.** Each structure has 13–15 protein residues within 4.0 Å of a ligand heavy atom, with 5–10 short N/O/S–N/O/S pairs per structure before metal contacts are separately considered. Recurring contacts include H41, I38, E80/E81, D108/D109, E119/E120, I120/V121, K134/K135, and Y130/Y131 in A/B, together with Y24 in A or F24 in B and additional pocket-rim contacts such as A20/M20, Y24/F24, and neighboring hydrophobic residues. Contact counts and polar-pair cutoffs are geometry summaries; they are not free energies.

The ligand also fills the pocket: in the selected chain complexes, 68.5–74.3% of its isolated heavy-atom accessible surface is hidden by the protein across the nine structures (buried areas 405.7–449.5 Å²). Thus burial, direct chelation, and recurring catalytic/pocket contacts independently agree within the structural data. This supports a direct target–drug link and defines the pocket and residue contacts.

A co-complex structure measures the existence and geometry of a bound state. It does not by itself answer how tightly the ligand binds, how long it remains bound, or whether the same occupancy is reached at therapeutic concentrations. Those claims need biochemical affinity/kinetics and functional potency measurements, which were not reconstructed here.

## Variant structures and sensitivity

I aligned each WT/variant pair on binding-pocket Cα atoms within 5.5 Å of the ligand, excluding the changed residue positions from the fit, then calculated root-mean-square coordinate differences over the 34 matched ligand heavy atoms. The comparisons test whether the measured ligand pose itself changes.

| Pair | Change | Pocket-contact residues | Whole-ligand pose RMSD | Result |
|---|---:|---:|---:|---|
| 6FS6 → 6FS7 | I38T | 14 → 14 | 0.107 Å | Contact set retained; pose nearly unchanged |
| 7K0W → 7KAF | I38T | 14 → 14 | 0.238 Å | Contact set retained; pose nearly unchanged |
| 6FS8 → 6FS9 | I38T | 14 → 15 | 0.381 Å | Contact count increased across the 4 Å cutoff; pose remains similar |
| 7K0W → 8T5W | I38T in a separate construct | 14 → 14 | 0.298 Å | Contact set retained; largest atom shift 0.798 Å |
| 7K0W → 8T5V | A36V | 14 → 14 | 0.435 Å | Contact set retained; largest atom shift 1.19 Å |
| 7K0W → 7KBC | E119D | 14 → 13 | 0.264 Å | E119 is lost from the contact set; pose stays near the WT position |

The I38T structures show that threonine can still be at a ligand-contact distance and that the observed ligand pose is close to WT, including in both influenza types. That is structural compatibility. It is not evidence that I38T leaves affinity unchanged. In 6FS7, T38 is 3.70 Å from the nearest ligand heavy atom; across the two other A I38T structures the equivalent minimum is 3.66–3.86 Å. The carbon-valued WT I38 minimum is 3.60 Å in 6FS6 and 7K0W. Distance alone does not equate carbon and hydroxyl contacts because the chemical character has changed.

E119D provides the clearest local perturbation in these structures. In WT 7K0W, E119 is both within 2.71 Å of the ligand and contributes to the manganese coordination shell. In 7KBC, position 119 is absent from the ligand contacts, the contact count falls from 14 to 13, and the mutated residue is not observed as a manganese ligand under the same 3.0 Å criterion. The ligand still has a nearly unchanged pose and retains chelation by the remaining oxygens and protein residues. This directly shows sensitivity of the interaction network to that substitution, while leaving the affinity and replication consequences unmeasured.

The variant structures are explicitly engineered mutations in their PDB records. The sequence corpus contains naturally deposited A36T, I38V, and E119D examples, but lacks the I38T crystal mutation in the filtered A set. None of the sequence records carries treatment timing or treatment assignment. Consequently these analyses distinguish observed natural sequence variation from engineered structural variants; they do not identify a variant as treatment-emergent. A treatment-emergence claim would require paired treated and untreated or pre- and post-treatment viral sequences together with a demonstrated replication or drug-susceptibility phenotype.

## Record of artifacts

The principal inputs and calculations are under `/app/analysis`: raw downloaded JSON, SDF, FASTA, and PDB files are in `raw/`; machine-readable results are in `processed/sequence_conservation.json` and `processed/structural_metrics.json`; reproducible scripts are in `scripts/`; and command outputs are in `logs/`. The key scripts are `chemical_identity.py`, `sequence_analysis.py`, and `structure_analysis.py`.
