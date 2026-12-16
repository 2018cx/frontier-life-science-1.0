# TTR in ATTR cardiomyopathy and tafamidis engagement

## Scope and bottom line

The executed analysis supports a **narrow target–drug claim**: the deposited 3TCT crystallographic coordinate model contains tafamidis (component **3MI**) in repeated, geometrically consistent contact with human transthyretin. This is **direct structural measurement at the coordinate-model level**, not a docking prediction.

The analysis does **not** establish that tafamidis kinetically stabilizes the TTR tetramer, that pathogenic variants accelerate dissociation, or that wild-type TTR ageing causes myocardial amyloid deposition. Those experiments require matched perturbation and disease-tissue controls that were not available in the fetched data. Thus, the full causal chain is **not established here**. No publication title or curated mechanism statement was used to fill these gaps.

## Data and processing

- **UniProt P02766 FASTA:** confirmed the sequence record used for TTR (`TTHY_HUMAN`, gene `TTR`).
- **PDB 3TCT, PDB and mmCIF formats:** used for protein/ligand coordinates, sequence-reference metadata, chemical-component information, and assembly annotations.
- **PubChem CID 5320130 SDF:** attempted as an independent chemical-structure check; it did not provide a clean corroborating comparison in this run.
- **PDB 4IIJ:** excluded because its header identifies an unrelated tubulin–stathmin–TTL complex.
- **PDB 1GKO:** its header identifies an engineered TTR monomer, but no measurements from this deposit were reanalysed. Its title alone was not treated as evidence for amyloidogenesis.
- **PDB 1F41 and 6SDZ:** fetched but not processed before the reporting cutoff; they contribute no claims or numbers.

A QuickJS parser read fixed-column PDB `ATOM`/`HETATM` records from the first model, retained heavy protein atoms, and grouped 3MI by chain and alternate-location identifier. Euclidean ligand–protein distances were calculated from the deposited coordinates; contacts below **4.5 Å** were retained. Distance calculations identify geometric proximity only. No docking, molecular dynamics, binding-energy calculation, electron-density reconstruction, or tetramer-dissociation simulation was performed.

## Target–drug: physical engagement

### Coordinate and chemical observations

3TCT maps its polymer to `TTHY_HUMAN`/P02766. In the parsed model, chain A contained **115 observed residues** spanning author residue numbers **11–125**, and chain B contained **114 residues** spanning **11–124**. A simplistic comparison against the entire UniProt segment beginning at residue 21 failed because the crystallographically observed construct is truncated; it should not be misread as evidence that the protein is not TTR.

The mmCIF chemical-component record identifies **3MI** as tafamidis, with systematic name 2-(3,5-dichlorophenyl)-1,3-benzoxazole-6-carboxylic acid and formula **C14H7Cl2NO3**. Each 3MI coordinate set contained **20 atoms**, with elements C, N, O and Cl. Two chain-associated ligand instances—one on A and one on B—each had A/B alternate coordinate sets, giving **80 ligand-coordinate records** altogether. These are alternate crystallographic representations, not four independent ligand-binding experiments.

The five closest protein residues in each representation were:

| Ligand representation | Five closest heavy-atom contacts, distance in Å |
|---|---|
| A, alternate A | SER117 3.229; ALA108 3.439; LEU17 3.604; THR118 3.676; LEU110 3.804 |
| A, alternate B | SER117 3.266; LEU17 3.467; ALA108 3.561; THR118 3.676; THR119 3.759 |
| B, alternate A | SER117 3.369; LEU17 3.418; ALA108 3.557; LYS15 3.596; THR118 3.600 |
| B, alternate B | SER117 3.337; ALA108 3.404; LEU17 3.582; THR118 3.614; LEU110 3.716 |

SER117 was the closest residue in all four representations. ALA108, LEU17, THR118, LEU110 and THR119 recur across the contact sets. Mean recorded ligand temperature factors were **18.0** for either A-chain alternate set and **16.5** for either B-chain set. This is evidence of internal geometric consistency within one deposit, **not independent experimental replication**.

### Assessment

**Strength: direct structural measurement, with qualification.** The coordinate model is strong evidence that tafamidis can occupy defined sites on TTR in this crystal complex. It is not an affinity measurement, does not establish selectivity, and does not by itself demonstrate binding in myocardium or under physiological solution conditions.

Limitations and alternative explanations are material: the ligand has alternate conformations, occupancies were not reliably recovered by my parser, and no electron-density maps or structure factors were examined. Crystal packing can influence quaternary assemblies and ligand poses. No apo structure, unrelated-protein control, inactive analogue, competition experiment, or orthogonal solution-binding assay was analysed.

The attempted PubChem check also remains unresolved: the returned SDF identified CID 5320130 but its counts line reported **72 atoms and 76 bonds**, whereas the deposited 3MI coordinate sets each contain 20 heavy atoms. I did not compute a graph isomorphism or establish why these records differ. Consequently, I do **not** claim independent PubChem confirmation of chemical identity. This is a limitation of the identity control, not proof that either record is wrong.

## Target–drug: stabilization of the disease-relevant tetramer

The 3TCT mmCIF assembly record is annotated **“tetrameric,” oligomeric count 4**, with method detail **PISA** and assembly generation using operations **1,2**. This is a deposited biological-assembly annotation. My analysis did not apply the symmetry operations and verify all four monomer–monomer interfaces from generated atomic coordinates.

Accordingly, the structure is compatible with tafamidis binding to a tetrameric TTR assembly, but a ligand-bound tetrameric endpoint does not show that the ligand **prevents dissociation**. A snapshot cannot supply a dissociation rate, a change in rate, or a counterfactual apo outcome.

**Strength: structural compatibility/prediction only—not perturbation with controls.** No stabilization effect size is reported.

The necessary evidence would be matched apo and tafamidis-treated TTR, including pathogenic variants, with dose–response dissociation kinetics under identical stress conditions. Native-state measurements should be paired with aggregation/fibril readouts and include inactive analogues, unrelated proteins and a competition/rescue condition. Orthogonal tetramer measurements such as native electrophoresis plus mass photometry, SEC-MALS or analytical ultracentrifugation would reduce dependence on one assay. Myocardial engagement would separately require tissue or a validated physiologically relevant biomarker, not merely