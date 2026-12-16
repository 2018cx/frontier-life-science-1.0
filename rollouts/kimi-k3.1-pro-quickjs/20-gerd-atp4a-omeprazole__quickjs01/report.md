# Gastric H+/K+-ATPase, acid-related disease, and omeprazole: a limited raw-data pilot

## Executive conclusion

I could reconstruct a **conserved gastric ATPase structural platform and a direct ligand-binding positive control**, but not the requested physiological causal chain.

| Link | Strongest supported classification in this analysis | Conclusion |
|---|---|---|
| Gastric H+/K+-ATPase → terminal acid secretion in PUD/GERD | **Structural/sequence-based prediction only** | The data are compatible with a conserved ATPase catalytic machine, but do not measure acid secretion, establish that it is the terminal common step after histamine/gastrin/acetylcholine signaling, or show disease modification. The terminal-step and acid-suppression claims therefore remain untested here. |
| Omeprazole → direct gastric H+/K+-ATPase inhibition → acid suppression | **Not demonstrated; chemical/structural hypothesis only** | The omeprazole input verifies its molecular graph, including a sulfoxide, but provides no target measurement. The pump structure contains **vonoprazan, not omeprazole**. It cannot establish omeprazole binding, covalent modification, enzyme inhibition, or reduced gastric acid. |

The positive control is important: it shows that the selected structural system can yield direct target-engagement evidence, while also exposing precisely what is missing for omeprazole.

## Data and executed analysis

All inputs were raw coordinate, sequence, or molecular-structure records; no curated target/mechanism resource or literature conclusion was used.

1. **RCSB PDB 5YLU**, 2.80 Å X-ray coordinates. The record describes pig ATP4A/ATP4B expressed in human HEK293S GNT1− cells. I parsed the fixed-column PDB coordinates and SEQRES records directly. It contains ATP4A/ATP4B, vonoprazan (`HKT`), BeF3−, Mg2+, lipids/detergent, carbohydrate, and water.
2. **UniProt FASTA**: human ATP4A (`P20648`, 1,035 aa) and ATP4B (`P51164`, 291 aa). I used simple global sequence alignment (match +2, mismatch −1, gap −2), followed by direct parsing of the catalytic motif.
3. **PubChem CID 4594**, omeprazole 3-D SDF. I parsed the V2000 atom and bond blocks rather than relying on a name or pharmacology annotation.

The JavaScript analyses and raw returned records are saved under `/app/analysis/` by the execution environment. Numerical statements below are outputs of those executions.

### Sequence and structural measurements

- Pig ATP4A SEQRES length was 1,034 aa; the global alignment to human ATP4A had **1,015 identities over 1,035 aligned columns (98.1%)**.
- Pig ATP4B SEQRES length was 289 aa; its alignment to human ATP4B had **248 identities over 291 aligned columns (85.2%)**.
- Human ATP4A contains the catalytic `DKTG` motif beginning at residue 387 (`DKTGTLTQNRMT`).
- In 5YLU, Be is **1.72 Å from Asp385 OD2**; Mg is **1.62 Å from Asp726 OD2** and **2.76 Å from Asp385 OD1**. These are direct coordinate observations consistent with a configured phosphoryl-transfer/ATPase active site. They are not measurements of proton flux.

### Ligand positive control: vonoprazan, not omeprazole

I calculated all protein heavy-atom distances to the 24 vonoprazan atoms. Close contacts included:

- Ala339 O–vonoprazan NAK: **2.73 Å**
- Glu343 OE2–CBB: **3.05 Å**
- Val341 O–CBB: **3.07 Å**
- Ala335 O–OAD: **3.26 Å**
- Leu811 O–CAY: **3.28 Å**
- Tyr799 CD1–CAT: **3.32 Å**

Cys813 SG had a minimum distance of **3.39 Å** to a vonoprazan atom; the next closest cysteine SG examined was Cys120 at **4.91 Å**. This independently verifies a well-defined ligand contact site in the deposited complex. It is **direct structural measurement for vonoprazan engagement**, not docking and not an omeprazole result. PDB residue numbers are reported as observed; I did not assume that every pig-structure number equals the human sequence number.

### What the omeprazole SDF actually establishes

The parsed heavy-atom/hydrogen record contains **C17 H19 N3 O3 S**. Its sole sulfur is bonded by one double bond to oxygen and single bonds to two carbons, i.e. the supplied administered structure contains a **sulfoxide**. There are **zero S–S bonds** in this input.

This verifies molecular identity and rules out treating the administered SDF itself as an already formed sulfur–cysteine disulfide adduct. It does **not** measure acid-dependent activation, reaction with an ATP4A cysteine, affinity, stoichiometry, inhibition, or kinetics. The nearby cysteine in the **vonoprazan** structure is hypothesis-generating only; assigning omeprazole engagement to that cysteine from these data would be unsupported.

## Link 1: disease–target and the proposed terminal common step

### Evidence compatible with the hypothesis

The strong ATP4A conservation, ATP4B conservation, assembled alpha/beta complex, and occupied catalytic region support a structurally credible human gastric ATPase target. The vonoprazan complex independently demonstrates that this molecular platform can accommodate a drug-like ligand at a defined site.

### Why this is not causal physiological evidence

None of these records measures:

- H+ transport or ATP-driven proton pumping;
- gastric acid output before or after ATP4A/ATP4B perturbation;
- convergence of histamine, gastrin, and acetylcholine signaling onto this pump;
- whether receptor-level interventions fail to suppress acid when the pump is disabled;
- patient-level target variation, PUD/GERD outcomes, or therapeutic response.

Conservation and catalytic architecture do not, by themselves, prove that this is the **terminal obligatory step** in a tissue signaling network. They also do not establish how much acid contributes to every PUD or GERD case. Thus this link remains a **prediction**, not “perturbation with controls,” “causal,” or “independent convergence.”

### Observation needed

A decisive experiment would measure gastric acid flux/output in gastric glands or a suitable in-vivo preparation after selective ATP4A loss or inhibition, with vehicle, inactive-compound/target-engagement controls, and rescue by perturbation-resistant ATP4A where feasible. Histamine, gastrin, and acetylcholine should each be applied before and after pump perturbation. Terminal-common-step logic requires acid secretion induced by all three stimuli to collapse under pump loss, with appropriate viability and receptor-signaling controls. Disease relevance additionally needs controlled clinical acid/outcome measurements or suitable patient cohorts; acid suppression alone would not prove benefit in every ulcer or GERD phenotype.

## Link 2: omeprazole–target engagement and acid suppression

### Evidence for and against

- **For molecular plausibility:** the target is structurally ligandable, as directly shown by vonoprazan; omeprazole’s supplied chemical graph is well defined and contains an oxidizable/reactive sulfur center rather than a preformed disulfide.
- **Against treating this as proof:** there is no omeprazole in 5YLU, no omeprazole–pump distance measurement, no activated metabolite in the input, no covalent adduct, and no functional assay. A contact made by a different chemotype cannot be transferred to omeprazole. The SDF alone also cannot establish behavior at physiological pH, in acid compartments, or in membranes.

Accordingly, **direct inhibition under physiologically relevant conditions was not established**, and the proposed explanation of acid suppression was not tested. This is weaker than binding evidence, much weaker than controlled enzyme perturbation, and does not constitute a causal link to clinical acid suppression.

### Observation needed

The minimum direct target evidence would combine:

1. ATP4A/ATP4B ATP-hydrolysis or H+-transport measurements across omeprazole concentrations, including matched vehicle, an inactive analogue, and an independently acting control;
2. physiologically relevant pH/activation conditions, time dependence, and demonstration that activated omeprazole rather than only generic acid exposure accounts for the effect;
3. target engagement in the same preparation, ideally intact-pump mass spectrometry or residue-mapped peptide mass spectrometry showing the omeprazole-derived adduct, with Cys→nonreactive controls and engagement/competition measurements;
4. rescue of activity by washout where reversible, or by target re-expression/adduct-site mutation where covalent, followed by acid-output measurements.

An omeprazole-bound coordinate structure would strengthen engagement evidence, but alone still would not demonstrate physiological inhibition or clinical acid suppression.

## Overall assessment and uncertainty

This pilot provides **direct measurement only for the deposited vonoprazan structural complex and for the input chemical/sequence features**. It does not promote those observations into an omeprazole mechanism. The biologically familiar acid-pump model remains plausible, but within the executed evidence both requested full links are incomplete: Link 1 lacks controlled acid-flux and pathway-convergence perturbation; Link 2 lacks any omeprazole-specific binding or inhibition observation. No docking was performed, no binding affinity was inferred, and no disease association or clinical benefit is claimed from conservation.