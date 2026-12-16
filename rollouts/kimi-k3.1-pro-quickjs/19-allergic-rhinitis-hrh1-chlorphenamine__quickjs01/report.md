# HRH1–allergic rhinitis and chlorphenamine engagement

## Bottom line

The retrieved raw data establish the molecular identity of human HRH1 and provide a **direct experimental engagement measurement for doxepin bound to an engineered human H1-receptor construct**. They do **not** directly measure chlorphenamine binding, functional antagonism, clinically relevant exposure, or the proposed nasal cellular mechanism. Consequently, the disease–target link was not tested here, and the target–drug link reaches **structural plausibility by analogy**, not direct chlorphenamine engagement. Doxepin must not be silently substituted for chlorphenamine.

## Data and processing

| Data | Raw source | Processing and result |
|---|---|---|
| Human HRH1 sequence | UniProt FASTA, `P35367` | Removed the FASTA header and whitespace; obtained a **487-aa** sequence. This is sequence/identity evidence only, not nasal expression or function. |
| H1-receptor co-crystal coordinates | RCSB PDB `3RZE` | Parsed coordinate/header records directly. The title identifies human histamine H1 receptor in complex with **doxepin**, in an **engineered H1-receptor–lysozyme chimera**, at **3.10 Å resolution**. |
| Chlorphenamine candidate structure | PubChem CID 2725, 3D SDF | Parsed the V2000 counts, atoms and bond blocks: **38 atoms, 39 bonds**, including explicit hydrogens; element tally **C16 H19 Cl1 N2**, with 19 heavy atoms. Bond orders comprised 33 single and six double bonds. |
| Doxepin comparator structure | PubChem CID 3158, 3D SDF | Parsed independently rather than assuming that the crystallographic ligand was chlorphenamine. Its formula/heavy-atom composition was **C19 H21 N1 O1**, with 21 heavy atoms. |

All analyses were run in the recorded JavaScript actions. No docking score or affinity was generated. The SDF identity is therefore chemical-structure evidence, not a binding measurement.

### Structural observations and controls

The 3RDE/3RZE ligand check was important: 3RZE contains `5EH` and `D7V`, explicitly named as the **E** and **Z** forms, respectively, of 3-(dibenzo[b,e]oxepin-11(6H)-ylidene)-N,N-dimethylpropan-1-amine—doxepin. Each group has 21 coordinate atoms; the first listed `5EH` atom has occupancy 0.50. The file also contains phosphate, an OLC lipid-like molecule and waters. Thus a ligand being present in an H1-receptor PDB file does not make it chlorphenamine.

Independent SDF graph checks reinforced this negative control:

- chlorphenamine: C16, N2, Cl1 heavy-atom composition;
- doxepin: C19, N1, O1 composition;
- their executed Weisfeiler–Lehman-style graph hashes differed.

The latter hash comparison is only a sanity check: its labels were generated independently for each molecule, so unequal labels are not a general isomorphism test. The decisive distinction here is the independently parsed chemical composition plus the PDB ligand names.

One attempted sequence-alignment calculation was defective (`pdb_chain_length: 0`), so **no sequence-identity percentage or alignment claim is used**. The FASTA length was valid. A GEO series-matrix request for GSE19190 returned HTTP 404, and other attempted GEO endpoints were outside the permitted fetch formats; no disease expression data were obtained or analysed.

## Link 1: allergic-rhinitis disease mechanism → HRH1

**Evidence strength: not established by the retrieved data (not even an association analysis).**

None of the fetched data measures nasal sensory neurons, vascular endothelial cells, histamine exposure, sneezing, rhinorrhoea, nasal itch, or an H1-specific perturbation in allergic rhinitis. The structure is an engineered receptor preparation and cannot demonstrate expression in those nasal cell types. The UniProt sequence likewise cannot connect symptoms to a tissue mechanism. Molecular recognition of HRH1 is not evidence for the proposed cellular chain.

Accordingly, I cannot infer that histamine acting through H1 receptors on nasal sensory neurons and vascular endothelium causes those symptoms from this analysis. In particular, receptor involvement, cell-type location, histamine dependence and symptom causality are four distinct claims.

To upgrade this link, the necessary observations would include:

1. **Cell-resolved target localization:** raw nasal single-cell/spatial RNA data plus protein validation, with predefined sensory-neuronal and endothelial markers and allergic/non-allergic samples. RNA alone would still show localization, not symptom causation.
2. **Perturbation with controls:** histamine- or allergen-induced responses in the relevant human cells/tissue, comparing vehicle, histamine alone, histamine plus selective H1 blockade, inactive/second antagonist controls and ideally HRH1 genetic loss or rescue. Blinding/randomization and receptor-selectivity controls would be needed.
3. **Clinical causal link:** raw randomized challenge/intervention data linking prespecified H1 engagement or blockade to objectively counted sneezes, nasal secretion weight/volume and itch scores. Symptom improvement without target engagement would still not prove this cellular mechanism.

These experiments are missing here; the symptom mechanism therefore remains untested, not falsified.

## Link 2: chlorphenamine → HRH1 engagement and functional antagonism

### Direct receptor engagement

**Chlorphenamine-specific strength: not directly measured.**

The only directly observed receptor–ligand complex is **HRH1–doxepin** at 3.10 Å. This provides direct structural measurement that an H1-receptor construct can bind doxepin and demonstrates a ligand-binding site in that construct. It does not prove chlorphenamine occupies the same pose, has the same contacts, or binds with measurable affinity. Chemical similarity arguments, even if made, would be predictions.

The chlorphenamine SDF verifies the molecular representation used and gives a chemically plausible candidate structure, but an SDF contains no receptor coordinates, assay result, affinity or occupancy. There was no chlorphenamine co-structure or raw binding assay in the fetched evidence. A chlorphenamine–HRH1 co-structure with ligand density, or original concentration-dependent saturation/competition binding curves using authenticated HRH1 and suitable nonspecific-binding controls, would be required for direct engagement. At 3.10 Å, even a future co-structure would need inspection of the actual ligand electron density and stereochemical restraints rather than simply trusting a deposited ligand pose.

### Functional antagonism and clinical relevance

**Strength: not measured.**

No histamine concentration–response curve, chlorphenamine shift/suppression experiment, signalling measurement, receptor occupancy measurement, unbound plasma/nasal exposure time course, or clinical exposure data were obtained. Therefore neither antagonism nor clinically relevant exposure can be quantified. A static binding structure—even for the correct drug—would not establish functional antagonism or free concentrations in patients.

The smallest convincing functional package would include histamine-induced HRH1 signalling with and without chlorphenamine, a histamine-only control, vehicle control, full concentration ranges and replicate-level fits, plus an inactive/irrelevant-receptor counter-screen. A rightward shift or suppression linked to HRH1 would support functional antagonism; separate authenticated binding or occupancy data would support engagement. Clinical relevance additionally requires measured **unbound** drug exposure at the effect site with sampling times and an exposure–occupancy/response comparison, not a total plasma concentration or label statement alone.

## Overall conclusion and limitations

There is **independent molecular precedent for H1-receptor ligand engagement**, supplied by the doxepin co-complex, and the retrieved chlorphenamine representation is chemically distinct from that ligand. This is useful negative control against over-attribution, but it does not complete the requested chain. The strongest defensible conclusion is:

- HRH1 is ligandable in an engineered crystal system, directly shown for doxepin.
- Chlorphenamine’s direct HRH1 engagement remains **unmeasured in this analysis**; the doxepin result is analogy, not independent confirmation of chlorphenamine binding.
- Chlorphenamine functional antagonism and relevance at clinical exposures remain **unmeasured**.
- The nasal sensory-neuron/endothelial mechanism for allergic-rhinitis symptoms remains **untested by these raw data**.

No docking, expression association, target-engagement inference or clinical causal claim was promoted beyond what the executed analyses support.