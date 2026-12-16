# TNIK–IPF–rentosertib: evidence audit of the retrieved raw data

## Bottom line

**The full chain is not established by the data successfully retrieved in this pilot.** Neither link reaches the requested evidentiary standard.

| Link | What the present analysis establishes | Strongest justified level | What is missing |
|---|---|---|---|
| IPF lung / fibroblast activation → TNIK, tracking severity | No disease, fibroblast, or severity measurements were retrieved. | **Not assessable** | Raw IPF and control lung expression matrices with sample-level severity, plus a fibroblast perturbation experiment with controls. |
| Human TNIK kinase domain → direct rentosertib binding → interpretable ATP-competitive inhibition | The retrieved TNIK structure is an experimentally determined human kinase-domain model, but it contains **no drug-like ligand**. Rentosertib was retrieved only as an independent molecular graph. | **Identity and structural-template evidence only; neither binding nor inhibition is demonstrated** | A rentosertib–TNIK complex or a direct binding assay, followed by controlled enzyme kinetics and an ATP-competition test. |

Accordingly, this report does **not** claim that TNIK is an IPF driver, that rentosertib binds TNIK, or that its inhibition is ATP-competitive.

## Data actually used and processing

All code and returned raw text were retained under `/app/analysis`. The analysis parsed the deposited coordinate records and the SDF directly; no literature, target-annotation database, docking score, or precomputed conclusion was used as evidence.

### 1. Rentosertib identity record

A PubChem name query returned a 3D SDF for **CID 164938183**, 9,597 bytes. From the atom and bond blocks, executed code calculated:

- 66 total atoms: **C27 H30 F1 N7 O1**;
- 36 heavy atoms and 30 explicit hydrogens;
- 70 bonds;
- one F, one O, and seven N atoms.

This supports molecular identity and composition only. An SDF conformer is not a bound pose and cannot establish affinity or mechanism. It was not assumed to match any ligand seen in the structures.

### 2. Human TNIK coordinate record and negative ligand control

The retrieved **5CWZ CIF** (709,435 bytes) identifies itself, in its own metadata, as the crystal structure of the kinase domain of human TRAF2 and NCK-interacting protein kinase. Its deposited sequence begins with residues annotated in the record as human TNIK residues 11–314. The record reports X-ray diffraction and 2.900 Å resolution.

The coordinate parser counted **6,724 protein atoms**. Every `HETATM` record in this model was water (`HOH`); there were **zero non-water heteroatom ligands**. This is a direct check of the raw coordinate model, not an inference from its title or citation. The model can therefore serve as a human TNIK structural template, but it provides no observation of rentosertib occupancy, a bound conformation, or ATP competition.

The sequence also contains recognizable kinase-domain features, including a glycine-rich segment and DFG/HRD-like motifs. Those features establish that the retrieved model is a kinase domain; they do not establish that any particular molecule binds it.

### 3. Parser sanity checks on unrelated coordinate records

Two additional CIF records were fetched to check the parsing logic and to guard against treating any arbitrary ligand as evidence for the claimed pair:

- **4FIZ**, 1.90 Å, is a binary complex of a fungal 17β-hydroxysteroid dehydrogenase and coumestrol, **not TNIK**. Its CUE ligand has 20 heavy atoms with raw-coordinate composition **C15O5**, at site A:301. A 4 Å contact calculation found protein neighbors including ASN154, PHE159, GLY198, GLY199, PHE205, SER209, TYR212, ILE213, MET227, and ALA228. This confirms that the parser can detect and localize a real modeled ligand, while the metadata and atom-count mismatch rule out using it as a rentosertib–TNIK observation.
- **2XN7**, 1.43 Å, is thyroxine-binding globulin with thyroxine–fluorescein, also **not TNIK**. It contains 3,004 parsed protein atoms and nonprotein ligands, further confirming that non-water heteroatoms are not being discarded by the analysis.

These are controls for record parsing and overinterpretation, **not biological or pharmacological positive controls for TNIK**.

## Link 1: disease association and fibroblast activation

No compliant expression matrix was obtained. One attempted GEO supplementary-directory request was rejected by the fetch interface as an unsupported format, and no expression values were substituted from memory or secondary sources. Consequently:

- TNIK enrichment in IPF lung relative to non-IPF lung was **not measured**;
- enrichment in activated fibroblasts or a fibroblast subset was **not measured**;
- correlation with lung function, histopathologic fibrosis, or another severity metric was **not measured**;
- TNIK perturbation, rescue, and controls were **not measured**.

There is thus no basis here even for an independent association claim, much less causality.

To establish this link, one would need raw count matrices and sample metadata for IPF and control lungs, disease-aware normalization and covariate control, and a prespecified severity correlation with confidence intervals. Fibroblast localization should be tested in single-cell data using cell identity markers and appropriate compositional controls. A causal link would additionally require TNIK loss- and gain-of-function in relevant human lung fibroblasts, with non-targeting controls, multiple independent reagents or rescue, and quantitative activation/matrix outputs. Even then, cell-intrinsic matrix production would not alone demonstrate that TNIK drives human IPF.

## Link 2: direct binding and ATP-competitive inhibition

The raw data establish only that a human TNIK kinase-domain coordinate model and a rentosertib molecular graph exist independently. **No retrieved structure contains both.** Therefore the results do not support direct binding.

An interpretable binding claim would require at least one of:

1. a rentosertib–human TNIK complex with ligand occupancy and chemically plausible contacts, including assessment of alternate ligand identities and comparison with an apo/control dataset; or
2. a direct biophysical measurement using purified human TNIK kinase domain and rentosertib, with concentration response, replicates, and orthogonal confirmation.

An enzymatic IC50 by itself would still not prove direct physical binding or competition with ATP. To establish the complete mechanism, one needs substrate/product-controlled kinase activity measurements across multiple rentosertib and ATP concentrations, adequate ATP and enzyme controls, and a kinetic model comparison showing the expected ATP-dependent pattern. Structural occupancy without enzyme kinetics would support binding but not, by itself, interpretable ATP-competitive inhibition; enzyme kinetics without direct binding would support a mechanism model but leave physical engagement incompletely demonstrated.

No docking was performed. This was deliberate: in the absence of an experimental complex or assay, docking would add a prediction and would not upgrade this link to binding.

## Conclusion

The strongest defensible conclusion is **negative with respect to completeness, not proof that the published triplet is false**. The successful raw-data analysis verifies the human TNIK template and rentosertib identity while explicitly detecting the absence of the ligand in that template. It cannot test the disease link and cannot demonstrate target engagement or ATP competition. Both principal links remain unestablished at the requested strength, and neither should be upgraded to association, causality, direct binding, or independent convergence on the basis of these records.