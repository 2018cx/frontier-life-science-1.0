# TTR in ATTR cardiomyopathy, and tafamidis

This report rebuilds two links from public sequence, variant, structure, and proteomic records. It does not use a drug-target database, a pathway database, or a paper's stated conclusion as evidence. Numbers below come from code run in this workspace.

TTR (UniProt P02766) is a 147-residue precursor. Residues 1–20 are the signal peptide and residues 21–147 are the mature chain of 127 amino acids. PDB entries of the folded protein use mature numbering, so precursor position 50 is mature position 30. The crystal and cryo-EM comparisons below use mature numbering unless a ClinVar protein change is being quoted.

## Link 1. Disease to target

Question: do pathogenic TTR variants, and wild-type protein in ageing, cause tetramer dissociation and myocardial amyloid, making TTR the causal protein?

### What was measured

ClinVar summaries for the gene symbol TTR were downloaded through NCBI E-utilities (504 records). Germline class counts were: pathogenic 90, pathogenic/likely pathogenic 43, likely pathogenic 37, uncertain significance 155, conflicting 46, likely benign 109, benign 12, benign/likely benign 10. Of these, 128 records are missense alleles called pathogenic, likely pathogenic, or pathogenic/likely pathogenic. After collapsing duplicate submissions and checking that the reference amino acid matches P02766, 120 alleles at 56 mature positions fall inside the ordered residues of the tetramer model. Only one benign or likely-benign missense allele maps onto that model, so benign missense variation is not a usable negative-control set.

The native assembly was taken from PDB 3TCT (wild-type human TTR, 1.3 Å, biological assembly annotated as a tetramer). The asymmetric unit is a dimer. The deposited PISA operation (`x,y,z` and `-x,-y,z`) rebuilds four chains. Pairwise buried surface area, estimated by a Fibonacci-sphere solvent probe of 1.4 Å, is about 1875 and 1682 Å² for the two dimer interfaces and 767–880 Å² for the four weaker interfaces that complete the tetramer. Subunit Cα RMSD is 0 Å between symmetry copies and 1.11 Å between the two chains of the dimer (114 shared Cα atoms). The tetramer is therefore a direct crystallographic observation, not an inference from sequence.

Pathogenic positions are not enriched on those interfaces. Thirty-three of 115 ordered residues have a heavy atom within 4.5 Å of another subunit. Thirteen of 56 pathogenic positions do (Fisher odds ratio 0.59, p = 0.22). Splitting the contacts into the tight dimer and the weaker tetramer interfaces does not change that result.

Local packing was scored as the number of non-self heavy atoms within 7 Å of each Cα. Pathogenic positions have a median of 62 such atoms and the other ordered positions have a median of 61 (one-sided Mann–Whitney p = 0.042). A threshold of at least 70 neighbors captures 14/56 pathogenic positions and 4/59 other positions (odds ratio 4.58, Fisher p = 0.0096; 5000 label permutations, p = 0.0084). That enrichment is cutoff-dependent: it is absent at 65 neighbors (odds ratio 1.17, p = 0.70) and weaker at 75 (odds ratio 2.79, p = 0.26). Side-chain solvent burial gives a median of 0.23 for pathogenic positions versus 0.10 for the rest (one-sided p = 0.090). Volume-increasing substitutions in fully buried sites exist, including Val50Met (mature Val30Met: volume +22.9 Å³, burial 1.0) and several others, but volume decreases are also called pathogenic at the same sites (Val50Ala, Val50Gly). Packing stress is therefore a partial description of some alleles, not a rule that separates pathogenic from non-pathogenic residues.

The Val30Met crystal is a direct perturbation with an imperfect control. PDB 4TL4 chain A has Met at residue 30; PDB 1TTA chain A has Val. On 115 shared Cα atoms the RMSD is 0.87 Å. The largest shifts are in residues 98–102 (up to 4.5 Å), not at the mutation. Residue 30 itself moves 0.95 Å at Cα after superposition, and the local segment 25–35 agrees within 0.27 Å. The A–B dimer is intact in both crystals: among 31 Cα pairs closer than 10 Å across the dimer, the largest distance change is +0.55 Å. This structure shows that Val30Met can still form the same tetramer. It does not show dissociation, and the two crystals are not a matched apo pair, so small differences cannot be assigned to the mutation alone.

The amyloid end state is a direct structural measurement. Ex vivo fibril coordinates were compared with the 3TCT monomer:

| Entry | Source recorded in the entry | Chains | Median Cα RMSD to native monomer | Cα contact-map Jaccard (8 Å) | Residue 30 |
|---|---|---|---|---|---|
| 8ADE | Wild-type ATTR, senile systemic amyloidosis | 7 | 22.10 Å | 0.435 | Val |
| 8E7D | Wild-type TTR amyloid from heart | 5 | 22.01 Å | 0.437 | Val |
| 8G9R | Cardiac fibrils, wild-type ATTR patient | 5 | 23.43 Å | 0.442 | Val |
| 6SDZ | Hereditary Val30Met ATTR fibril | 11 | 22.28 Å | 0.437 | Met |

A negative control matters here. Shuffling the native Cα coordinates 200 times gives a contact-map Jaccard of median 0.044 and maximum 0.062. The fibril maps share real local geometry with the native chain (Jaccard about 0.44), but the chain is not the native fold: global RMSD is about 22 Å, and only a minority of 10-residue windows fit within 2 Å (6 of 77 windows for 8ADE versus 3TCT). Adjacent fibril chains are translational copies, not a native dimer. The translation length is 4.83 Å (8ADE), 4.80 Å (8E7D), 5.19 Å (8G9R), and 4.67 Å (6SDZ), with a residual of 0.46–0.57 Å around that pure translation. The native dimer has 55 Cα pairs within 8 Å; the fibril chain pair shares only 11–14 of those pairs (Jaccard about 0.03).

So the deposited heart and systemic fibrils are stacks of TTR protomers in a non-native arrangement. Wild-type sequences and the Val30Met sequence both occur in that state. The entry metadata identify heart as the extracted tissue for 8E7D and 8G9R. That is direct evidence that TTR, including wild-type TTR, is the protein in those amyloid fibrils. It is not evidence that every aged heart deposits TTR, and it does not measure tetramer dissociation kinetics.

Mass spectrometry of abdominal-fat biopsy fibrils (PRIDE PXD071259, PXD071190, PXD071096) supplies an orthogonal protein identification for a pathogenic allele, not for heart. The search tables contain both wild-type `FTANDSGPR` peptides and `FTSNDSGPR` peptides. The substituted residue is precursor Ala117 (mature Ala97), not residue 97. Patient-level peptide-spectrum matches for the longer site peptide were 6 mutant versus 3 wild type (patient 1), 92 versus 79 (patient 2), and 17 versus 17 (patient 3). Both alleles are present, as expected for a heterozygous carrier, and the mutant peptide is absent from the wild-type sequence, so the fibril protein is TTR and includes the pathogenic substitution. The tissue is fat, not myocardium.

Human Protein Atlas consensus RNA for ENSG00000118271 is tissue-enriched, with the reported tissue value in choroid plexus (672,504.5 nTPM) and single-cell signal in hepatocytes and retinal pigment epithelium. Heart is not the high-expression tissue. That fits a circulating protein made elsewhere and deposited in heart, but expression data alone cannot show deposition.

### What this link can and cannot support

Supported at the level of direct measurement: folded TTR is a homotetramer; ex vivo wild-type cardiac fibrils and a Val30Met fibril are TTR in a different quaternary arrangement; a pathogenic missense peptide is physically present in fat-biopsy fibrils.

Not supported: a statistical claim that pathogenic alleles act by breaking a specific interface, a robust claim that they are core-destabilizing, or a measurement that tetramers dissociate before fibrils form. The missing observations are matched solution measurements of tetramer and monomer for wild-type versus pathogenic protein, and a controlled comparison of myocardial TTR load in affected and unaffected hearts. Crystal structures of the mutant tetramer and cryo-EM structures of the fibril do not by themselves supply the kinetic step between them.

## Link 2. Target to drug

Question: does tafamidis bind TTR and stabilise the disease-relevant tetramer?

### Identity

PubChem CID 11001318, title Tafamidis, has formula C14H7Cl2NO3, InChIKey TXEIIPDJKFWEEC-UHFFFAOYSA-N, and SMILES `O=C(O)c1ccc2nc(-c3cc(Cl)cc(Cl)c3)oc2c1` (2-(3,5-dichlorophenyl)-1,3-benzoxazole-6-carboxylic acid). The deposited 3D conformer has 20 heavy atoms.

All 462 PDB entries cross-referenced from P02766 were queried. Their 226 non-water ligands were compared by Morgan fingerprint to tafamidis. Chemical component 3MI is an exact connectivity match (Tanimoto 1.0, same InChI connectivity block). The next closest TTR ligand, 205, is the 2,6-dichloro isomer (Tanimoto 0.69), not the drug. Eight entries contain 3MI. 3TCT is wild-type human TTR with 3MI at 1.3 Å. 4HIS is the Val122Ile mutant with 3MI at 1.2 Å.

### Binding geometry in 3TCT

Each ligand copy is modeled as two alternative orientations at occupancy 0.25. Analysis used altloc A and the two sites in the asymmetric unit, without duplicating them by crystal symmetry. The heavy-atom RMSD between the crystal ligand and the PubChem conformer is 0.31 Å after RDKit bond-order assignment from the tafamidis template. The fit is to the chemical structure, not to a docking pose.

The two sites are 20.77 Å apart at their centroids and lie on the tetramer axis. Their long axes, from the carboxylate carbon to the midpoint of the two chlorines, are 10.16 Å and are antiparallel (166°). Each site is contacted within 4 Å only by one dimer pair: site A by chains A1 and A2, site B by chains B1 and B2. Sixty-eight protein–ligand atom pairs fall inside 4 Å. The recurring residues are Lys15, Leu17, Thr106, Ala108, Leu110, Ser117, Thr118, and Thr119. No protein N or O atom is within 3.5 Å of a ligand N or O, so this coordinate set does not show a classical hydrogen bond; the interaction is shape complementarity in the channel, including chlorine contacts to Ser117, Thr118, Thr119, and Leu110 at 3.2–3.9 Å. A 1.4 Å probe buries 90.1% and 91.1% of the ligand surface (free SASA 470 and 466 Å²; bound 46 and 41 Å²).

The pocket is the central channel created by the tetramer. It does not exist in a single chain. The same channel is absent from the fibril stack, whose protomers are translated by about 4.8 Å and do not preserve the native dimer contacts. Binding is therefore specific to the native quaternary state in this structure.

### What is not shown

4HIS places the same ligand on Val122Ile TTR, which is one of the pathogenic cardiac alleles (ClinVar Val142Ile; mature Val122Ile). That is a second direct complex, not a stability assay.

Nothing in the downloaded coordinates measures affinity, occupancy in solution, or a change in tetramer lifetime. There is no apo-versus-bound dissociation experiment here, and no negative-control ligand with a measured failure to stabilise the tetramer. Buried surface and a 0.31 Å chemical fit establish binding and the bound pose. They do not establish kinetic stabilisation. A stabilisation claim would need a controlled solution readout, such as subunit exchange or urea-mediated dissociation, with tafamidis compared with vehicle and with a non-binding analogue.

Backbone comparison of ligand-bound 3TCT with 1TTA gives a Cα RMSD of 0.44 Å, and the pocket Cα atoms move by only 0.10–0.26 Å. That is consistent with binding without refolding, but the crystals differ in more than ligand occupancy, so it is not a controlled stabilisation result.

## Conclusions

1. TTR is the protein of the native tetramer and of the ex vivo amyloid fibrils examined here, including wild-type cardiac fibrils and a Val30Met fibril. Pathogenic missense variants are numerous and rare benign missense controls are essentially absent from the ordered structure. The structural path from tetramer to fibril is observed at both ends and is not observed as a dissociation trajectory. Strength: direct measurement for identity and fold change; association, not mechanism, for the variants.

2. Tafamidis, identified from its PubChem structure, is the ligand 3MI in the 1.3 Å wild-type tetramer and in the Val122Ile complex. It occupies the tetramer channel at two antiparallel sites and is about 90% buried. Strength: direct measurement of binding to the disease-relevant quaternary state. Stabilisation of that state is not measured in these data.
