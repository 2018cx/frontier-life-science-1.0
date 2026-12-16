# CFTR F312del: channel mechanism and ivacaftor engagement

## Bottom line

**Neither mutant-specific claim is established by the evidence retrieved here.**

| Link | Strongest retrieved evidence | Strength and conclusion |
|---|---|---|
| F312del → disease-relevant channel defect | UniProt positional mapping and an F312-containing CFTR structure. No F312del channel or expression measurements were successfully retrieved. | **No functional-effect measurement.** A disease-relevant channel phenotype remains unquantified, not disproved. |
| Ivacaftor → F312del | PDB **6O2P**, an experimental cryo-EM structure of ivacaftor bound to an F312-containing, engineered human CFTR construct. Ivacaftor is in direct contact with F312. | **Direct structural measurement of engagement of the F312-containing construct**, but only a **structural hypothesis/prediction for F312del**. It is not direct engagement of the deletion mutant. |

## 1. Disease-to-target link

### What the retrieved data establish

- `raw.d2`: `rest.uniprot.org/uniprotkb/P13569.fasta`, canonical human CFTR. My sequence assembly gave **1,480 residues**, with **Phe at position 312**. The local sequence at positions 307–317 is `SSAFFFSGFFV`, so position 312 is the third residue in the local `FFF` run. For positional context, residue 508 was also verified as Phe; F508del was not treated as an interchangeable comparator.
- `raw.d3`/`raw.d5`: the submitted CIF/PDB coordinates for **6O2P** contain chain A residue **PHE 312**. Thus F312 is present in the modeled protein, not deleted.
- The deposited construct is **engineered and includes E1371Q**, plus an expression tag and a second peptide chain. It must therefore be described as an F312-containing engineered construct, not an unqualified wild-type or F312del sample.

These observations establish the variant's sequence location and provide structural context only. They do **not** measure conductance, open probability, channel density, folding, trafficking, or chloride transport.

### What is missing, and what would establish the mechanism

The required observation unit is an independently measured biological replicate of **isogenic F312del and wild-type CFTR**, preferably alongside an untransfected/CFTR-null negative control. A decisive experiment would include:

1. **Surface expression and mature-protein abundance**, with total expression and transfection matched.
2. **cAMP/PKA-stimulated chloride current or conductance**, with a CFTR-selective inhibitor to identify the CFTR-dependent component.
3. **Single-channel open probability and unitary conductance**, or an equivalent validated gating assay.
4. Expression-normalized current, to distinguish a trafficking/channel-number defect from altered gating. Equal total protein is not an adequate comparator for a possibly mistrafficked channel.

A reproducible CFTR-dependent reduction in transport, with appropriate vehicle and inhibitor controls, would support a disease-relevant channel phenotype. Surface-expression and single-channel results would determine whether it is primarily a channel-abundance or gating/conductance defect. Rescue in isogenic patient-derived cells would strengthen causal disease relevance; response to ivacaftor alone would not identify the underlying defect.

The supplied XLSX URL was attempted first, but the retrieval interface returned **“URL outside supported formats.”** Consequently no workbook observations or numerical functional effects are reported. Failure to retrieve that file is **not negative evidence** for F312del function.

## 2. Target-to-drug link

### Experimental evidence in 6O2P

Source files:

- **`raw.d3`: `files.rcsb.org/download/6O2P.cif`**
- **`raw.d5`: `files.rcsb.org/download/6O2P.pdb`**

The coordinate metadata identify an experiment by electron microscopy, a reported resolution of **3.30 Å** (CIF: FSC 0.143 cutoff), and name the complex as CFTR with ivacaftor. `HETNAM` identifies ligand **VX7** by ivacaftor's chemical name. This is therefore ligand-coordinate evidence, not a docking model.

Observation units in my saved JavaScript analysis were:

1. individual non-hydrogen PDB `ATOM`/`HETATM` records;
2. Euclidean distances between ivacaftor and protein atoms;
3. the minimum distance for each residue–ligand pair;
4. the deposited CFTR–VX7 complex as the binding measurement unit.

Fixed-width PDB atom fields were parsed. Hydrogens and waters were excluded from the contact calculation. The main results were:

- VX7 instance **A:1512** contains **29 modeled heavy atoms**.
- Its closest atom to **F312** is **3.61 Å** away.
- There are **61 VX7–F312 heavy-atom pairs within 5.0 Å**.
- Other close VX7 contacts include F931 (**3.10 Å**), F305 (**3.51 Å**), F932 (**3.62 Å**), S308 (**3.64 Å**), G930 (**3.76 Å**), A309 (**3.80 Å**), Y304 (**4.01 Å**), F236 (**4.23 Å**), and L233 (**4.34 Å**).
- As a local coordinate specificity check, no other modeled heterogroup was within 5 Å of F312. The nearest other heterogroup in the parsed set was POV A:1507 at **17.974 Å**, followed by lipid POV A:1510 at 21.08 Å and digitonin AJP A:1511 at 25.56 Å. The closest F312 contact is therefore the modeled ivacaftor site, not the ATP/Mg sites.

This is **direct structural evidence that ivacaftor engages an F312-containing engineered CFTR construct at a site involving F312**. Coordinates alone do not establish affinity, occupancy accuracy, or functional potentiation; the deposited atomic model also cannot substitute for inspecting the experimental density around VX7.

### Why this does not establish engagement of F312del

There is no F312del chain in 6O2P and no F312del–ivacaftor binding measurement in the retrieved evidence. F312 is itself at the binding site, so its deletion could alter the pocket rather than merely remove an unrelated surface residue. Retaining some of the neighboring contact residues would not demonstrate that the mutant retains the same pocket, affinity, or binding pose. Treating the wild-site contact map as a mutant measurement would be an unsupported extrapolation.

The strongest mutant-specific claim supported here is therefore:

> **Prediction from a directly measured related construct:** F312 forms part of the experimentally observed ivacaftor-binding neighborhood, making F312del a plausible modifier of engagement; direct engagement of F312del remains untested.

## What would resolve the remaining uncertainty

For **direct ivacaftor engagement of F312del**, obtain either:

- an F312del CFTR–ivacaftor structure with ligand density, a no-ivacaftor matched control, and preferably a wild-type structure processed identically; **or**
- direct binding of labeled ivacaftor or a validated ivacaftor probe to purified, functionally folded F312del CFTR, with matched wild-type protein, nonspecific-binding controls, and displacement by excess unlabeled ivacaftor.

A concentration–response curve for mutant channel potentiation would provide controlled functional perturbation evidence, but by itself would still not prove direct binding because membrane trafficking and other potentiator-sensitive processes can alter current. Agreement between an F312del-bound structure and direct biochemical binding would constitute independent convergence.

## Reproducibility and exclusions

The executed JavaScript and raw text inputs are retained under `/app/analysis/`; sequence findings derive from `raw.d2`, and all reported distances derive from `raw.d5` using the deposited coordinates. No workbook-derived or precomputed summary values were used. The late-fetched 6O2Q record was unrelated microtubules and was excluded; the 5UAK apo-CFTR record was not used for any quantitative conclusion. No docking, structure reading of the source paper, answer database, or unsupported prediction was promoted to a measurement.