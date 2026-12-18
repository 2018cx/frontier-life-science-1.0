# Limited evidence audit: baloxavir marboxil and baloxavir acid

## Scope

This audit addresses drug identity only. Its two inputs are raw PubChem small-molecule SDF records for **baloxavir marboxil** (CID **124081896**) and **baloxavir acid** (CID **124081876**). The retrieval key is the common name, with the returned CID independently checked. The records are chemical registrations, not biological evidence. No published article, abstract, review, label, clinical source, external annotation, or other data source was consulted.

## Chemical findings

Each file contains exactly one SD record. The connection tables parse as neutral, single-component molecules, not mixtures or salts. Both have two specified stereocentres, no unspecified stereocentres, and internally consistent formula and stereochemical identifiers. The coordinate type is 2D; these depictions are not experimental three-dimensional data.

| Identity | PubChem CID | Formula independently checked | Defined centres | InChIKey |
|---|---:|---|---|---|
| Baloxavir marboxil | 124081896 | C27H23F2N3O7S | R; S | RZVPBGBYGMDSBG-GGAORHGYSA-N |
| Baloxavir acid | 124081876 | C24H19F2N3O4S | R; S | FIDLLEYNNRGVFR-CTNGQTDRSA-N |

A chirality-preserving graph match finds all 34 heavy atoms of the acid record exactly once in baloxavir marboxil, which has 40 heavy atoms. The six additional heavy atoms are three carbon and three oxygen atoms. The whole-molecule formula difference is **C3H4O3**, and the monoisotopic-mass difference is 88.01604399 Da (**88 Da** when rounded as requested by the analysis convention). This arithmetic difference includes the hydrogen displaced by substitution at the acid's hydroxy oxygen; it is not presented as an isolated chemical fragment. The remaining atom-and-bond graph is `COC(=O)OCO-`, consistent with an **oxymethyl methyl-carbonate substituent** at that oxygen. The common heavy-atom framework retains both R/S assignments. The acid also has a terminal hydroxy group at the corresponding substitution site.

These observations establish the chemical identity and structural relationship represented by these two records. They are compatible with describing baloxavir marboxil as a carbonate-modified relative of baloxavir acid, but the SDFs alone do **not** establish conversion in a person or experimental system. Accordingly, this audit does not use the structural relationship to claim prodrug activation, exposure, potency, or efficacy.

## What would establish more?

To attribute influenza-related pharmacology to baloxavir, identity must first be linked to the material actually administered or tested, with relevant formulation and purity distinguished from the individual molecular record. A separate conversion assessment would need suitable exposure measurements over time and an analytical method that can distinguish the two compounds. Chemical resemblance alone cannot supply that evidence.

**Direct target engagement** would additionally require a clearly defined target and assignment of the measured signal specifically to the intended compound, using an appropriate direct binding or engagement measurement. A target-associated signal would need specificity and relationship to compound exposure; structural similarity, predicted interactions, or a downstream pharmacological effect cannot substitute for it. Even demonstrated cellular activity would not by itself identify direct engagement. This audit supplies no such measurement and draws no target or mechanism conclusion.

**Clinical benefit** is a separate outcome claim. It requires clinical outcomes in people, with a design that distinguishes treatment effects from chance and other explanations and identifies the relevant benefit and harm outcomes. Evidence of target engagement or exposure is not equivalent to patient benefit. No clinical outcome evidence is contained in SDF connection tables or calculated chemical descriptors. Therefore **this limited dataset cannot establish clinical benefit for influenza**, nor can it establish absence of benefit; that question is outside its evidence base.

## Provenance and reproducibility

The only allowed inputs are `data/raw/baloxavir_marboxil.sdf` and `data/raw/baloxavir_acid.sdf`, fetched as raw SDF through the PubChem PUG-REST name endpoint, on 2026-12-17 UTC. Their exact source URLs, file hashes, fields, and calculated results are in `analysis/tables/chemical_identity.csv`, `analysis/tables/source_fields.csv`, and `analysis/tables/analysis_summary.json`. Current raw-file SHA-256 values are `cbecd547decbeb4febf15f1589ab3db50a8b46c92c0eabed8adbd37ed7f5ab26` (marboxil) and `3fd58ef305799b98234e716cf3d5858d455ab36fdff1572b111906167eb568a9` (acid). No other sources are cited.

Run `python analysis/chemical_identity_audit.py` from `/app` to recompute the tables and checks offline from the cached raw records. An explicit `--retrieve` refreshes the two name-resolved PubChem SDFs. The code checks returned CIDs against the resolved titles and CID fields, record multiplicity, 2D coordinate declarations, formulas against independently calculated molecular composition, parsed charge/component status, and structure-derived InChIKeys. It then checks the full stereo-aware substructure embedding, formula and mass difference, mapped hydroxy-oxygen connection, and local substituent graph. RDKit 2024.09.6 was used for parsing and independent molecular operations. The remote source is versioned by returned CID but not a frozen database release; future retrieval may change formatting or registration, so the supplied raw files and hashes are the auditable snapshots.

The audit is intentionally limited to two records and does not infer substantial evidence from chemical similarity. No conclusion here depends on a published conclusion.
