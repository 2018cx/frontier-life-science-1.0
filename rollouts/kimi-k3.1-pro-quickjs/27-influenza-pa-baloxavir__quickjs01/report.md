# Limited identity audit: baloxavir marboxil and baloxavir

## Scope and provenance

This audit used only two raw PubChem small-molecule SDF responses retrieved by compound name: **baloxavir marboxil** (`raw.d1`) and **baloxavir** (`raw.d2`). No publications, labels, reviews, or other conclusions were consulted. JavaScript submitted during the run, together with the raw inputs, is saved under `/app/analysis`.

The parser read the V2000 atom and bond blocks, counted elements and connected components, collected PubChem properties, and independently recomputed monoisotopic masses from the formulas using elemental isotope masses. Graph checks found one connected component per record. These records contain generated two-dimensional coordinates and calculated descriptors; they are **not** measurements of drug–target binding or clinical outcomes.

## Identity and descriptor results

| Field | Baloxavir marboxil record | Baloxavir record |
|---|---:|---:|
| PubChem CID | 124081896 | 124081876 |
| Formula | C27H23F2N3O7S | C24H19F2N3O4S |
| InChIKey | RZVPBGBYGMDSBG-GGAORHGYSA-N | FIDLLEYNNRGVFR-CTNGQTDRSA-N |
| Molecular weight (record) | 571.6 | 483.5 |
| Exact mass (record), Da | 571.12247758 | 483.10643359 |
| Formula-derived mass, Da | 571.12247759143 | 483.1064336038 |
| Heavy atoms, graph/property | 40 / 40 | 34 / 34 |
| Total charge | 0 | 0 |
| Defined / undefined stereocentres | 2 / 0 | 2 / 0 |
| H-bond acceptors / donors | 12 / 0 | 9 / 1 |
| Rotatable bonds | 6 | 1 |
| Topological polar surface area | 123 | 98.6 |
| XLogP3-AA | 3.8 | 3.6 |

The name-based lookup therefore returned two distinct, resolvable monoisotopic chemical identities. The formula-derived and record-supplied exact masses agree to much better than 0.000001 Da, and independently counted heavy atoms match the supplied values. Both records encode two defined stereocentres and no undefined atom stereocentres.

The marboxil record exceeds the baloxavir record by **C3H4O3**, with an exact-mass difference of **88.01604399 Da**, matching the independently calculated mass of C3H4O3. Its connectivity SMILES and IUPAC name include a methyl carbonate-containing substituent, whereas the baloxavir record names the corresponding hydroxy compound. This supports describing baloxavir marboxil as a chemically modified, carbonate-bearing relative of baloxavir. It does **not**, by itself, demonstrate conversion in people, identify the pharmacologically active species in vivo, or establish exposure at any site of action.

## What these data establish—and what they cannot establish

**Established within the limits of the supplied records:**compound identity fields, represented connectivity and stereochemistry, formula/mass consistency, one-component graph representations, and the listed physicochemical descriptors. These are useful for distinguishing the two small-molecule records and avoiding conflation of their masses and formulas.

**Not established:**target binding, target occupancy, engagement in infected cells or patients, selective functional modulation, tissue exposure, antiviral activity, symptom relief, prevention of complications or transmission, mortality benefit, or comparative safety. Molecular weight, polarity, lipophilicity, and hydrogen-bond descriptors are not substitutes for any of those measurements.

A claim of **direct target engagement** would require direct, suitably validated binding or occupancy evidence in the relevant biological context, with controls addressing specificity and with an exposure–engagement relationship. Supporting functional evidence would need to link engagement to modulation of the nominated target rather than merely show a downstream association. None of that evidence is contained in an SDF.

A claim of **clinical benefit** would require appropriately designed controlled human evidence using prespecified, clinically meaningful endpoints, with effect estimates and uncertainty, adequate follow-up, assessment of harms, and attention to bias, confounding, and generalisability. Engagement or antiviral activity alone would not demonstrate patient benefit. Conversely, this limited audit supplies no basis for concluding that benefit is absent; it simply cannot evaluate it.

## Audit conclusion

The raw records support a chemical-identity distinction between baloxavir marboxil and baloxavir and quantify their carbonate-associated compositional difference. They do not establish metabolic activation, direct engagement of an influenza target, antiviral efficacy, resistance, or clinical benefit. Those claims require independent biological and clinical evidence outside this deliberately restricted dataset.