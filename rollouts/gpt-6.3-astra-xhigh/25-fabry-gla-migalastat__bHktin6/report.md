# GLA in Fabry disease and migalastat engagement

## Findings

**Disease → GLA: causal human-genetic link, with convergent evidence across distinct variants.** My reconstruction finds 1,155 GLA-linked ClinVar records with a germline classification of Pathogenic, Likely pathogenic, or Pathogenic/Likely pathogenic and a Fabry disease trait. Among the protein-changing records, 561 distinct missense substitutions span 233 residues; 225 of those residues are present in the experimental GLA structure. Many classified substitutions affect the ligand-binding/catalytic pocket. These are human variant observations, but the clinical classifications are ClinVar submitter assertions. I did not independently re-curate family segregation or remeasure enzyme activity for those patients.

**Migalastat → GLA: direct structural measurement in a crystal.** A GLA structure contains two copies of the drug’s active moiety in the active site, with crystallographic density at both ligand positions and several close polar contacts. This establishes binding in the crystallized enzyme. It does not by itself provide a solution affinity, physiological occupancy, or a selective binding ratio.

**Selectivity: unresolved and assay-dependent.** NCGC records show weak/inconclusive GLA inhibition in one assay and little response in two additional GLA assays. In contrast, some human acid α-glucosidase (GAA) assays show a strong concentration-dependent inhibitory signal, while a purified GAA assay using a different substrate/readout shows no such response. A partial signal is also present in an N370S GBA1 homogenate assay. These results do not support a clean quantitative selectivity claim; direct binding measurements across a matched glycosidase panel are missing.

## Disease–target evidence and sequence/structure mapping

I downloaded the canonical human GLA sequence and UniProt record, then retrieved ClinVar ESummary records linked to `GLA[gene]`. The gene query returned 2,369 records. I retained the 2,151 records whose variant title explicitly names the GLA transcript/gene, excluding broad X-chromosome copy-number changes and other locus-overlap records without explicit GLA HGVS. The disease subset comprises 1,155 P/LP records with a Fabry disease trait: 634 Pathogenic, 341 Likely pathogenic, and 180 Pathogenic/Likely pathogenic. Of these, 422 have criteria from multiple submitters with no conflicts, 726 are single-submitter assertions, and 7 lack assertion criteria. Across the full explicit-GLA set, 484 records are Uncertain significance and 134 have conflicting classifications; another 249 Benign/Likely benign records carry a Fabry disease trait. These categories show why a GLA variant or disease-tagged record alone is not evidence that every allele is damaging.

I parsed protein HGVS from the GLA records and deduplicated by amino-acid substitution. The 602 P/LP missense records resolve to 561 distinct substitutions at 233 amino-acid positions. The canonical sequence is 429 residues. In PDB 3S5Y, chain A covers residues 32–421, and its residue numbers match the UniProt sequence at every modeled position. Thus 225/233 distinct P/LP missense positions map directly to the crystal structure; the eight unmodeled missense positions fall in the N-terminal signal peptide (positions 1, 14–16, 18, 20–21, and 31). Stop-loss annotations at position 430 were not counted as missense substitutions.

The UniProt record marks Asp170 as the catalytic nucleophile and Asp231 as the proton donor. Both contact the crystallographic ligand. Overlaying the ClinVar map on the ligand-contact residues finds 48 distinct P/LP missense substitutions at 14 residues whose modeled atoms come within 5 Å of the ligand. Examples include substitutions at Asp92, Asp93, Lys168, Asp170, Arg227, and Asp231. The map therefore connects human disease-classified variation to the same pocket observed to bind migalastat’s active moiety. The broader distribution of variants across the folded region is also consistent with many routes to loss of GLA function, rather than a single hotspot.

This is strong human Mendelian evidence for GLA as a causal disease gene, not a new pedigree study. The main limit is that the underlying ClinVar records summarize clinical assertions; my analysis does not reproduce individual segregation, lyso-Gb3, or α-galactosidase A activity measurements. A fully independent causal reconstruction would pair genotypes with affected/unaffected relatives and enzyme or substrate measurements, or use isogenic GLA disruption and rescue.

## Direct engagement, pocket, and structural comparison

I compared the PubChem SDF for migalastat (CID 176077) with the RCSB chemical-component record for ligand DGJ. Both have formula C6H13NO4 and InChIKey `LXBIFEVIBLOUGU-DPYQTVNSSA-N`, confirming the same stereochemical active moiety. The hydrochloride counterion and protonation state are not represented by the neutral DGJ component.

The 2.105 Å 3S5Y coordinates place one DGJ molecule in each of two GLA protomers; all 11 ligand heavy atoms in both copies have occupancy 1.0. To check the fitted coordinates against the measured data, I downloaded the deposited reflection file and calculated an approximate ligand-omit 2Fo–Fc map: both DGJ copies were removed before calculating model phases, and the model was not re-refined. At the ligand atom coordinates, the mean map value is 3.36 global map standard deviations above the mean, with the lowest atom at 2.38. This supports density at the modeled ligand positions, although it is not a formal omit refinement or a binding-affinity measurement.

The closest heavy-atom contacts in chain A are:

| Protein atom | DGJ atom | Distance |
|---|---|---:|
| Glu203 OE2 | O2 | 2.56 Å |
| Asp92 OD1 | O4 | 2.60 Å |
| Lys168 NZ | O3 | 2.68 Å |
| Asp170 OD2 | N5 | 2.73 Å |
| Asp231 OD1 | O2 | 2.74 Å |
| Asp93 OD2 | O6 | 2.85 Å |
| Arg227 NH1 | O3 | 3.05 Å |

These N/O geometries are consistent with a dense hydrogen-bond network, but crystallographic distances alone do not determine donor direction or ligand protonation. The same pocket also puts Trp47, Cys142, Tyr134, and Tyr207 within 3.4–3.7 Å of DGJ.

For the conformational comparison, I aligned the 390 shared Cα atoms of chain A in 3S5Y to two active-site-unliganded GLA structures. Coordinate inspection confirms no non-water ligand within 5 Å of Asp170 or Asp231 in either reference structure. Against 3HG2 (2.30 Å; crystallization pH 4.6 versus 5.1 for 3S5Y), the global Cα RMSD is 0.288 Å and the 15-residue ligand-contact pocket RMSD is 0.141 Å. The key contact side chains remain close by atom-name RMSD after the global fit: Asp170 0.21 Å, Glu203 0.22 Å, Arg227 0.23 Å, and Asp231 0.25 Å. The lower-resolution apo structure 3GXN gives global/pocket Cα RMSDs of 0.436/0.303 Å. These comparisons show no large pocket rearrangement; the binding site appears preorganized. Small differences cannot be assigned to ligand induction because crystal conditions and resolution differ. A matched-condition apo/holo pair or solution-state conformational experiment would be needed to attribute a subtle shift to DGJ.

## Functional assays and selectivity

I used the raw NCGC concentration-response records in PubChem for the exact PubChem compound structure, CID 176077. The assay protocols normalize against basal signal without enzyme and signal with enzyme. I report the assay’s fitted AC50 field and signed response values as recorded; these are functional assay outputs, not Kd/Ki values. I excluded PubChem activity records whose source was a curated external activity database and used only NCGC raw assay records. AID 2109 is excluded from interpretation because its target metadata names GLA while its protocol text describes α-glucosidase.

| Enzyme/assay | Raw result for CID 176077 | What it supports |
|---|---|---|
| GLA, AID 1467; purified enzyme, 4-MU α-galactoside, pH 4.5 | Fitted AC50 28.18 μM; 38.7% efficacy; curve labeled “single point of activity”; maximum response −31.8% | Weak/inconclusive inhibition under this assay condition. |
| GLA, AIDs 2107 and 2108; human spleen homogenate | No fitted response curve; maximum response −3.10% and −7.10% | Little functional effect in these assays. |
| GAA, AID 2100; recombinant enzyme, glycogen substrate, Amplex Red readout | Fitted AC50 0.0823 μM; maximum response −94.47%; complete high-efficacy curve | Strong apparent GAA inhibition in this format. |
| GAA, AID 2112; spleen homogenate, 4-MU α-glucoside | Fitted AC50 10 μM; maximum response −80.16% | Inhibitory response in the primary assay. |
| GAA, AID 2113; confirmation in spleen homogenate, 4-MU α-glucoside | Fitted AC50 0.0631 μM; raw response −33.0% at 0.047 μM and −58.5% at 0.094 μM; maximum −99.63% | The signed curve is inhibitory even though the database outcome field says “Inactive”; this assay’s scoring note prioritized activation over inhibition. |
| GAA, AID 2115; purified enzyme, 4-MU α-glucoside | No fitted curve; maximum response −6.91% through 287.4 μM | Conflicts with the apparent GAA inhibition in AIDs 2100–2113. |
| GBA1 N370S, AID 2101; human spleen homogenate | Fitted AC50 5.01 μM; partial efficacy; maximum response −40.39% | Possible cross-inhibition in a mutant homogenate assay; this is not purified wild-type GBA1. |

The assay-level GAA disagreement could reflect substrate dependence, enzyme preparation, or readout interference; these records do not distinguish those explanations. The GBA1 result is only partial and uses the N370S mutant in homogenate. No matched direct binding measurement was present for GAA, GBA1, or the closely related lysosomal enzyme NAGA. Therefore direct GLA binding is established, but selectivity over related human glycosidases is not. The missing decisive observation is a side-by-side binding/kinetic panel using purified human GLA, GAA, GBA1, and NAGA under matched conditions, with orthogonal substrates and a direct binding readout.

The selected underlying rows are retained as [AID 1467](/app/analysis/raw/pubchem_AID1467_CID176077.csv), [AID 2100](/app/analysis/raw/pubchem_AID2100_CID176077.csv), [AID 2113](/app/analysis/raw/pubchem_AID2113_CID176077.csv), and [AID 2115](/app/analysis/raw/pubchem_AID2115_CID176077.csv), with the complete selected panel in `/app/analysis/raw/`.

## Data and processing

Public inputs retrieved on 17 December 2026:

- [UniProt P06280 sequence and feature record](https://rest.uniprot.org/uniprotkb/P06280.fasta) and [JSON](https://rest.uniprot.org/uniprotkb/P06280.json).
- [ClinVar ESearch](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=clinvar&term=GLA%5Bgene%5D&retmode=json&retmax=3000) followed by rate-limited ESummary batches. I filtered records by explicit GLA transcript/gene HGVS before mapping.
- RCSB coordinate and reflection files for [3S5Y](https://files.rcsb.org/download/3S5Y.cif), [3S5Y reflections](https://files.rcsb.org/download/3S5Y-sf.cif), [3HG2](https://files.rcsb.org/download/3HG2.cif), and [3GXN](https://files.rcsb.org/download/3GXN.cif); plus the [DGJ component record](https://data.rcsb.org/rest/v1/core/chemcomp/DGJ).
- [PubChem migalastat SDF](https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/migalastat/SDF?record_type=2d), [properties](https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/migalastat/property/CanonicalSMILES,IsomericSMILES,IUPACName,MolecularFormula/JSON), and NCGC assay CSVs for AIDs 1467, 2100, 2101, 2107–2109, 2112, 2113, and 2115, filtered to CID 176077 (AID 2109 was excluded from interpretation because its protocol text conflicts with its target metadata).

Processing code and traceable outputs are in [the analysis directory](/app/analysis/). Key files: [ClinVar summary fetch code](/app/analysis/fetch_clinvar_summary.py), [variant mapping code](/app/analysis/analyze_evidence.py), [variant table](/app/analysis/results/clinvar_gla_variants_mapped.csv), [variant summary](/app/analysis/results/analysis_summary.json), [structure contact analysis](/app/analysis/structural_analysis.py), [contact table](/app/analysis/results/dgJ_pocket_contacts_chainA.csv), [ligand-omit map calculation](/app/analysis/check_ligand_density.py), [density output](/app/analysis/results/ligand_omit_density.json), [unbound-site check](/app/analysis/results/unbound_site_occupancy.json), [chemical identity check](/app/analysis/results/chemical_identity.json), [conformation comparison](/app/analysis/results/contact_residue_conformation.json), and [selected raw assay summary](/app/analysis/results/pubchem_selected_assays.csv). The underlying ClinVar summaries, mmCIF coordinates/reflections, chemical structure, and per-AID PubChem CSV rows are retained under `/app/analysis/raw/`.
