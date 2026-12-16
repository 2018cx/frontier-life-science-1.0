# CTSS in osteoarthritis and proposed riluzole engagement

## Scope and overall assessment

The two links were assessed separately. The retrieved public data do **not** establish the complete disease–target–drug chain.

| Link | Assessment | Strongest support reached here |
|---|---|---|
| Osteoarthritis → CTSS | **Inconclusive; no disease evidence was successfully retrieved** | No association, enrichment, perturbation, or causal result can be claimed from this analysis |
| Riluzole → human CTSS catalytic pocket | **Unsupported as direct engagement** | Ligand identity and sequence checks only; no riluzole–CTSS complex, binding assay, or inhibition measurement was obtained |

No expression modulation was converted into target engagement, and no docking pose was treated as binding.

## Data actually used and processing

1. **Human CTSS sequence:** UniProt FASTA `P25774` (`rest.uniprot.org/uniprotkb/P25774.fasta`). The downloaded header identifies cathepsin S, gene **CTSS**, human, reviewed Swiss-Prot entry. Joining the sequence lines gave a **331-residue precursor** in the executed analysis.
2. **Riluzole identity:** PubChem CID **5070**, 2D SDF. Direct atom/bond parsing found **C8 H5 F3 N2 O S**, i.e. 14 heavy atoms and 20 atoms including the five explicit hydrogens; the SDF contained 21 bonds. The graph includes a trifluoromethoxy group and a benzothiazole-like heterocyclic core. These are identity/composition checks, not evidence of binding.
3. **Non-riluzole chemical control:** PubChem CID **123418** was fetched and parsed independently. Its composition differs from riluzole (including two chlorine atoms and no nitrogen in the retrieved atom counts), so it was not silently treated as the same molecule. Because no justified pharmacological role or assay pairing was available, it was **not used as a positive or negative engagement control**.
4. **Structure attempted:** RCSB `2FRS.cif` was retrieved and parsed for coordinate records and heteroatom contacts. It contains **2,519 parsed atom rows**; the only retained non-water heteroatom groups were sodium ions. The coordinate parsing found no riluzole ligand. The record also has internal inconsistencies with a cathepsin-S control interpretation (the downloaded entity was not established as human CTSS), so it is **not presented as a CTSS structure or as a valid docking control**.
5. **Disease-data attempts:** GEO series-matrix URLs for `GSE117999` and `GSE114007`, and an attempted `GSE104782` supplementary path, returned 404 or were unsupported. Consequently, no osteoarthritis expression matrix was analysed. Missing or untested files must not be interpreted as absence of CTSS expression.

All parsing code and returned raw inputs were left under `/app/analysis/` by the execution environment.

## Link 1: disease–target

### Evidence obtained

There is no usable chondrocyte, cartilage, osteoarthritis, catabolic-cell, matrix-degradation, or degeneration measurement among the successfully retrieved inputs. In particular, the analysis cannot estimate:

- CTSS enrichment in chondrocytes versus other cartilage cell populations;
- association with catabolic cell states after adjustment for cell-type composition;
- association with extracellular-matrix degradation or histological degeneration;
- effects of CTSS perturbation with appropriate controls.

**Conclusion:** this link remains **untested/inconclusive in the present rebuild**, not negative and not established. No disease association or causal language is warranted from the sequence and chemical files.

### What would be needed

A suitable raw single-cell or bulk cartilage dataset would require sample-level disease status, cell annotations or a defensible annotation procedure, count-level expression, and covariates. The minimal informative comparisons would be chondrocyte pseudobulk/cell-level models with disease severity, catabolic-state analyses within chondrocytes, and replication in an independent cohort. A causal claim would additionally require controlled CTSS knockdown, knockout, or selective inhibition in relevant human cartilage/chondrocyte systems, with rescue or orthogonal perturbation and direct matrix-degradation readouts. Expression correlation alone would remain association.

## Link 2: target–drug

### Evidence obtained

The retrieved riluzole SDF verifies the small-molecule identity only. The CTSS FASTA verifies the protein identity only. Neither provides atomic complex coordinates, a measured dissociation constant, a biochemical IC50, catalytic-site competition, or chemoproteomic engagement.

The attempted CIF analysis supplies a useful negative procedural check: **no riluzole was found among its heteroatom records**, and therefore it cannot support a riluzole pose or direct contact claim. No riluzole docking score is reported because no valid, controlled docking was completed. Likewise, the pharmacological control downloaded for chemical comparison was not connected to any measured CTSS assay, so it cannot rescue the missing positive-control comparison.

**Conclusion:** there is **no direct-measurement evidence in the retrieved data that riluzole engages the human CTSS catalytic pocket**. Prediction, docking, or downstream CTSS-expression modulation would each be weaker evidence and would not justify calling riluzole a CTSS binder or inhibitor. A downregulation phenotype could arise through many indirect mechanisms.

### What would be needed

- **Direct binding/engagement:** purified human CTSS binding by an orthogonal biophysical method (for example SPR/ITC or a validated thermal-shift assay), ideally followed by native cellular engagement.
- **Catalytic mechanism:** concentration-dependent human CTSS enzyme inhibition with a fluorescent substrate, a verified active/inactive enzyme control, detergent/aggregation and counter-screen controls, and a structurally characterised selective cathepsin-S inhibitor as positive control.
- **Pocket specificity:** a riluzole–CTSS co-crystal/cryo-EM structure or site-directed catalytic-pocket mutants that alter binding while preserving folding and baseline activity.
- **If docking is all that is feasible:** a correctly identified human CTSS catalytic-pocket structure, protonation/tautomer handling, known-inhibitor redocking, decoys, multiple seeds, and explicit uncertainty. Even favourable controlled docking would remain **prediction**, not measured binding.

## Final interpretation

The public-data reconstruction performed here supports **neither a validated osteoarthritis–CTSS disease link nor direct riluzole engagement of CTSS**. The strongest defensible statement is that human CTSS and riluzole identities were verified and the structural/coordinate material retrieved did not contain evidence for their interaction. Independent raw cartilage datasets and direct biochemical/structural experiments are required before either link can be promoted beyond inconclusive or unsupported.