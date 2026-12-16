# AAK1–COVID-19–baricitinib: evidence audit

## Bottom line

| Link | Evidence obtained in this analysis | Strength | Conclusion |
|---|---|---|---|
| AAK1 as a host dependency or functional target in SARS-CoV-2 infection | No raw infection transcriptomics, proteomics, or genetic-dependency measurements were successfully obtained or analysed. | **No evidentiary grade assigned** | The disease–target link is **not established here**; this is not evidence against AAK1. |
| Direct engagement of the human AAK1 kinase domain by baricitinib | I verified the supplied drug's chemical graph and inspected a human AAK1 kinase-domain crystal structure, but that structure contains a different ligand and there is no baricitinib binding measurement in the retrieved data. | **Identity and structural-tractability evidence only** | Direct AAK1 engagement is **not established here**. |
| Full published chain | Neither required link was demonstrated by the executed analysis. | **Unsupported by the data analysed here** | The triplet cannot be treated as proven on the basis of this audit. |

## Data used and processing

1. **Human AAK1 sequence:** UniProt FASTA for `Q2M2I8` (`AAK1_HUMAN`) was fetched directly from `rest.uniprot.org`. After removing the header and whitespace, the sequence was **961 amino acids**. The returned sequence contained `HRD` beginning at residue **174** and `DFG` beginning at residue **194** (1-based string positions), consistent with a protein-kinase catalytic region. These are sequence annotations derived from the fetched FASTA, not infection or binding evidence.

2. **Drug identity:** PubChem 3D SDF for **CID 44205240**, the baricitinib candidate, was parsed directly. Its connection table contained **43 atoms**, including **26 heavy atoms** and **17 hydrogens**, giving **C16H17N7O2S**. Summing standard average atomic weights for that parsed formula gave **371.419 Da** (about **371.42 g/mol**). The record has one component and no defined atom stereocentres in the returned tags. This establishes what chemical graph was analysed; molecular formula alone is not a unique identification assay and provides no target-affinity information.

3. **Human AAK1 structure:** PDB/mmCIF entry **5L4Q** was fetched from RCSB. Its raw metadata identify the polymer as **AP2-associated protein kinase 1**, link it to UniProt **Q2M2I8**, specify **X-ray diffraction**, and report a refinement resolution of **1.9700 Å**. The deposited construct sequence contains the same AAK1 catalytic motifs seen in the UniProt sequence. Thus, the structure is a genuine human AAK1 kinase-domain structural anchor.

   Crucially, the non-polymer ligand is annotated **LKB**, with the chemical description `N-[5-(4-cyanophenyl)-1H-pyrrolo[2,3-b]pyridin-3-yl]pyridine-3-carboxamide` and formula weight **339.350 Da**. It is not identified as baricitinib and has a different chemical description and mass from the retrieved baricitinib graph. This entry therefore demonstrates that an AAK1 kinase-domain/ligand co-structure exists, **not that baricitinib binds AAK1**.

All retrieved text and executed JavaScript are preserved under `/app/analysis/` by the collection system.

## 1. Disease–target link

### Evidence for and against

No quantitative disease-link result was produced. I attempted to reach raw human data associated with GEO series GSE147507, but the available uncompressed-text interface did not accept the compressed count file or matrix directory. Consequently, I have **no infection-associated AAK1 expression estimate, effect size, dependency score, screen rank, or controlled perturbation result** to report.

The AAK1 sequence and crystal structure establish molecular identity only. Neither viral association nor host dependency follows from the existence of a kinase domain or from another ligand occupying it. The antiviral wording in the crystallographic citation metadata was not used as evidence for the disease link.

### Missing observation and required strength

To support **dependence**, raw measurements would need to show that controlled AAK1 perturbation changes an infection-relevant readout relative to non-targeting and unrelated-target controls, with an AAK1-specific rescue or an equivalent specificity test. Independent perturbations and biological replication would strengthen the result. Expression changes in infected human samples could support **association**, but would not by themselves establish dependency. A mechanistic rescue distinguishing catalytic from scaffolding functions would be needed before calling AAK1 a causal functional target rather than a screen hit.

## 2. Target–drug link

### Evidence for

The chemical identity anchor is sound within the limits of SDF parsing: the analysed candidate has the expected elemental composition and a chemically complete connection table. Separately, 5L4Q provides direct experimental evidence that a ligand can be captured in a human AAK1 kinase-domain structure.

### Evidence against treating this as engagement

There is no retrieved baricitinib–AAK1 co-structure, purified-protein binding signal, affinity constant, kinase-domain inhibition curve, or orthogonal target-engagement measurement. The AAK1 co-structure contains **LKB**, not baricitinib. No docking, rescoring, or similarity calculation was performed, and none would convert these observations into measured binding. Likewise, inhibition of another kinase or a cellular antiviral effect would not demonstrate direct AAK1 engagement without an AAK1-specific measurement.

### Missing observation

The decisive observation would be a concentration-dependent physical binding signal between identity-verified baricitinib and purified human AAK1 kinase domain, accompanied by appropriate controls and quantified affinity. An independently validated AAK1 co-structure with unambiguous ligand density, or concordant orthogonal direct-binding measurements, would provide strong convergence. Enzyme inhibition would add functional support but, by itself, should be labelled inhibition rather than automatically equated with direct physical binding.

## Conclusion and limitations

This audit supports **AAK1 and baricitinib identity**, and confirms that experimental human AAK1 kinase-domain structural data exist. It does **not** rebuild either the SARS-CoV-2 dependency link or direct baricitinib engagement. The unavailable raw infection dataset is an access limitation, not a negative biological result, and 5L4Q must not be promoted to evidence for baricitinib binding. Accordingly, the full AAK1–COVID-19–baricitinib chain remains **unproven by the evidence analysed here**, with no association, perturbation-with-controls, direct-binding, or independent-convergence grade warranted for either link.