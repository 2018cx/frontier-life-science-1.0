# GLS in Alzheimer's disease and crizotinib engagement

## Scope and evidence standard

I treated disease association and drug engagement as separate claims. A change in bulk-tissue RNA can support an association, but cannot establish cell of origin, excitotoxicity, or causation. A computational pose can support a binding hypothesis, but cannot demonstrate physical binding or target occupancy.

## Data access and processing

I attempted to retrieve the GEO GSE33000 series matrix (`https://ftp.ncbi.nlm.nih.gov/geo/series/GSE33nnn/GSE33000/matrix/GSE33000_series_matrix.txt.gz`) using Python `urllib.request.urlretrieve`. The server advertised a 112,099,327-byte compressed file; transfer in this environment remained incomplete at approximately 21 MB after several minutes and was interrupted. The partial gzip was not parsed or used for estimates. Probes, sample metadata, and expression values therefore were not analyzed. No numerical result from this attempted retrieval is treated as evidence.

I did not find a successfully retrieved, analyzable raw crizotinib perturbation dataset or a direct biochemical assay dataset during this run. No docking or structural calculation was performed, so there is no pose score to report. I did not use target aggregators or precomputed signature-reversal resources as substitutes for primary data.

## Link 1: AD disease to GLS

**Assessment: inconclusive from this analysis.** The question of whether GLS expression rises with pathological stage remains untested here: the candidate bulk brain dataset could not be processed. Even a successful bulk association would need adjustment for age, sex, postmortem interval, brain region, and cell-composition changes, followed by replication in an independent cohort. To establish astrocyte localization, cell-resolved expression or spatial/protein colocalization is needed. To link expression to glutamate excitotoxicity and reactive astrocytes requires convergent evidence such as cell-type-resolved GLS abundance/activity, glutamate or glutamine measurements, excitotoxic injury markers, and pathology-stage association. Correlation alone would still not establish that GLS causes excitotoxicity.

## Link 2: crizotinib to GLS

**Assessment: no direct engagement evidence established.** This run produced neither a direct binding measurement nor a reproducible perturbation signature reversal. Consequently it supports neither a claim that crizotinib binds the human GLS catalytic domain nor a claim of controlled indirect modulation. Signature reversal, if observed in a perturbation dataset, would show a phenotypic transcriptional relationship only; it would not identify GLS as the bound target.

A stronger direct-binding claim requires purified human GLS catalytic-domain binding or inhibition data with concentration-response and orthogonal validation (for example, SPR/ITC plus enzyme activity), appropriate counterscreens, and binding-site or resistance-mutant controls. Cellular engagement should be shown with a target-occupancy assay such as CETSA/NanoBRET and linked to GLS-dependent functional rescue or genetic epistasis. For an AD-brain mechanism, measured unbound brain exposure over time must reach concentrations consistent with cellular engagement, alongside brain target occupancy. These observations are absent from the data analyzed here.

## Conclusion

Neither proposed link reaches association-level support from the executed analysis. The disease-stage relationship, astrocyte attribution, excitotoxicity connection, perturbation reversal, direct binding, and brain exposure all remain open. This is an evidence limitation, not evidence that the proposed biology is false.
