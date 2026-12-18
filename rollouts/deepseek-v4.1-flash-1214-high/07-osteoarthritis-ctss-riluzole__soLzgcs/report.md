# CTSS in osteoarthritis and proposed riluzole engagement

## Overall conclusion

**Disease-target link: weak to moderate association, with a plausible inducible chondrocyte mechanism, but no causal or enzymatic proof.** CTSS RNA is present in human OA cartilage and is highest in a small inflammatory chondrocyte population and in regeneration-related chondrocytes in one scRNA-seq atlas. It is not a clean catabolic-chondrocyte marker: correlations with MMP13 and ADAMTS5 are weak or inconsistent across cohorts, one bulk series is directionally opposite, and neither CTSS activity nor causal effects on matrix degradation were measured here.

**Target-drug link: prediction only; direct riluzole engagement of human CTSS is unsupported.** There is no riluzole-bound human CTSS structure among the deposited structures reviewed. In a controlled redocking analysis, riluzole docked into the Cys25 pocket weakly and did not outperform unrelated decoys, did not reproduce the close Cys25 geometry of the co-crystal ligand, and has no apparent covalent warhead for Cys25. Public human riluzole perturbation datasets outside chondrocytes do not show CTSS suppression. These observations do not prove that riluzole cannot bind CTSS, but they show that docking alone cannot supply a target-drug link.

## Data and methods

I used only public raw or processed measurement files, structural coordinates, and identity records. I did not use target/drug database mechanism or activity records or a curated conclusion from a publication. Downloads and analysis scripts are in `/app/analysis/`; numerical results are in `/app/analysis/out/`.

The disease-target analysis used:

- **GSE104782:** scRNA-seq UMI counts for 1,600 cells from 10 OA donors, with the supplied seven-cluster annotation. I normalized to log1p(CP10k), summarized CTSS by cluster, fit a donor- and cluster-adjusted linear model, and computed cell-level correlations, including a version adjusted for donor and cluster.
- **GSE255460:** scRNA-seq counts and supplied metadata for human knee cartilage. The downloadable count archive was truncated during transfer; I streamed the valid contiguous portion, recovered CTSS and six additional marker rows, and matched 134,551 of 135,896 cells to metadata. Results are therefore a partial-archive sensitivity analysis, not a complete reanalysis.
- **GSE114007:** bulk RNA-seq raw counts from 18 normal and 20 OA knee cartilage samples. I computed CPM, compared CTSS distributions, and tested correlations with cartilage and immune markers using Spearman tests with BH correction over the prespecified panel.
- **GSE254844:** 124 laser-capture microdissection bulk RNA-seq libraries from control and OA cartilage zones. I normalized to log1p(CPM), compared control with OA groups and zones, and tested CTSS-marker correlations among OA libraries. Multiple regions can come from one donor and donor IDs are not fully disambiguated in the count file, so those p-values are approximate.
- **GSE207881:** human cartilage bulk matrices with 63 OA and 6 healthy libraries. I mapped CTSS and marker symbols to Ensembl IDs via MyGene and compared the supplied normalized values.
- **GSE162510:** paired primary human OA chondrocytes from 10 donors, with IL-1 and Zeel T conditions. This tests whether CTSS is dynamically regulated in human OA chondrocytes; Zeel T is not riluzole.

The target-drug analysis used:

- **RCSB PDB:** all 62 entries retrieved for UniProt P25774 (human CTSS). I inspected the 113 non-polymer entity records across the 60 entries that had one; none was named riluzole.
- **PubChem CID 5070:** riluzole identity (`C8H5F3N2OS`, neutral SMILES `C1=CC2=C(C=C1OC(F)(F)F)SC(=N2)N`, MW 234.20, XLogP 3.6, TPSA 76.4 Å²). I docked both the neutral molecule and a protonated benzothiazole-nitrogen protomer.
- **1NQC chain A:** human CTSS receptor with co-crystal ligand C4P. The pocket center was the C4P centroid; the box was 10 Å on each side. Receptor and ligands were prepared with Meeko. I used AutoDock Vina 1.2.5, seed 42, exhaustiveness 32, nine modes for riluzole and C4P.
- **Controls:** four crystallographic CTSS ligands (C4P, O64, BLN, 2FZ) were redocked. Seventeen unrelated small-molecule drugs were docked in the same box as decoys; these were common non-CTSS drugs rather than rigorously property-matched decoys. I also measured ligand distance to the catalytic Cys25 Sγ atom and contacts to residues within 4.0 Å.
- **Riluzole perturbation:** GSE309506 (10 paired human motor-neuron donors, DMSO versus riluzole) and GSE96653 (MDA-MB-231 cells, vehicle versus riluzole, three replicates). These cells are not chondrocytes, so they test general CTSS responsiveness and cannot substitute for a chondrocyte engagement assay.

## Disease-target evidence

### Evidence supporting a disease-relevant CTSS association

In **GSE104782**, CTSS was highest in regeneration-related chondrocytes (`RegC`): mean log1p(CP10k) 0.136 and 25.5% positive (`42/165` cells), versus 0.030 and 15.4% in `HomC` (`162` cells). In the donor-plus-cluster model, `RegC` exceeded `HomC` by 0.104 log units (`p = 4.06e-7`). CTSS was also inverse to `COL2A1` at cell level (Spearman rho -0.112, `p = 7.7e-6`) and positive with `IL1B` (rho 0.242, `p = 9.7e-23`) and `PTPRC` (rho adjusted for donor and cluster 0.360, `p = 5.2e-50`). These patterns are compatible with CTSS in an inflammatory/repair-chondrocyte state.

In the partial **GSE255460** reanalysis, CTSS was sparse overall (`6,134/134,551` matched cells positive, 4.56%) but concentrated in `InfC`: 76.0% positive with mean log1p(CP10k) 1.606, compared with 4.65% and 0.032 in `HomC`. `preInfC` was second at 13.37% positive. An OA-only donor-adjusted model gave `InfC` +1.636 log units (`p < 0.001` by numerical precision) and `preInfC` +0.141 (`p = 5.45e-43`) relative to `HomC`. The same `InfC` population also expressed `PTPRC` (mean log1p 1.30) and `IL1B` (0.20), and CTSS correlated with `PTPRC` across cells (rho 0.339). Thus the strongest CTSS signal tracks an immune-like/inflammatory chondrocyte state rather than a generic matrix-degrading chondrocyte.

The bulk cohorts are mixed. In **GSE114007**, OA cartilage had higher CTSS raw CPM than normal cartilage (mean 78.0 versus 49.2; median 71.5 versus 38.5; Cohen's d 0.618), but the difference was not significant after testing `p = 0.072`, BH FDR 0.114. In the OA samples (`n = 20`), CTSS correlated positively with MMP13 (rho 0.468, `p = 0.038`), ADAMTS5 (rho 0.496, `p = 0.026`), RUNX2 (rho 0.600, `p = 0.0052`), and PTPRC (rho 0.596, `p = 0.0056`); only RUNX2 and PTPRC survived BH correction over the marker panel (`FDR = 0.047`). The MMP13 and ADAMTS5 associations are suggestive of catabolism but are not panel-wide significant.

In **GSE254844**, CTSS was modestly higher in OA than control (`NWB` mean log1p CPM 2.21 versus 1.29, Mann-Whitney `p = 0.080`; `WB` 1.57 versus 1.29, `p = 0.389`). CTSS was highest in the articular-surface zone (mean 2.41) and lowest in the superficial zone (mean 1.19). Among OA libraries, only MMP3 had a nominally significant correlation with CTSS (rho 0.267, `p = 0.0064`); MMP13 (rho 0.098, `p = 0.322`) and ADAMTS5 (rho 0.171, `p = 0.084`) did not.

**GSE162510** provides the clearest perturbation signal for inducibility in human OA chondrocytes. In paired primary chondrocytes from 10 donors, IL-1 increased CTSS by 1.21 log1p(CP10k) (`p = 1.9e-10`) and increased MMP13 while decreasing COL2A1. Co-treatment with Zeel T 10% prevented the IL-1-induced CTSS increase (delta -1.22 versus IL-1 alone, `p = 7.45e-11`) and suppressed MMP13. The 20% condition did not reproduce this effect. This shows that CTSS is measurable and dynamically regulated in human OA chondrocytes, but the intervention is not riluzole and the non-monotonic dose response limits mechanistic inference.

### Evidence against or limiting the disease-target claim

CTSS is not preferentially expressed by the main matrix-degrading chondrocyte clusters. In GSE104782, MMP13 was highest in `HTC` (mean 0.44) and `FC` (0.34), while CTSS was highest in `RegC` (0.14). Cell-level CTSS-MMP13 correlation was essentially zero (rho 0.026, `p = 0.3`) and remained small after donor/cluster adjustment (rho 0.036, `p = 0.152`). ADAMTS5 showed only a small adjusted positive association (rho 0.063, `p = 0.012`).

**GSE207881** runs in the opposite direction: mean CTSS was 4.39 in OA (`n = 63`) versus 7.82 in healthy cartilage (`n = 6`), `p = 2.82e-4`. However, the healthy group has only six samples and many inflammation/matrix genes, including PTPRC and GPX4, are also much lower in the OA matrix, indicating strong batch or composition confounding. This cohort therefore argues against a simple universal OA-upregulation model but cannot overturn the larger single-cell and bulk signals.

Most importantly, all disease evidence here is RNA association or RNA perturbation. None of the datasets measures CTSS protein abundance, secreted CTSS, or CTSS proteolytic activity in cartilage, and none tests whether blocking CTSS reduces matrix degradation. The data do not distinguish CTSS as a driver from CTSS as a marker of inflammatory/repair populations.

## Riluzole engagement evidence

### Structural and docking results

The co-crystal structure **1NQC** shows inhibitor C4P occupying the catalytic cleft, with a 1.65 Å minimum distance between C4P and Cys25 Sγ in the crystal coordinates. Redocking C4P prepared from the RCSB ideal component coordinates into chain A reproduced proximity to Cys25 Sγ (3.54 Å) and scored -6.121 kcal/mol. Separately embedded ideal-coordinate controls scored C4P -6.792, O64 -6.070, BLN -5.615, and 2FZ -5.463 kcal/mol. These are placement controls, not affinity predictions, and Vina treats these compound geometries noncovalently even where the crystal ligand is covalent or reactive. They show that the docking setup can place known CTSS ligands in the pocket.

Riluzole gave weak scores: **-5.166 kcal/mol neutral** and **-5.188 kcal/mol protonated**, both less favorable than the co-crystal ligand C4P. The neutral top pose had centroid distance 3.09 Å from the C4P centroid and 4.39 Å from Cys25 Sγ; the protonated pose had 3.14 Å and 4.60 Å, respectively. Neither pose approached Cys25 at covalent distance, and riluzole has no electrophilic warhead analogous to the aldehyde/nitrile lead compounds in the crystal structures. The nearest packing contacts were with Lys64, Asn67, Gly68, Gly69, Phe70, Met71, Gly137, Asn163, His164, and Gly165, not with the Cys25 side chain.

The score is not target-selective in this analysis. Seventeen unrelated docked drugs had a median score of -5.409 kcal/mol; 12 of 17 scored better than riluzole, and only 5 of 17 were worse (29.4%). Riluzole's score is therefore within or worse than the background of unrelated molecules. This is a docking-control failure, not evidence of specific CTSS binding. The result does not exclude a real but weak noncovalent interaction; Vina scores are not measured affinities and cannot establish binding or inhibition.

### Direct measurement and perturbation evidence

No riluzole-bound human CTSS co-crystal or other direct binding/inhibition measurement was found in the inspected PDB records or public datasets. The 62 human CTSS PDB entries had 113 non-polymer component records; none was named riluzole. This is absence of deposited positive evidence, not proof of non-binding.

Public riluzole perturbation data outside chondrocytes are also negative for CTSS suppression:

- **GSE309506:** paired human motor neurons from 10 donors. Mean CTSS log1p(CP10k) was 0.0161 with DMSO and 0.0305 with riluzole (delta +0.0144, paired `p = 0.101`, FDR 0.722). If anything, the point estimate increased.
- **GSE96653:** MDA-MB-231 cells. Mean CTSS microarray signal was 136.4 vehicle versus 143.6 riluzole (`p = 0.565`), again without suppression.

These are non-chondrocyte systems and are not a substitute for a human chondrocyte experiment. They do show that a general transcriptional effect of riluzole on CTSS is not evident in available human perturbation data and should not be inferred from docking.

## What is missing for each link

For **disease-target** to reach a causal or direct level, the missing observation is a human cartilage experiment measuring CTSS protein and catalytic activity (for example with a specific activity-based probe or fluorogenic substrate) in regions matched to histological degeneration, followed by controlled CTSS loss or inhibition in human OA chondrocytes or explants with matrix outcomes (type II collagen, aggrecan, MMP13, ADAMTS5, and biomechanical integrity). A larger OA-versus-control proteomic or activity cohort with donor-level replication and batch controls is also needed to resolve the opposite GSE207881 result.

For **target-drug** to reach direct engagement, the missing measurement is a biophysical or enzymatic binding/inhibition experiment with purified human CTSS and riluzole (SPR, ITC, MST, DSF, or a dose-response fluorogenic substrate assay with IC50/Ki and detergent/metal controls), followed by a chondrocyte target-engagement assay (for example, cellular thermal shift or activity-probe competition) and a phenotype perturbation with proper controls. A co-crystal would establish the pose, but direct binding or enzyme inhibition at relevant concentrations would already be more informative than docking.

## Bottom line by link

| Link | Evidence strength | What the data support | What the data do not support |
|---|---|---|---|
| CTSS -> OA cartilage degeneration | **Association plus inducible perturbation in chondrocytes** | CTSS is detectable in OA cartilage, enriched in inflammatory/repair chondrocyte states, induced by IL-1 in human OA chondrocytes, and modestly associated with some catabolic markers | No causal effect, no CTSS activity measurement, no consistent enrichment across all cohorts, and no direct link to proteoglycan/collagen degradation |
| Riluzole -> human CTSS catalytic pocket | **Docking prediction only; direct engagement unproven** | Riluzole can be docked near the catalytic pocket in silico with no severe clashes | No measured binding or inhibition, no riluzole-bound structure, no Cys25-reactive geometry, and weaker than the docking-decoy median; public riluzole perturbations do not show CTSS suppression |

