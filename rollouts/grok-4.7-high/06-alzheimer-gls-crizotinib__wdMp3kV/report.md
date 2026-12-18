# GLS in Alzheimer's disease, and crizotinib engagement

Two links were tested from public measurements rather than from a prior target-drug conclusion. Neither link is supported at the level the proposed mechanism needs.

**Disease–target.** In postmortem human brain, GLS transcript does not rise with Braak stage. Where a stage association exists, it is a decrease, and it tracks neuronal rather than astrocyte markers. Strength: multi-cohort association with covariates and marker controls. Not causal, and not evidence that GLS drives glutamate excitotoxicity or astrocyte reactivity.

**Target–drug.** Crizotinib is not present in any deposited human GLS structure. Its scaffold does not match the thiadiazole ligands that occupy the GLS allosteric interface, and a 250 nM, 24-hour crizotinib treatment does not change GLS RNA in ROS1-fusion lung lines. A cross-system comparison of a hippocampal high-Braak signature with that crizotinib response is concordant, not inverse. Strength of a direct-engagement claim: absent. The perturbation result is a controlled transcript measurement in the wrong tissue and does not show GLS modulation.

## Data and processing

**Brain expression.** GEO series matrices were parsed locally.

- GSE1297: hippocampus CA1, Affymetrix HG-U133A (GPL96), 31 donors. Braak, NFT, MMSE, age, sex, and PMI are in the sample table. GLS probes from the GPL96 annotation (9 Aug 2016): 203157_s_at, 203158_s_at, 203159_at, 211414_at, 221510_s_at. Values were already on a compressed scale (probe medians below 40) and were not re-logged.
- GSE48350: four cortical/hippocampal regions, HG-U133 Plus 2.0 (GPL570), 253 arrays. Braak stage is recorded for 80 samples (AD cases). Processing note in the matrix: GC-RMA, values below 0.01 set to 0.01, per-chip 50th percentile, then per-gene normalization to the median. GLS probes add 223079_s_at, 223080_at, and 241034_at. Because each gene is scaled to its own median, a coefficient is a relative shift, not an absolute abundance change. Age and sex were covariates. Controls and young brains have no Braak field, so they were excluded from the stage model rather than imputed as zero.
- GSE106241: inferior temporal cortex, custom Agilent 8x60K exon array (GPL24170), 60 samples, Braak 0–6. The platform SOFT table maps FILL_23_P39766 to GLS (NM_014905). A second GLS probe, FILL_33_P3379916, is annotated on the platform but is absent from the series matrix. Intensities were log2-transformed. Models included age, sex (coded 1 = female, 2 = male), RNA-quality score, and APOE ε4 copy number.
- GSE29652: GFAP-positive astrocytes laser-captured from temporal cortex, 18 samples in Braak bins I–II, III–IV, and V–VI (n = 6 each), GPL570. No age or sex fields. Each probe was log2-transformed only if its own median exceeded 40, because some probes were already logged and others were linear.

Stage models were OLS of expression on numeric Braak, with HC3 robust standard errors. Unadjusted Spearman correlation was reported beside the adjusted slope. Partial Spearman correlations are Pearson correlations of rank residuals after the named covariates.

**Crizotinib perturbation.** GSE239844 stores, for seven ROS1-fusion lung adenocarcinoma lines (CUTO23, 27, 28, 33, 37, 38, 78), three DMSO and three 250 nM crizotinib replicates at 24 hours, plus a precomputed log2 fold change. Per-sample expression columns were re-read. The file's fold change is approximately the control-versus-drug contrast (correlation −0.91 with log2[(mean crizotinib+1)/(mean DMSO+1)]). The drug-versus-control direction was recomputed. A linear model of log2(expression+1) on treatment plus cell-line indicators, HC3 errors, pools the seven lines (42 samples for genes present in every line).

**Structures and chemistry.** PubChem CID 11626560: crizotinib, C21H22Cl2FN5O, InChIKey KTEIFNKAUNYNJU-GFCCVEGCSA-N. RCSB search of polymer entities whose source gene is GLS returned 53 entries. Ligand names were read from the RCSB GraphQL entry records. Coordinates used for the site description were 7SBN (human GAC Y466W with L-glutamine, closed conformation, 2.14 Å, UniProt O94925 residues 72–598) and 3UO9 (human GAC with glutamate and BPTES, 2.30 Å). 5U0I is the ankyrin-repeat tail (residues 551–669), not the catalytic domain. Substrate-binding residues were taken from UniProt O94925 and checked against HETATM GLN in 7SBN chain A. Morgan fingerprints (radius 2, 2048 bits) compared the PubChem isomeric SMILES of crizotinib with ideal SDF files for ligands co-deposited with GLS.

**What was not obtained.** GSE125050 (sorted superior-frontal-gyrus neurons, astrocytes, microglia, and endothelia, with Braak scores) is the right cell-type test, but the 33 MB supplementary archive did not finish downloading from NCBI during this run (about 2 MB received, with repeated stalls and HTTP 503 on ranged requests). Single-nucleus archives GSE160936, GSE148822, and GSE188545 are 0.7–4.7 GB and were not retrieved. LINCS L1000 identifies crizotinib as BRD-K78431006 (112 consensus signatures, mostly cancer cell lines, 6 or 24 h, 0.04–10 µM), and GLS (Entrez 2744) is an inferred rather than landmark gene. The Level 5 matrix that would contain it is about 20 GB (GSE92742) and was not downloaded, so no L1000 z-score for GLS is reported.

## Link 1. GLS versus Braak stage, excitotoxicity, and astrocyte reactivity

### Stage association

GSE1297, hippocampus, mean of five GLS probes, n = 31, covariates age, sex, PMI:

- Spearman ρ = −0.256, p = 0.165
- adjusted slope per Braak unit = −0.108 (HC3 SE 0.066, p = 0.112, 95% CI −0.242 to 0.027)

Three of the five probes, modeled separately, do fall with Braak stage: 203158_s_at ρ = −0.535, adjusted p = 0.0029; 203159_at ρ = −0.493, adjusted p = 0.0016; 203157_s_at ρ = −0.314, adjusted p = 0.016. The two remaining probes do not (211414_at p = 0.91; 221510_s_at p = 0.56). The probe-level decreases are real in this small cohort. They are decreases, not the proposed increase, and they are not shared by every GLS probe.

GSE106241, inferior temporal cortex, one GLS probe, n = 60, covariates age, sex, RNA quality, APOE ε4:

- Spearman ρ = −0.289, p = 0.025
- adjusted slope = −0.049 (SE 0.097, p = 0.62, CI −0.244 to 0.146)

The unadjusted negative correlation is sensitive to the covariates. Mean log2 intensity by Braak bin was 12.90 (Braak 0–2, n = 28), 12.14 (3–4, n = 13), and 12.34 (5–6, n = 19). In the same model, GFAP rose with Braak (ρ = 0.476, p = 1.2×10⁻⁴; adjusted slope 0.192, p = 0.031). SNAP25 fell on the unadjusted test (ρ = −0.300, p = 0.020) but not after covariates (p = 0.33). So a reactivity marker moves in the proposed direction in this cohort while GLS does not, once age, sex, RNA quality, and APOE are included.

GSE48350, 80 samples with a recorded Braak stage, per-gene median-normalized GC-RMA, age and sex:

- mean of eight GLS probes: ρ = −0.181, p = 0.108; adjusted slope −0.0012 per Braak unit, p = 0.95
- no individual GLS probe had an adjusted p below 0.14
- region splits were small (entorhinal cortex 15, hippocampus 19, post-central gyrus 25, superior frontal gyrus 21) and none showed an adjusted GLS increase. Hippocampus was nominally negative (ρ = −0.485, p = 0.035; adjusted p = 0.35)

GSE29652, captured astrocytes, n = 18, no covariates available:

- mean GLS: ρ = −0.079, p = 0.76; slope −0.28 per bin step, p = 0.82
- GFAP itself was not associated with the Braak bin (ρ = 0.079, p = 0.76)

Across four cohorts the consistent result is the absence of a positive Braak slope. The only adjusted negative slopes are three probes in the 31-sample hippocampal series.

### Is the GLS signal astrocytic or a neuronal-composition effect?

Within samples, GLS moves with the synaptic marker SNAP25 and against GFAP.

- GSE1297: GLS vs SNAP25 ρ = 0.800 (p = 6.8×10⁻⁸); partial ρ given age, sex, PMI = 0.784. GLS vs GFAP ρ = −0.353 (p = 0.051); partial ρ = −0.381. GLS vs the astrocyte glutamate transporter SLC1A2 ρ = −0.164 (p = 0.38).
- GSE48350 (Braak-annotated samples): GLS vs SNAP25 ρ = 0.774 (p = 3.8×10⁻¹⁷); partial ρ given age and sex = 0.746. GLS vs GFAP ρ = −0.312 (p = 0.0048); partial ρ = −0.248.
- GSE106241: GLS vs SNAP25 ρ = 0.942 (p = 3.7×10⁻²⁹); partial ρ = 0.937. GLS vs GFAP ρ = −0.690 (p = 1.1×10⁻⁹); partial ρ = −0.660. GLS vs AQP4 ρ = −0.456 (p = 2.5×10⁻⁴). GLS vs SLC1A2 ρ = 0.089 (p = 0.50).

After residualizing GLS and Braak on SNAP25 (and the demographic covariates), the partial correlation of GLS with Braak is 0.158 (p = 0.40) in GSE1297, −0.057 (p = 0.62) in GSE48350, and −0.044 (p = 0.74) in GSE106241. The hippocampal probe-level decline is therefore not detectable once a neuronal marker is held constant. In the captured-astrocyte series, which removes most neuronal RNA by design, GLS has no Braak association, and its correlation with SNAP25 is negative and not significant (ρ = −0.414, p = 0.088, n = 18).

GFAP, the reactivity marker used as a positive control, is not uniformly increased either. It is up with Braak in GSE1297 (ρ = 0.461, adjusted p = 0.039) and GSE106241 (above), but not in GSE48350 (ρ = 0.142, adjusted p = 0.95) or in the captured astrocytes. C1QA is nominal only in GSE106241 (ρ = 0.281, adjusted p = 0.054).

### Excitotoxicity

No glutamate concentration, NMDA-evoked current, or enzyme-activity measurement was analyzed. Transcripts that would be expected to move if the claim were a bulk increase in astrocytic glutamate production or uptake do not move with GLS: SLC1A2 and SLC1A3 are uncorrelated or only weakly related, and GLUL is not consistently up with Braak. GLS tracking SNAP25 is the opposite of an astrocyte-restricted excitotoxic program. It is also compatible with GLS being expressed in neurons and falling as neuronal RNA is lost. That is an association with composition, not a demonstration that GLS causes excitotoxicity.

### Cell type left unresolved

Sorted or single-nucleus counts are required to separate “GLS falls because neurons are lost” from “GLS rises inside remaining astrocytes.” GSE125050 has those sorted populations and Braak scores, but the count archive was not retrieved. Until that, or an equivalent nucleus-level matrix, is quantified, the cell-autonomous claim is untested. The bulk and captured-astrocyte data already contradict a simple up-regulation of GLS with stage.

**Link strength.** Association, replicated as a non-increase in four datasets, with covariate adjustment and with neuronal-marker controls. The proposed up-regulation is not supported. Causal status: not established. Missing observation: GLS quantified inside astrocytes and neurons from the same donors across Braak stage, plus a protein or activity measurement. Either could reverse the transcript-level conclusion; neither is in hand.

## Link 2. Does crizotinib engage the GLS catalytic domain?

### Deposited structures

None of the 53 GLS-gene PDB entries contains crizotinib. Ligands that are present fall into three groups: the substrate or product (glutamine in 7SBN, 7SBM, 3VP0, 8SZJ; glutamate in 3CZD, 3SS5, 3UNW, 3VP1), the mechanism-based substrate analog 5-oxo-L-norleucine (4O7D), and a large family of symmetric or pseudosymmetric thiadiazole / pyridazine phenylacetamides at the dimer interface (BPTES as 04A in 3UO9 and several later entries; UPGL00004-like and related chemotypes in the 5xxx, 6xxx, 7xxx, and 8xxx series). One unrelated heterocycle, HZO in 8GWR, is also present. 5U0I and 5U0J are the C-terminal ankyrin repeats, not the catalytic core.

In 7SBN chain A, the bound glutamine (HETATM, 10 atoms) sits in a pocket about 3.8 × 5.6 × 5.0 Å. Residues with an atom within 4.5 Å are Tyr249, Gln285, Ser286, Asn335, Glu381, Asn388, Tyr414, Cys418, Trp466, Gly483, and Val484. UniProt O94925 annotates 286, 335, 381, 388, 414, 466, and 484 as substrate-binding positions. Those seven are among the contacts, so the numbering of this construct matches the catalytic site.

In 3UO9, BPTES (residue 04A, chains B and C, 35 atoms in chain B) contacts Lys320, Leu321, Phe322, Leu323, Asn324, Glu325, and Tyr394. None of those residue numbers are in the glutamine-contact set. The allosteric inhibitor and the substrate occupy different sites. Crizotinib was not modeled into either site. Docking would not convert this negative structural survey into a binding measurement.

### Chemical similarity

Morgan Tanimoto similarity of crizotinib to the co-crystal ligands is low. The highest value is 0.110, against the small thiadiazole Q9S; BPTES itself (04A) is 0.043. Glutamine is 0.026 and glutamate is 0.026. Crizotinib contains a 2-aminopyridine, a pyrazole, a piperidine, and aryl Cl/F. It does not contain a thiadiazole or a primary amide, the features repeated across the allosteric GLS series. Its PubChem 3D conformer spans about 12.2 × 7.4 × 5.2 Å (30 heavy atoms). Glutamine’s bound span is about 3.8 × 5.6 × 5.0 Å. BPTES spans about 19.6 × 8.5 × 4.4 Å. A rigid PCA overlay gave mean nearest-neighbor distances of 1.6 Å versus glutamine and 1.8 Å versus BPTES; with unequal atom counts that number is not evidence of a shared pose.

Similarity and shape are not binding. They only say crizotinib does not resemble the ligands already shown to occupy GLS.

### Perturbation

In GSE239844, pooled across seven lines, log2(GLS+1) changed by −0.013 with 250 nM crizotinib (HC3 SE 0.157, p = 0.94, CI −0.33 to 0.31). Per line, the drug-versus-control log2 ratio ranged from −0.38 to +0.81, with three lines down and four up. GLS2 was similarly null (beta 0.096, p = 0.44).

The same model detects other changes, so the data are not globally flat. GAPDH fell (beta −0.821, p = 4.6×10⁻⁸). GLUL rose in every line (beta 0.618, p = 1.3×10⁻⁶). AQP4 rose where it was detected (beta 2.75, p = 5.5×10⁻⁷), from a low baseline. MET, a kinase crizotinib can inhibit, was not consistently reduced (beta −0.324, p = 0.078). ROS1 RNA itself did not fall (beta 0.141, p = 0.43); RNA abundance is not the expected readout of kinase inhibition. GFAP RNA fell (beta −0.694, p = 0.014) but is barely expressed in these lines (means often below 50 versus GLS means of roughly 3,000–25,000), so that coefficient is not an astrocyte-reactivity result.

These are cancer cell lines selected for ROS1 fusions, one dose, and one time point. A null transcriptional effect here does not prove that crizotinib cannot bind GLS in brain. It does show that, under a documented crizotinib exposure, GLS transcript is not the responsive gene.

### Signature reversal

A high-Braak (Braak ≥ 5, n = 21) versus lower-Braak (n = 10) contrast was fit on all uniquely mapped GPL96 genes in GSE1297, adjusting for age, sex, and PMI. No gene reached FDR 0.05 (1,606 genes had nominal p < 0.05). GLS was nominally down in the high-Braak group (beta −0.48, p = 0.0066, FDR 0.29), matching the probe result above.

That nominal signature was compared with the mean crizotinib-versus-DMSO log2 ratio from GSE239844 on 11,320 shared gene symbols. Spearman ρ = 0.080 (p = 1.4×10⁻¹⁷) for all shared genes and ρ = 0.134 (p = 2.8×10⁻⁷) for the 1,471 genes with nominal AD p < 0.05. Sign concordance in that subset was 0.555. Inverse reversal would require a negative correlation. The observed correlation is small and positive. It is also a comparison between hippocampus and ROS1-driven lung lines, so it would have been weak evidence even if the sign had been negative. GLS itself is slightly down in high-Braak hippocampus and essentially unchanged by crizotinib, which is not a reversal.

LINCS would be the standard place to test a GLS z-score directly. Those matrices were not in this analysis, and GLS is not a landmark gene, so an L1000 result would still be an inferred transcript score rather than binding.

### What a direct-engagement claim still needs

1. A biophysical measurement on purified human GLS catalytic domain (residues corresponding to the 7SBN construct, approximately 72–598 of O94925): isothermal titration, surface plasmon resonance, or an enzymatic IC50 with a counter-screen against the known allosteric site and the substrate site. A co-crystal or a competitive NMR/HDX result would locate the site. Docking onto 7SBN or 3UO9 would not.
2. Evidence that free crizotinib reaches brain at a concentration relevant to that biochemical number. The expression and structure work here contains no pharmacokinetic measurement.
3. If the biological claim is signature reversal in brain rather than binding, a brain or glial perturbation with the same dose and a prespecified GLS-linked signature, with inert and active-comparator controls. The lung-line contrast above is the wrong tissue and does not reverse the hippocampal signature.

**Link strength.** Direct binding: not observed. Structural and chemical evidence argue against an obvious shared binding mode with known GLS ligands, which is a negative prior, not a disproof. Transcript perturbation with biological replicates and a multi-line model: null for GLS. Signature reversal: tested once, cross-system, and not inverse. The claim that crizotinib engages GLS is not supported. The claim that it only indirectly modulates GLS is also not supported, because GLS did not move.

## Conclusion

GLS mRNA is not up-regulated with Braak stage in the cohorts analyzed. It covaries with SNAP25 and inversely with GFAP, and the stage association disappears after a neuronal-marker adjustment. Captured astrocytes show no GLS–Braak relationship. That pattern fits neuronal expression and neuronal loss better than an astrocyte-excitotoxicity mechanism. Causality and cell-autonomous astrocyte induction remain unmeasured.

Crizotinib is not a ligand in the human GLS structures, does not share the thiadiazole pharmacophore of the deposited inhibitors, and does not change GLS RNA at 250 nM for 24 h in the ROS1-fusion lines. No analysis in this report shows direct binding or indirect GLS modulation.
