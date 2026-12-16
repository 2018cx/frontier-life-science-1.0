# GLS in Alzheimer's disease and crizotinib engagement: an independent assessment

**Scope.** Two links were rebuilt from raw public data: (1) GLS is up-regulated with AD pathological stage and this is tied to glutamate excitotoxicity and astrocyte reactivity; (2) crizotinib directly engages the human GLS catalytic domain. Each link is graded on its own. All numbers below were produced by the scripts in `/app/analysis/` and are saved in `/app/analysis/tables/`; the summary figure is `/app/analysis/figures/summary.png`.

**Verdict in one paragraph.** Link 1 is **contradicted** at the transcript level in two independent human brain cohorts with neuropathological staging (Allen Aging, Dementia & TBI, 107 donors × 4 regions, RNA-seq; GSE131617, 71 subjects × 3 cortical regions, arrays). GLS mRNA does not increase with Braak stage in either cohort (point estimates near zero or negative), while the positive control GFAP rises with Braak in both and with phospho-tau IHC in the same tissue block. Bulk GLS is overwhelmingly a neuronal signal (ρ = 0.85 with a neuronal marker score) and is negatively correlated with astrocyte and reactivity markers, so it does not behave like an astrocyte-reactivity gene. Link 2 is **unsupported at the direct-engagement level**: docking places crizotinib in the GLS pockets with scores no better than those of unrelated kinase inhibitors, transcriptional signatures of crizotinib show no relationship to GLS knockdown at doses where it selectively hits its kinases (a weak same-direction similarity appears only at cytotoxic doses and is shared by many unrelated compounds), and no pharmacogenomic link exists between GLS dependency and crizotinib sensitivity. No inverse (signature-reversal) relationship between crizotinib and GLS perturbation was found at any dose.

| Link | Claim | Strongest evidence obtained | Grade |
|---|---|---|---|
| 1 | GLS up-regulated with AD stage | Two independent bulk cohorts with Braak staging; GFAP/AT8 controls behave as expected; GLS does not | **Contradicted** (negative result with working positive controls) |
| 1 | Linked to astrocyte reactivity | GLS mRNA is anti-correlated with GFAP (ρ = −0.73) and uncorrelated with GFAP IHC (p = 0.23) | **Contradicted** in bulk tissue; astrocyte-specific measurement missing |
| 1 | Linked to glutamate excitotoxicity | Partial correlations with SLC1A2/SLC1A3/GRIN2B after cell adjustment are small and region-driven | **Not testable** with these data (no glutamate/synaptic measure) |
| 2 | Direct binding to GLS catalytic domain | Rigid docking only | **Prediction**, and non-discriminating |
| 2 | Indirect modulation / signature reversal | L1000 (155 crizotinib signatures) vs GLS knockdown (GSE75793) with all-compound reference | **No reversal**; same-direction similarity only at ≥3 µM (non-specific) |
| 2 | Functional GLS-dependent sensitivity | DepMap PRISM vs CRISPR dependency (466 lines) | **Null**, and the assay is insensitive even for ALK/MET/ROS1 |

## Data and processing

**Disease–target.**
- *Allen Aging, Dementia & TBI* (`aging.brain-map.org`): donor table (Braak 0–VI, CERAD, dementia status, age, sex, APOE ε4, TBI), 377 per-sample gene-level files (expected counts, TPM) for 107 donors in TCx, HIP, PCx and FWM, plus region-matched IHC (% area: AT8 phospho-tau, Aβ, GFAP, Iba1). Transcript counts were summed to Entrez genes (protein-coding only), converted to log2 CPM, filtered to 15,661 expressed genes. Cell-type scores are mean z-scores of curated markers (neuron, astrocyte, reactivity, microglia, oligodendrocyte, endothelium, OPC). Models: donor-level OLS with age/sex/TBI/APOE4 (Freedman–Lane permutation, 2,000 shuffles), region-specific OLS, and mixed models with donor random intercepts; genome-wide percentile of GLS's Braak t-statistic (`allen_step1–3.py`).
- *GSE131617* (GPL5175 exon array; entorhinal, frontal, temporal cortex): series-matrix gene-level values, platform gene_assignment mapped by hand (14,839 unique-gene probes), Braak NFT stage 0 / I–II / III–IV / V–VI, 71 subjects. Mixed model with subject random intercept, region and sex fixed; donor-level genome-wide scan (`geo_braak.py`).

**Target–drug.**
- Structures: human GLS (GAC) catalytic core, PDB 3VP1 (2.30 Å, BPTES 04A + glutamate in the active site); crizotinib co-structures ALK 2XP2 and MET 2WGJ; ligands from PubChem 3D SDF (crizotinib CID 11626560, BPTES 3372016, telaglenastat 71577426, DON 9087, compound 968 3099980, ceritinib 57379345, capmatinib 25145656). Receptors prepared with Meeko, ligands with Meeko, docking with AutoDock Vina 1.2.5 (exhaustiveness 16, seed 20261214, boxes of 20–22 Å centred on the crystal ligand) (`/app/analysis/docking/`).
- LINCS L1000 Phase I (GSE70138 Level 5, 118,050 × 12,328 dense matrix downloaded and streamed with h5py): all 155 crizotinib signatures (15 cell lines, 6 doses, 6/24 h), all 3,882 overexpression signatures, and all 107,404 compound signatures as reference (`lincs_extract.py`, `lincs_vs_glskd.py`).
- GLS knockdown: GSE75793 (siGLS vs siNC, human pulmonary arterial endothelial cells, Affymetrix HuGene 1.0 ST, 6 vs 6). Probes mapped through RefSeq accessions to symbols; differential expression by OLS with stiffness as covariate (`geo_gls_kd.py`).
- DepMap 24Q2: CRISPRGeneEffect (17,931 genes with data × 1,158 lines) and PRISM Repurposing Public 24Q2 extended primary screen (crizotinib BRD-K78431006-001-10-2, 564 lines) (`depmap_prism.py`).

## Link 1 — GLS and AD pathology

**Stage dependence.** In the Allen cohort the donor-level GLS change per Braak stage is −0.018 log2 units (95% CI −0.081 to +0.045; OLS p = 0.57, permutation p = 0.54; Spearman ρ = −0.13, p = 0.19, n = 107). The mixed model over all 377 samples (region, age, sex, TBI, APOE4, RIN, donor random intercept) gives β = +0.002 (CI −0.041 to +0.044, p = 0.93). No region shows an increase (TCx −0.003, PCx −0.013, HIP −0.026, FWM −0.040 log2 per stage; all p > 0.4). Mean GLS by Braak group is flat (0–2: 8.63; 3–4: 8.42; 5–6: 8.54 log2 CPM), and dementia cases do not differ from non-demented donors (8.44 vs 8.57, Mann–Whitney p = 0.26). GLS sits at the 31st percentile of |t| among 15,661 genes (i.e. among the weaker Braak associations).

In GSE131617 the mixed-model Braak coefficient for GLS is −0.011 (CI −0.091 to +0.069, p = 0.79), ρ = −0.07 (p = 0.28), region ρ = −0.13 (EC), −0.04 (FC), −0.06 (TC); mean expression falls slightly from 9.36 (stage 0) to 9.22 (stage V–VI).

**Controls.** The same pipelines detect the expected astrogliosis: GFAP rises with Braak in both cohorts (Allen donor-level ρ = +0.24, p = 0.011; HIP β = +0.077, p = 0.049; GSE131617 sample-level ρ = +0.31, p < 0.001, donor-mean ρ = +0.38, mixed β = +0.061, p = 0.0002, region ρ = 0.27–0.41). In the Allen cohort GFAP mRNA tracks AT8 phospho-tau IHC measured in the same region (p = 0.006) and GFAP IHC (p = 0.055). Under the same region-matched models GLS is unrelated to AT8 (p = 0.22), Aβ (p = 0.15), GFAP IHC (p = 0.22) and Iba1 (p = 0.36), adjusting for Braak in the same model. Housekeeping genes (ACTB, GAPDH, PPIA, TUBB, RPLP0) show |β| ≤ 0.03 per stage, as expected. A limitation of the Allen cohort is power: no gene reaches FDR < 0.05 for Braak at the donor level, so the Allen result alone would be "absence of evidence"; GSE131617 is larger per region and shows the same null for GLS with a strong GFAP signal.

**Astrocyte reactivity and cell type.** In bulk Allen tissue GLS correlates with the neuronal score at ρ = 0.85 (partial β = +0.55 after covariates and all cell scores) and negatively with the astrocyte score (ρ = −0.43), oligodendrocyte (−0.60), endothelial (−0.67) and OPC (−0.84) scores, and with GFAP mRNA (ρ = −0.73; partial β = −0.15 after cell adjustment). A reactive-astrocyte programme should move with GFAP, VIM, CD44, SERPINA3, CHI3L1; GLS moves the other way. These data cannot exclude a GLS increase restricted to a small astrocyte subpopulation, because bulk signal is dominated by neurons; but the claim that bulk brain GLS rises with stage, or that it is a reactivity-associated gene, is not supported.

**Excitotoxicity.** After adjusting for region, covariates and cell scores, GLS remains modestly positively associated with SLC1A2 (β = 0.15, p = 0.001), SLC1A3 (β = 0.24), GRIN2B (β = 0.23) and GAD1 (β = 0.06), and negatively with SLC17A7 (β = −0.14); GRIA1 is unchanged (β = −0.07, p = 0.09). These are small, region-driven co-variation effects, not evidence of excitotoxicity. Excitotoxicity is a functional state (extracellular glutamate, NMDA-receptor loading, synaptic loss) that bulk mRNA cannot measure.

**What is missing for link 1.** (i) A cell-resolved, pathology-staged measurement of GLS in astrocytes (snRNA-seq with Braak or p-tau load per donor, or GLS immunohistochemistry/immuno-EM co-labelled with GFAP and MAP2), showing GLS mRNA/protein per astrocyte rises with Braak while neuronal GLS is accounted for; (ii) GLS enzymatic activity or glutamate content in microdissected tissue versus AT8 burden; (iii) a direct excitotoxicity readout (extracellular glutamate or synaptic NMDA currents) correlated with GLS activity in the same tissue; (iv) ideally a causal test (astrocyte-specific Gls deletion in a tauopathy model). Without (i)–(ii), the "up-regulation with stage" link is not established even at the astrocyte level.

## Link 2 — crizotinib and GLS

**Structural prediction (docking only).** Vina scores (kcal/mol; lower = tighter predicted binding):

| ligand | GLS BPTES allosteric site | GLS catalytic (glutamine) site | ALK 2XP2 | MET 2WGJ |
|---|---|---|---|---|
| crizotinib | −6.9 | −8.8 | −9.0 | −10.1 |
| BPTES | −6.9 | −7.7 | −6.9 | −8.9 |
| telaglenastat | −7.4 | −7.7 | −8.5 | −9.3 |
| compound 968 | −7.4 | −9.2 | −8.3 | −7.7 |
| capmatinib | −8.4 | −9.5 | −9.0 | −11.3 |
| ceritinib | −5.5 | −9.5 | −8.7 | −9.2 |

Protocol checks: re-docking crizotinib into ALK and MET reproduces the crystal pose with heavy-atom RMSD 2.5 Å and 2.1 Å (first pose, element-matched), and re-docked BPTES recovers the crystal BPTES contacts (LEU321, PHE322, TYR393/394, ASN324, ASP327, GLU325, LYS320, ALA390, PHE318, ARG317). Crizotinib's top pose in the catalytic pocket contacts catalytic residues (SER286, GLN285, TYR249, ASP248, LYS289, GLU381, ASN388, TYR414, TYR466, ASP467). However the score does not discriminate: crizotinib scores the same as BPTES at the BPTES site, and at the catalytic site capmatinib and ceritinib (compounds with no GLS annotation) score higher than crizotinib and all known GLS inhibitors. This is what a prediction looks like when it is driven by generic basic/aromatic features of kinase inhibitors; it is not evidence of binding.

**Transcriptional signatures.** LINCS Phase I contains 155 crizotinib signatures but no GLS knockdown or overexpression signatures (GLS OE: 0 of 3,882; only 53 genes have OE), so the GLS perturbation had to come from another dataset (GSE75793, siGLS in endothelial cells; knockdown verified: GLS is the most reduced gene, log2FC −2.08, t = −8.6; 551 genes down and 308 up at q < 0.05). Similarity between each L1000 compound signature (10 µM, 24 h) and the siGLS t-statistic vector over 12,000 shared genes was computed for all 107,404 compound signatures. Crizotinib's similarity is dose-dependent in the wrong direction for a GLS inhibitor:

| crizotinib (µM, 24 h) | similarity to siGLS | z vs other compounds at same dose | percentile |
|---|---|---|---|
| 0.04 | +0.024 | +0.6 | 74 |
| 0.12 | −0.024 | −0.3 | 38 |
| 0.37 | −0.037 | −0.6 | 28 |
| 1.11 | +0.007 | +0.1 | 56 |
| 3.33 | +0.070 | +1.1 | 86 |
| 10 | +0.142 | +1.8 | 95 |

At concentrations where crizotinib selectively inhibits ALK/MET/ROS1 (≤1 µM) there is no phenocopy of GLS loss (and no inverse relationship either). The same-direction similarity that emerges at 3–10 µM is shared by unrelated cytotoxic compounds (the compounds most similar to siGLS at 10 µM are TG-101348, GDC-0941, MK-2206, foretinib, ENMD-2076; crizotinib ranks 11th of 1,713 compounds), i.e. a generic stress/cytotoxicity component rather than GLS-specific mimicry. No compound shows a strong inverse relationship; the most inverse are low-impact compounds such as urea and estrone. A cross-platform, cross-cell-type comparison (endothelial knockdown vs cancer lines) is inherently weak, which is why the all-compound reference matters: crizotinib is not special relative to it at any dose.

**Pharmacogenomics.** Across 466 DepMap lines, crizotinib sensitivity (PRISM log-fold change) is unrelated to GLS CRISPR dependency (ρ = +0.066, p = 0.16; GLS ranks 15,504th of 17,931 genes as a predictor of crizotinib sensitivity, i.e. near the bottom and, if anything, in the wrong direction). ALK, MET and ROS1 dependencies are also uncorrelated in this single-dose screen (ρ = −0.002, +0.028, −0.002), so this dataset cannot detect target-based sensitivity for crizotinib at all; it neither supports nor refutes a GLS effect.

**Brain exposure.** Computed from the PubChem 3D structure (RDKit): MW 450.3, Crippen ClogP 5.04, TPSA 78 Å², H-bond donors 2, acceptors 6, rotatable bonds 7; the five computable CNS-MPO components sum to 1.88 of 5 (pKa term not computed). These are not the properties of a brain-penetrant molecule; no measured brain or CSF exposure was available in the data used.

**What is missing for link 2.** Direct engagement requires: (i) a binding measurement with purified human GLS catalytic domain (GAC, residues 219–531 in PDB 3VP1) — SPR/ITC/DSF or a competition assay against BPTES or glutamine, with a Kd and stoichiometry, plus activity assays (glutamate or NH4+ production) across crizotinib concentrations with an unrelated kinase inhibitor as a negative control; (ii) a cellular target-engagement readout (CETSA or NanoBRET with tagged GLS, glutamate/glutamine flux) at crizotinib concentrations achieved in brain; (iii) measured brain exposure (Kp,uu, CSF:plasma, free fraction) in the relevant species, because the computed physicochemical profile is unfavourable; (iv) for a brain indication, a GLS-dependent phenotype (e.g. glutamate release or excitotoxicity in neurons/astrocytes) reversed by crizotinib and by a selective GLS inhibitor, and not by an ALK/MET-only inhibitor. Signature reversal of an AD brain signature would require a reproducible AD signature first; in the Allen cohort no gene reaches FDR < 0.05 for Braak at the donor level, and the GLS-centred signature that the proposed chain relies on does not exist in these data.

## Conclusion

Link 1 (GLS up-regulated with AD stage, linked to astrocyte reactivity and excitotoxicity) is not supported; the bulk transcript evidence from two staged cohorts contradicts the up-regulation and shows GLS behaving as a neuronal gene that is anti-correlated with astrogliosis. A cell-type-specific astrocyte increase remains formally possible but unmeasured. Link 2 (direct crizotinib–GLS engagement) is not supported either: docking is non-discriminating, crizotinib's transcriptional signatures show no inverse or specific same-direction relationship with GLS knockdown at selective doses, and no pharmacogenomic or brain-exposure evidence favours the hypothesis. Neither link should be carried forward as established; the two observations that would change this assessment are an astrocyte-resolved, stage-dependent GLS measurement, and a quantitative binding/activity measurement of crizotinib against purified human GLS.

## Files
- Tables: `/app/analysis/tables/` (donor-level tests, region-level tests, mixed models, pathology models, genome-wide scans, docking scores, L1000 similarities, DepMap correlations).
- Scripts: `allen_step1.py`, `allen_step2.py`, `allen_step3.py`, `geo_braak.py`, `geo_gls_kd.py`, `lincs_extract.py`, `lincs_oe.py`, `lincs_vs_glskd.py`, `depmap_prism.py`, `criz_properties.py`, `figures.py`, `docking/run_dock.sh`, `docking/collect.py`.
- Raw data: `/app/data/raw/` (Allen FPKM/count files and donor tables, GSE131617 and GSE75793 matrices, LINCS GSE70138 Level 5, DepMap 24Q2, PDB 3VP1/2XP2/2WGJ, PubChem SDFs).
