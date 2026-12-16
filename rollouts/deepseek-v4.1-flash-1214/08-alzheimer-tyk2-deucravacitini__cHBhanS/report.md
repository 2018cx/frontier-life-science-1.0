# TYK2 in TDP-43-pathology-positive Alzheimer’s disease and deucravacitinib engagement

**Proposition status.** This proposition is supported here from raw public records, but the disease–target link remains an association. The drug–target link has direct structural and functional support. The full chain is therefore **not established**: deucravacitinib can engage and functionally select TYK2, but the human brain data do not show that TYK2 activity is specifically required in, or causal for, TDP-43-positive Alzheimer’s disease (AD). The proposition is associated with a preprint, so its prior evidence grade is lower than a proposition supported by a completed peer-reviewed evidence chain. I did not use the preprint, its abstract, or a curated target or mechanism record as evidence.

## Data and analysis

### Human AD and TDP-43 data

I used the raw-count pseudobulk objects in the public SEA-AD multiregion release:

- `SEAAD_Immune_..._pseudobulked.2026-06-22.h5ad`
- `SEAAD_L5-ET_..._pseudobulked.2026-06-22.h5ad`

The files contain UMI counts for 36,601 genes, 84 donors, 10 cortical/hippocampal regions, donor-level overall AD neuropathologic change (ADNC), and LATE-NC stage, which measures the extent of age-related TDP-43 pathology. Analyses used the immune compartment (microglia/macrophages, monocytes, lymphocytes) and layer 5 extratelencephalic neurons (L5-ET), chosen before inspecting pathway results so that glial and neuronal signaling could be contrasted.

I defined substantial TDP-43 pathology as LATE stages 2 or 3 and AD as intermediate or high ADNC. The primary four groups were:

| Group | Definition | Donors |
|---|---|---:|
| `AD_TDP` | intermediate/high ADNC and LATE 2/3 | 34 |
| `AD_only` | intermediate/high ADNC and TDP-43 not identified | 17 |
| `noAD_noTDP` | low/absent ADNC and TDP-43 not identified | 10 |
| `TDP_noAD` | low/absent ADNC and LATE 2/3 | 7 |

Cases with LATE stage 1 or unclassifiable LATE were excluded from the binary primary contrast. This left 443 donor–region samples from 68 donors in the immune analysis and 371 donor–region samples from the same donors in L5-ET. The no-AD/no-TDP group is a low-pathology control, not a clinically screened healthy control.

Counts were aggregated across cell supertypes within donor and region. For each sample and gene I calculated `log2((UMI + 1) / total UMI × 10^6)`. I prespecified two relevant scores: a 36-gene canonical interferon-stimulated gene (ISG) panel, and the core `TYK2/JAK1/STAT1/STAT2/IRF9` module. Two control panels tested whether a change was broadly inflammatory (`NFkB_inflammatory_control`, 22 genes) or specific to microglial homeostasis (`homeostatic_microglia_control`, 8 genes). A panel score is the mean gene-level normalized expression.

The technical model estimated the `AD_TDP` difference with donor-clustered robust standard errors and fixed effects for brain region, library method, age, sex, postmortem interval, total nuclei, and immune-cell composition. The pathology-adjusted model additionally included Braak stage, Thal phase, CERAD score, and APOE4 status. Braak, Thal, CERAD, and APOE are not neutral nuisance variables: they share the same disease process and may lie on a causal path. I report both models rather than selecting the favorable adjustment.

As a within-gene-set calibration, I generated 20,000 random gene sets matched in deciles of mean expression across these samples. This asks whether the named genes move coherently relative to genes with similar expression; it does not replace the donor-level uncertainty. An ordinal model among 62 intermediate/high-ADNC donors tested whether ISG expression increased with LATE stage 0 through 3. Single-gene testing used the same clustered models; Benjamini–Hochberg values were calculated within the 35 tested pathway genes.

Code and outputs are in `/app/analysis/analyze_seaad_immune.py`, `/app/analysis/analyze_seaad_l5et.py`, `/app/analysis/seaad_matched_sets.py`, `/app/analysis/seaad_late_trend.py`, and `/app/analysis/seaad_gene_effects.py`. Supporting tables are under `/app/analysis/tables/`.

### Structural and functional drug data

I used RCSB structure 6NZP, the RCSB chemical-component record and ideal coordinates for ligand `LB7`, PubChem compound record CID 134821691, and the individual compound rows in the primary PubChem BioAssay tables cited below. RDKit was used to compare chemical connectivity after removing isotope labels. Heavy-atom contacts were calculated directly from both deposited protein chains in 6NZP at a 4 Å cutoff; a close heteroatom pair was recorded as polar proximity, not asserted to be a hydrogen bond.

The identity check is exact at the connectivity level after isotope removal: ligand `LB7` and CID 134821691 have `C20H22N8O3`, the nonisomeric SMILES `CNC(=O)c1nnc(NC(=O)C2CC2)cc1Nc1cccc(-c2ncn(C)n2)c1OC`, and connectivity InChIKey `BZZKEPGENYLQSC-UHFFFAOYSA-N`. CID 134821691 carries deuterium on the methylamide; deposited LB7 is the unlabeled scaffold. The heavy-atom graph and bond connectivity are therefore the same, although the crystal record does not itself test an isotope effect.

## Link 1: Disease to TYK2/type I interferon

### Result

The prespecified ISG contrast is modest and sensitive to covariate choice:

| Compartment | Contrast | Adjustment | Difference in mean `log2 CPM` | Cluster SE | Cluster p |
|---|---|---|---:|---:|---:|
| immune | `AD_TDP` − `AD_only` | technical | 0.067 | 0.102 | 0.511 |
| immune | `AD_TDP` − `noAD_noTDP` | technical | 0.097 | 0.141 | 0.492 |
| immune | `AD_TDP` − `AD_only` | pathology adjusted | 0.170 | 0.115 | 0.138 |
| immune | `AD_TDP` − `noAD_noTDP` | pathology adjusted | 0.628 | 0.313 | 0.045 |
| L5-ET | `AD_TDP` − `AD_only` | technical | 0.129 | 0.069 | 0.060 |
| L5-ET | `AD_TDP` − `noAD_noTDP` | technical | 0.198 | 0.091 | 0.029 |
| L5-ET | `AD_TDP` − `AD_only` | pathology adjusted | 0.127 | 0.071 | 0.075 |
| L5-ET | `AD_TDP` − `noAD_noTDP` | pathology adjusted | 0.219 | 0.201 | 0.276 |

The technical L5-ET result has several pieces of gene-level support. Relative to `AD_only`, `IRF7` increased by 0.292 `log2 CPM` (SE 0.090, p=0.00125, q=0.0276), `IFI44L` by 0.288 (SE 0.091, p=0.00158, q=0.0276), and `OAS1` by 0.277 (SE 0.096, p=0.00374, q=0.0436). `OAS3`, `CXCL10`, and `CCL5` were also positive (p=0.014, 0.016, and 0.023). These are canonical ISGs, and their common direction explains the expression-matched calibration (empirical two-sided p=0.049 for L5-ET technical `AD_TDP` versus `AD_only`). In immune cells, the smaller aggregate ISG contrast was coherent relative to matched genes (empirical p=0.017 versus `AD_only` and 0.001 versus controls), despite its large donor-cluster uncertainty. These calibrations support a coherent signal among the chosen genes, not a large population effect.

There are several results against a specific activation claim.

- The immune technical models do not separate `AD_TDP` from either comparator. The apparent positive contrast versus the low-pathology control appears only after adding the correlated plaque/tangle covariates.
- The NF-κB/inflammatory control is also higher in L5-ET: technical `AD_TDP` − `AD_only` was 0.155 (SE 0.071, p=0.030), with matched-set p=0.042. Thus the L5-ET signature is not uniquely type I interferon; age-related TDP pathology and AD co-occur with a broader transcriptional inflammatory state.
- Pathology adjustment removes nominal significance for individual L5-ET ISGs (smallest q=0.084 for `IFIT2` and `OAS1`). The aggregate effect remains directionally positive but uncertain.
- TYK2 mRNA itself is not increased. The technical `AD_TDP` − `AD_only` estimates were 0.062 `log2 CPM` in immune cells (p=0.342) and 0.138 in L5-ET (p=0.116). Adding pathology covariates gave p=0.304 in immune cells and p=0.148 in L5-ET.
- The five-gene `TYK2/JAK1/STAT1/STAT2/IRF9` module is null under the technical model (immune `AD_TDP` − `AD_only` p=0.137; L5-ET p=0.176). It becomes modestly positive after pathology adjustment (0.102, p=0.024 in immune cells; 0.130, p=0.045 in L5-ET), but the single-gene results show that this is not driven by TYK2 transcription.
- There is no clear dose response. Among AD donors, the ISG score per LATE stage was 0.011 `log2 CPM` per stage in immune cells (p=0.833) and 0.043 in L5-ET (p=0.149) under the technical model. Pathology-adjusted estimates were 0.051 (p=0.410) and 0.047 (p=0.114). In L5-ET, TYK2 alone showed a technical ordinal association (0.077 per stage, p=0.050), but it was not replicated in immune cells (p=0.537) and became uncertain after pathology adjustment (p=0.108).

### Evidence grade and missing observation

**Link 1 is a weak-to-moderate association with modest within-cohort convergence, not proof of activation, TYK2 involvement, or cause.** ISG mRNA is transcriptional output and a pathway proxy. The data are postmortem and observational; cell composition is only partly controlled, and the same donors supply all regions. Because SEA-AD is one cohort, these are not independent-cohort replications.

Activation would require direct measurement in TDP-43-pathology-positive AD tissue, such as TYK2 and JAK activation-loop phosphorylation, phospho-STAT1/STAT2, or kinase activity, with a negative-control target measured in the same cells. A causal link would require perturbation in human-relevant AD/TDP-43 models or brain tissue: selective TYK2 perturbation should alter signaling and the TDP-43 phenotype, while a non-targeting or JAK-family-matched control should not. Spatial or single-cell measures should show that the signal localizes to TDP-43 pathology rather than to an age-, amyloid-, or general neuroinflammatory stratum. None of those observations is present in the evidence assembled here.

## Link 2: Deucravacitinib to TYK2

### Direct structural evidence

PDB 6NZP is a 2.35 Å crystal structure of the human TYK2 pseudokinase (JH2) domain, residues 575–869, with `LB7`. In each of the two protein chains, LB7 has contacts under 4 Å with 19 TYK2 residues, including Leu595, Gln597, Gly598, Val603, Val640, Lys642, Thr687, Glu688, Tyr689, Val690, Glu691, His692, Gly693, Pro694, Arg738, Asn739, Leu741, and Ser758. The closest heavy-atom distances to Lys642, Glu688, and Val690 are 2.67–3.07 Å. The ligand is enclosed by contacts on both sides of the pocket. This is direct structural observation of the compound scaffold in TYK2 JH2.

A crystal structure proves occupancy in the crystallized construct; it does not by itself prove selectivity or activity against full-length TYK2. The selectivity evidence therefore comes from the functional measurements below.

### Direct and comparative functional measurements

The PubChem BioAssay rows for CID 134821691 report:

| AID | Measurement | Reported result |
|---:|---|---:|
| 1579115 | TYK2 JH2 probe displacement, recombinant protein | IC50 0.2 nM |
| 1579116 | TYK2 JH2 binding by Morrison titration | Ki 0.02 nM |
| 1579117 | JAK1 JH2 probe displacement | IC50 1 nM |
| 1579111 | JAK1 JH1 probe displacement | IC50 >10,000 nM |
| 1579112 | JAK2 JH1 probe displacement | IC50 >10,000 nM |
| 1579113 | JAK3 JH1 probe displacement | IC50 >10,000 nM |
| 1579114 | TYK2 JH1 probe displacement | IC50 >10,000 nM |
| 1579030 | IFN-α-stimulated TYK2/STAT5 in human PBMC | IC50 2 nM |
| 1579031 | IL-23-stimulated TYK2/STAT3 in human PBMC | IC50 9 nM |
| 1579033 | IL-2-stimulated JAK1/JAK3/STAT5 in PBMC | IC50 592 nM |
| 1579034 | IL-6-stimulated JAK1/STAT5 in PBMC | IC50 615 nM |
| 1579035 | IL-13-stimulated JAK1/STAT6 in PBMC | IC50 2,091 nM |
| 1579032 | EPO-stimulated JAK2/STAT5 in TF1 cells | IC50 >10,000 nM |
| 1579024 | IFN-α-stimulated TYK2/STAT5 in human whole blood | IC50 13 nM |
| 1579038 | IL-6-stimulated JAK1/JAK2/STAT3 in whole blood | IC50 609 nM |
| 1579037 | IL-2-stimulated JAK1/JAK3/STAT5 in whole blood | IC50 1,900 nM |
| 1579036 | TPO-stimulated JAK2/STAT5 in whole blood | IC50 >10,000 nM |

The recombinant active-site JH1 measurements place all four JH1 domains more than 10 µM, at least 50,000-fold above the TYK2 JH2 IC50. In the same PBMC platform, the IFN-α/TYK2 readout is 296-, 307-, and 1,046-fold more sensitive than the IL-2, IL-6, and IL-13 readouts, respectively; the JAK2 readout is censored above 10 µM (>5,000-fold). Whole-blood ratios against IFN-α/TYK2 are 47-fold for IL-6, 146-fold for IL-2, and >769-fold for TPO. The direct JH2 binding and the independently measured cytokine/STAT responses therefore converge on functional TYK2 selectivity.

The qualification is material. Deucravacitinib binds JAK1 JH2 with an IC50 of 1 nM in this assay, only five-fold weaker than TYK2 JH2 at the direct binding level. JAK1 JH2 is a regulatory pseudokinase domain, and suppressing JAK1 signaling required 592–2,091 nM in the cellular measurements, so the functional separation is real. The data support **selectivity for TYK2-mediated signaling**, not exclusive binding to every domain of every JAK.

### Evidence grade and missing observation

**Link 2 is strong direct engagement plus independent functional convergence.** It includes direct TYK2 JH2 binding, a TYK2 JH2 co-crystal, a matched-domain counter-screen, and cellular pathway contrast in human PBMC and whole blood. It is not docking or a prediction.

What remains absent for the full proposition is target engagement by deucravacitinib in AD brain. The public records show binding to recombinant TYK2 JH2 and functional selectivity in blood/immune cells; they do not show brain exposure, TYK2 occupancy in neurons, or rescue of a TDP-43-dependent phenotype. Testing that would require measured brain or human cell exposure, direct target engagement, and a TYK2-dependent TDP-43 cellular or pathological endpoint with selectivity controls.

## Combined conclusion

There is a reproducible biological rationale for targeting TYK2, and the molecule in question directly occupies TYK2’s regulatory JH2 domain with substantial functional selectivity. In SEA-AD, some canonical ISG transcripts are modestly higher in L5-ET neurons from intermediate/high-ADNC donors with extensive TDP-43 pathology, and several of those genes move together beyond an expression-matched null. That is useful associational evidence.

It does not yet close the chain. TYK2 transcript is stable, the aggregate result is sensitive to adjustment, broader NF-κB inflammatory genes change in the same direction, immune-cell contrasts are uncertain, and the ordinal TDP-43-stage trend is weak. There is no direct measurement of TYK2 activity, no controlled perturbation, no independent human cohort analysis here, and no drug target engagement in AD brain. The defensible conclusion is therefore: **TYK2-directed intervention is mechanistically credible for TDP-43-positive AD, but the human disease link is provisional and non-causal.**
