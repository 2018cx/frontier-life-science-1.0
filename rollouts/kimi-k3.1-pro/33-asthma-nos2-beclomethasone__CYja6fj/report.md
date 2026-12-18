# NOS2 in asthma, and beclomethasone engagement

## Bottom line

| Link | Judgment | Strongest level reached here |
|---|---|---|
| Asthma airway state -> NOS2 | **Supported as a transcript-level association, with independent cohort convergence.** It also tracks an inflammatory subtype in one cohort. | **Association / independent convergence**, confirmed at raw-count level in one cohort. |
| NOS2 has a functional role in human asthma airway inflammation / severity | **Not established.** Cytokine stimulation is a controlled in-vitro perturbation of NOS2 expression, but it is not an asthma or NOS2-selective asthma-rescue experiment. | **Perturbation with controls in A549 cells; causal inference for asthma remains missing.** |
| Beclomethasone -> direct human NOS2 engagement | **Not established / inconclusive, not confirmed.** No direct physical engagement measurement was found or made. The proposed full chain therefore fails at this link. | **Negative exact identity screen within the available deposited human P35228 structures; this is not a universal exclusion of binding.** |

The airborne issue is wording more than arithmetic: **airway epithelial NOS2 mRNA is associated with asthma and a Th2-high inflammatory class**, but **mRNA is neither enzyme activity nor proof of pathogenic function**. Nothing in these data establishes that beclomethasone contacts NOS2, triggers a NOS2-specific downstream event, or rescues an asthma-relevant NOS2-dependent phenotype. I did not use molecular docking as a substitute for engagement: a predicted pose would have been a hypothesis, not contact or affinity.

## Raw-data scope, identities and processing

Candidate identity was fixed before statistics: reviewed UniProt **P35228**, gene symbol NOS2 (Entrez Gene **4843**), Ensembl **ENSG00000007171**, canonical transcript **ENST00000313735.11**. GEO NCBI's `Homo_sapiens.gene_info.gz` maps 4843 to NOS2 and to that Ensembl gene. This avoids confusing NOS2 with a text-search match such as NANOS2.

| Dataset | Material and design | Analysis here |
|---|---|---|
| [GSE161245](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE161nnn/GSE161245/suppl/GSE161245_RAW.tar), raw HTSeq-style counts | Directly bronchoscopy-collected bronchial epithelium, 16 healthy, 17 mild, 5 moderate and 17 severe asthma; 55 libraries. | Independently rebuilt the NOS2 count/CPM matrix. Existing transcriptome-wide DESeq2 fits use negative-binomial library-size factors and all measured features. Checked separate group tests, non-monotonic severity and quantile/log-mean robustness. |
| [GSE67472](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE67nnn/GSE67472/suppl/GSE67472_RAW.tar), series matrix plus archived CEL files | Individually hybridized airway epithelium from third-/fourth-generation bronchi: 62 asthma (40 Th2-high, 22 Th2-low) and 43 healthy arrays. | Used the archive's sample-wise RMA, batch-corrected log2 matrix (`4843_at`, directly annotated as NOS2); Welch, Mann-Whitney, robust-error OLS and identity checks from current NCBI Gene. No new differential-expression call was inferred from unnormalized CEL intensities. |
| [GSE280802](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE280nnn/GSE280802/suppl/GSE280802_RAW.tar), raw RNA-seq counts | Human lung adenocarcinoma A549 cells, four replicates per untreated, cytokines (IL-1a, TNFa, IFNg), 1400W alone, cytokines + 1400W; 16 hours. | Tested NOS2 counts with DESeq2 and CPM/log permutation checks; the four-arm design supplies untreated and inhibitor controls. |
| PubChem [name-to-CID](https://pubchem.ncbi.nlm.nih.gov/docs/pug-rest) identity, raw [3-D SDF](https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/20469/SDF?record_type=3d) structures | Name-only resolution: beclomethasone is **CID 20469**, not BDP CID 21700. I also checked BDP (21700) and beclomethasone 17-monopropionate (62965) to prevent a salt/ester identity error. | Parsed the deposited structures with RDKit, calculated molecular formula and full stereochemical InChIKey, and compared exact keys against raw RCSB chemical-component definitions. |
| RCSB raw [P35228 structure query](https://data.rcsb.org/rest/v1/core/entry/4NOS) and per-entry/entity JSON | The retrieved response contains 17 human-NOS2-related entries. This is an audit of deposited structural coordinates and ligands, not an assay. | Fetched every polymer entity, non-polymer entity and chemical-component descriptor; confirmed every entry has a human P35228 entity and checked every ligand's exact InChIKey. |
| [`NOS2_gene_counts_normalized_...`](../analysis/GSE161245_final_normalized_NOS2.csv), [`cytokine_gene_counts_...`](../analysis/GSE280802_final_normalized_NOS2.csv), [`structure_audit.json`](../analysis/structure_audit.json) | Derived reproducible outputs archived here. | Clean result logs: `../analysis/clean_statistics.log`, `../analysis/metabolite_identity.log`, `../analysis/clean_structure_terminal.log`; scripts in `../analysis/clean_statistics.py`, `../analysis/metabolite_identity.py`, `../analysis/clean_audit.py`. |

For RNA direction I report the requested contrast's sign (asthma minus control, cytokine treatment minus untreated). The primary RNA fits apply Benjamini-Hochberg adjustment across features, without independent filtering, using DESeq2's stored full result tables; no cutoff was used to declare genes relevant. Empirical log2(CPM+0.5) tests are secondary sensitivity analyses and are not the count model. The formula `CPM=count / summed feature counts * 10^6` preserves identifiable sample-specific raw counts and library sizes. I did not convert the array log2 values back to an invented CPM scale. Four biological libraries per cytokine arm, not repeated measurements on one reference control, are the experimental n. No public sample annotations were used to supply ages, sex, FEV1, drug response, washout or unrecorded clinical histories.

No forbidden target/mechanism database or precomputed answer set supplied my adjudication. GEO titles were screened only to identify data and contrast arm labels; my inferences use downloaded sample-level values/counts and new computations. Likewise, RCSB structure descriptions do not provide a binding conclusion; ligand identity was recomputed at chemical-component level.

## Link 1: NOS2 association with human asthma airways

### For the association

**Raw bronchial epithelium counts (GSE161245).**

| Group | n | mean NOS2 CPM | median NOS2 CPM |
|---|---:|---:|---:|
| Healthy | 16 | 23.721 | 16.513 |
| Mild asthma | 17 | 159.885 | 84.515 |
| Moderate asthma | 5 | 40.626 | 47.721 |
| Severe asthma | 17 | 130.733 | 81.081 |

Transcriptome-wide count models yield **mild vs healthy log2FC 2.6118, SE 0.4775, raw Wald p=4.499e-08, BH adjusted p=4.833e-06**; **severe vs healthy log2FC 2.3771, SE 0.5659, p=2.661e-05, adjusted p=0.000619**. The corresponding normalized group means are 6.11-fold (mild) and 5.20-fold (severe) versus healthy: these ratios should not be compared with a raw mean-CPM ratio or a fold taken from the median; each has different centering and log-transform behavior.

Supporting non-parametric and log-CPM checks retain the direction: log2(CPM+0.5) mean differences mild-control **2.9194 (95% CI 1.7971 to 4.0416, Welch p=1.0003e-05)** and severe-control **2.0288 (0.6634 to 3.3943, p=0.004932)**. Moderate-control was **1.2594 (-0.2972 to 2.8159, p=0.101; n=5)** and is not individually conclusive.

**Independent airway cohort (GSE67472).** NOS2 log2 RMA was higher in asthma than healthy: mean **6.4595 vs 6.0166**, difference **0.4429 log2 units, 95% CI 0.2883-0.5975, Welch p=1.253e-07; Mann-Whitney p=1.352e-06**. Bonding the state association to stronger inflammatory contrast, Th2-high asthma was **0.6427 (0.4796-0.8057)** above healthy and **0.5630 (0.3728-0.7532; p=2.452e-07)** above Th2-low asthma. Th2-low asthma was **not resolved from healthy** in this assay: **0.0797 (-0.0947 to 0.2540; p=0.362)**. Among the 62 asthma samples, an HC3-error model with numeric age and sex gave low-vs-high coefficient **-0.5656 log2 units (95% CI -0.7622 to -0.3689; p=1.734e-08)**. This helps rule out those two measured covariates as entirely explaining that subtype difference; it does not prove inflammatory NOS2 causation.

This is **independent convergence across one RNA-seq epithelial cohort and one custom-CDF Affymetrix cohort, with raw counts underlying one and sample-wise intensities underlying the other**. It is not two independent demonstrations of asthma severity or enzyme function.

### Against simple severity or a universal asthma interpretation

* Severity in the count cohort is **not monotonic**. Ordered healthy/mild/moderate/severe group labels had Spearman rho **0.3296 p=0.0140**, but this is driven by binary disease separation and the very small moderate category. One-factor robust omnibus group heterogeneity p=**6.019e-05** is evidence for unequal groups, not an increasing severity curve. Severe-versus-mild severity as a continuum has not been established. There was no matching FEV1/feNO/exacerbation or treatment-adjusted quantitative severity analysis.
* This is one transcript in epithelium, not direct tissue NOS2 protein, S-nitrosylation, NO flux, catalytic activity or inflammatory-cell infiltration. An obvious transcript difference can be a downstream biomarker of cytokines.
* The asthma/healthy confounders available here are incomplete. Array sample annotations specify `N/A` treatment, not a documented medication washout; bronchial count metadata do not present quantitative age or treatment variables. Array age and sex adjustment is only partial. Healthy and severe donor/source labels may encode batch/clinic-visit differences, so residual technical, treatment and endotype confounding remains.
* Assignment of broad asthma/healthy versus subtype discovery was driven by the raw phenotype annotations; broad single-gene asthma diagnosis has not been evaluated by pre-registered held-out patient classification and should not be claimed. This report therefore uses "association," not "specific diagnostic marker" or "necessary disease driver."

## Functional-role check: what perturbation actually shows

This is supplementary model-system evidence, **not an asthma-patient NOS2 perturbation**. Raw NOS2 in untreated A549 libraries was `[0,2,2,0]`; cytokines produced `[18312,16169,21020,15654]`. Mean NOS2 CPM was **0.0357 untreated vs 590.2154 cytokines**. DESeq2 reports **log2FC 14.5920, SE 0.7253, raw Wald p=4.945e-90, adjusted p=8.168e-89**. The extreme log2FC is partly a small baseline count effect, so per-library raw counts and CPM are the interpretable magnitude, rather than a claim of precisely a 24,700-fold biological induction.

The inhibitor and cytokine controls are useful: cytokine + 1400W mean NOS2 CPM **630.8243 versus 590.2154 cytokines**; DESeq2 **log2FC 0.10585, p=0.1112, BH p=0.9776**. The exact random-label two-sided CPM permutation check is **p=0.2857**. Inhibitor alone vs untreated is likewise not resolved (**DESeq2 p=0.3161, BH p=1.0000**). Thus inhibitor did **not simply suppress NOS2 transcription** in this particular model. Directly inhibiting the enzyme's activity cannot be equated with transcript downregulation.

Crucially the stimulant is a three-cytokine mixture, not NOS2-targeted genetic gain/loss or a selective ligand. It provides strong controlled perturbation evidence that inflammatory stimulation raises NOS2 transcripts in A549 cells; it does not separate an initiating driver from a downstream inflammatory reporter, does not measure asthma rescue, and has no beclomethasone arm. Evidence is still missing for **asthma-relevant NOS2 function**.

A decisive next step would be primary human airway epithelial/organoid or ex-vivo airway tissue from multiple asthma endotypes, with (a) NOS2 knockdown/knockout or validated selective catalytic blockade, (b) genetic rescue by wild-type and catalytically dead NOS2, (c) mock/vehicle, unrelated-gene and non-targeting controls, and (d) direct NOS2 protein/NO readouts plus specified asthma endpoints. Since NO can be anti- or pro-inflammatory depending on context, an altered endpoint must be linked to the NOS2 manipulation itself, not just parallel cytokine normalization. Clinical causality would require showing NOS2-specific intervention changes oxygenation, exacerbation, airway resistance or inflammation without off-target pathway explanation.

## Link 2: beclomethasone and direct human NOS2 engagement

### Identity distinction

PubChem raw SDF computations give beclomethasone (CID **20469**) formula **C22H29ClO5**, InChIKey **NBMKJKDGKREAPL-DVTGEIKXSA-N**; BDP (CID **21700**) **C28H37ClO7**, **KUVIULQEHSCUHY-XYWKZLDCSA-N**; and 17-monopropionate (CID **62965**) **C25H33ClO6**, **OHYGPBKGZGRQKT-XGQKBEPLSA-N**. These are distinct small molecules. They cannot be silently treated as interchangeable when constructing a physical-binding case. Beclomethasone's inferred target must be defined as the parent unless a metabolite-specific assay and identity are provided.

### Structural evidence and what it excludes

All 17 entries retrieved for human P35228 have a P35228 polymer entity. None of their raw non-polymer descriptors matched the complete beclomethasone or BDP InChIKey (`clean_audit.py`, `structure_audit.json`). The additional metabolite identity did not match any cached P35228 ligand descriptor either. For example, 4NOS contains ZN, HEM, H2B, ITU and H4B; its 427-amino-acid chains describe an oxygenase-domain construct, not a beclomethasone-bound intact full-length enzyme. Some newer cryo-EM entries have full-length domain context; several others contain interacting-peptide scaffolds. All entries were thus checked both for human P35228 identity curation and for ligand composition, rather than assuming every P35228 match is a holo catalytic-domain structure.

**What this provides:** no beclomethasone/PubChemCID20469-shaped small molecule was present in this exact set of deposited human NOS2 coordinates, and inspection supplies no crystallographic/cryo-EM contact evidence.

**What this does not provide:** proof that a beclomethasone/NOS2 interaction is absent in solution or in a patient. Undeposited structures, alternate metabolites, competitive displacement at a non-standard site or newly deposited entries still may exist. Structural searches are not a substitute for a null-binding assay or a structure solved with the drug. It would be circular to dock the steroid into known active domain coordinates and describe the absence of these experimental coordinates as a direct measurement. Similarly, 1400W is a different compound and its cytokine-arm results say nothing about beclomethasone binding.

### Indirect transcription or pathway modulation

I did not obtain a suitably labelled beclomethasone-treated human airway epithelial paired raw experiment, so there was **no valid beclomethasone response measurement to quantify here**. I therefore do **not** claim demonstrated indirect transcriptional suppression either. Possible common inflammatory regulation, asthma gene co-occurrence, treatment normalization of NOS2 mRNA, cytokine activation or downstream rescue cannot discriminate contact with NOS2 from actions elsewhere in the pathway. Any marker-only evidence would remain at **indirect association**, while direct target–drug evidence remains **inconclusive/unsupported**. No binding affinity, IC50, Ki, Kd, target occupancy, thermal stabilization, covalent adduct or NOS2-specific activity rescue was measured or observed.

The minimum observation for a stronger direct claim would be a **human full-length or catalytically competent NOS2 domain physical-binding or enzyme-activity experiment using analytically identified beclomethasone**, ideally:

1. multiple protein/ligand concentrations with vehicle and unrelated-steroid controls, and unrelated-protein/matrix controls;
2. orthogonal target-specific assays, e.g. catalytic inhibition with L-arginine/NO readout plus MST/SPR equilibrium or competition binding, or CETSA/thermoproteomic displacement in human airway cells with measured occupancy;
3. a non-binding close analogue and NOS1/NOS3 counter-selection;
4. if bound, an experimental NOS2-beclomethasone complex structure with ligand density or another independent direct physical observation;
5. for actual tissue relevance, drug identity/concentration verified in airway exposure, with a NOS2-dependent phenotype rescued by NOS2 mutation/knockdown so that downstream response cannot be caused solely through upstream pathways.

A direct assay would distinguish actual inhibitor/substrate action from incidental cell-soluble steroid exposure. Transcript downregulation, a signature enrichment score, an unrelated anti-inflammatory effect or a plausible computational pose would still not upgrade target engagement.

## Conclusion and uncertainty

**Disease–target:** moderate-confidence, reproducible association of NOS2 epithelial transcript with asthma state and Th2-high inflammatory biology; weak/conflicting support for a simple clinical severity gradient; insufficient evidence for a patient-level functional causal role or catalytic pathway requirement. The specific relation to airway inflammation is plausible but only subtype-coupled and model-supported at transcript level. Separating a biomarker from a driver remains the crucial open observation.

**Target–drug:** unresolved and not established by public data examined. Separate drug names/esters must not be pooled to manufacture a hit; the raw structures do not contain the queried drug. This negative limited screen is not itself a demonstration of non-binding and cannot support an affirmative indirect mechanism. There is currently no basis to inherit the asthma association as drug engagement, and the proposed complete NOS2/beclomethasone mechanism is therefore unsupported.

### Reproducibility and excluded results

Per-file commands and full numeric outputs are in `../analysis/clean_statistics.log`, `../analysis/clean_structure_terminal.log`, `../analysis/metabolite_identity.log` and their corresponding Python scripts. `../analysis/clean_statistics_terminal.log` records runtime/version execution; `../analysis/deseq_final.py` contains the stored transcriptome-wide DESeq2 contrast fitting routine; complete NOS2 rows are in the `DESeq2_GSE*.csv` files. Complete unrounded NOS2 expression matrices are in `../analysis/GSE161245_final_normalized_NOS2.csv`, `../analysis/FINAL_GSE67472_NOS2_samples.csv`, `../analysis/GSE280802_final_normalized_NOS2.csv` and `../analysis/NOS2normalized_GSE*.csv`. Input digests are printed in `../analysis/clean_statistics.log`; e.g. raw GSE161245 counts tar SHA256 `fb07f362e13a716b8d632bc3bac1c10cb716b9ae5a4b02c99fb64cc6004d77d8`, GSE67472 matrix `18b4606845b4ac35f52924ba7d6d3301025abd45188dc0fef091ad80e95c125b`.

Exploratory allergen scripts, failed package-dependency runs, partial CEL downloads, an old mislabelled POSTN/SERPINB2 control trace and broad unmatched text-search PDB results were eliminated from inference. A current NCBI Gene read instead verified 4843=NOS2, 10631=POSTN and 5055=SERPINB2. Those re-verified array controls show asthma deltas **2.1502 (POSTN)**, **2.1913 (SERPINB2)** and **2.9817 (CLCA1)** log2 units, with respective Welch p **1.809e-13**, **2.576e-16** and **1.725e-13**; they support that inflammatory signals are measurable in the cohort but do not make NOS2 causal. The earlier erroneous 8992=POSTN and 5270=SERPINB2 assignment is not relied upon (those IDs map to ATP6V0E1 and SERPINE1 respectively). No unsupported allergen-challenge values or failed structural-chemistry searches were used.

