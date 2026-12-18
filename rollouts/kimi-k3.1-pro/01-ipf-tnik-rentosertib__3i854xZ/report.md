# Establishing TNIK in IPF and rentosertib engagement

## Bottom line

I rebuilt the two links from raw GEO measurements, indexed raw cell counts, deposited crystal coordinates, crystallographic coefficient files, and primary chemical descriptors—not from a target–disease database or a drug-mechanism table.

| Question | My conclusion | Strength supported here |
|---|---|---|
| TNIK in IPF lung generally/IPF versus non-diseased tissue? | **Not supported as expression upregulation.** It did not distinguish IPF from control lung and tracked neither physiological severity nor the bulk fibroblast program. | Observed null/against evidence in one bulk cohort, with a covariate adjustment indicating slightly **lower**, not higher, IPF expression; nulls do not exclude cell-type-specific effects. |
| TNIK in activated lung fibroblasts? | **Cell-state association is supported but disease/causal activation is unproved.** TNIK is enriched in myofibroblast fibroblasts compared with ordinary fibroblast-like cells within IPF donors. | Paired observational association with within-donor cell-state controls; not a perturbation of TNIK. |
| Does the expression signal track fibrosis severity? | **No supported monotonic severity association.** | Null association across FVC, DLCO, and St George score in one deep clinical tissue cohort. There is no independent severity replication here. |
| Rentosertib binds human TNIK directly? | **Strong direct structural measurement supports binding to the human kinase domain in both deposited chains.** | Two co-crystallographic ligand instances, chemically checked identity, local sequence and pocket analysis, and local density calculations; caveats remain. |
| Does this show interpretable ATP-competitive inhibition? | **ATP/hinge-site engagement is structurally interpretable, but enzyme inhibition and ATP competition were not measured here.** | Structural convergence with AMPPNP (two chains in independently deposited 7XZR) and a shared hinge contact; no enzymatic assay or ATP-competition curve. |
| Is TNIK causally required for IPF fibroblast activation? | **Not established.** | No TNIK-targeted knockout/knockdown, rescue, or matched fibroblast-function assay was analyzed. |
| **Does the whole causal chain pass?** | **No.** A fine-grained state association and strong structural binding do not prove disease causality or ATP-dependent inhibition. | **Partially reconstructed only.** |

These distinctions matter: the structure-supported target–drug component is much better supported than the disease–target and causal-function components. I do not infer an IPF therapeutic effect from these data.

## Data and reproducibility

Inputs obtained on 2026-12-17 UTC (all public):

1. **GSE32537**, Affymetrix Human Gene 1.0 ST/GPL6244 [series matrix](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE32nnn/GSE32537/matrix/GSE32537_series_matrix.txt.gz), SHA256 `b4f7ed5cfc640577c68ad214b08d87955b55cc7f0b453996991772eb80eb5315`; [GPL6244 annotation](https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL6nnn/GPL6244/annot/GPL6244.annot.gz), SHA256 `99ee70f87e02c75ff1c8dc57b6c40c0482c7ef2760e004301315ac34344ac6dc`. Each sample is a distinct human lung aliquot. The GEO design explicitly states 167 interstitial-pneumonia subjects and 50 controls, no replicate subjects; actual disease distribution was IPF/UIP 119, control 50, NSIP 17, unclassifiable 13, RB-ILD 11, DIP 4, and COP 3. Values in the deposited matrix are probe-level, normalized, log-scale gene intensities: one annotated TNIK gene probe, 8092095 (range 5.54256–7.76833).
2. **GSE135893**, single-cell human lung. The full raw GEO matrix declares 33,694 genes × 114,396 cells but exceeds 1 GB. To avoid a full download, I used [UCSC Cell Browser lung-pf-control dataset.json](https://cells.ucsc.edu/lung-pf-control/dataset.json), which refers to this accession and unfiltered matrix, declares `Uint32`, 114,396 cells, and links the complete [cell metadata](https://cells.ucsc.edu/lung-pf-control/meta.tsv). 114,396 complete-cell records diagnose IPF 57,682 and control 31,644 cells, plus four other lung-disease groups. UCSC's public [per-gene offsets](https://cells.ucsc.edu/lung-pf-control/exprMatrix.json) were used for exactly 18 raw gene-vector records in exprMatrix.bin. Each deflated byte record was parsed according to UCSC's documented little-endian bytes-2:N gene-descriptor prefix, N+1:32-bit cell-count payload; every payload had exactly 114,396 counts. This is a format-preserving indexed access to archived assay measurement, not use of precomputed differential expression. Non-fibroblast cell types and rigid cell-count correction provide additional tests—not a convenient subset of cells. Technical sample source is `orig.ident`; biological donor ID is `Sample_Name`. Replicate libraries are summed within donor/cell stratum for pseudobulk.
3. **GSE272972**, primary human lung fibroblasts with nontargeting CRISPR Cas9 controls, RPTOR editing controls, and RICTOR editing controls; 18 raw `featureCounts` tables in the [GEO RAW tar](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE272nnn/GSE272972/suppl/GSE272972_RAW.tar), SHA256 `bc75778b0a5b45100916d6a25b7af2978cc9f6b4eb3a0680d944472f4b0344b6`. Three assay replicates per arm are labeled TGF-β1 or vehicle for 24 hours. All 18 sample descriptions say only "Male former smoker"; they do **not** label these as IPF patient cells or name multiple donors. I conservatively treat all edited backgrounds as parts of one primary-cell experiment, not three independent donors. Raw gene IDs match GPL6244's annotation and the canonical TNIK mapping; no article-level target–disease claim is inferred. This experiment was chosen *on sample metadata*, not a mechanism summary.
4. Human TNIK primary sequence [UniProt Q9UKE5](https://rest.uniprot.org/uniprotkb/Q9UKE5.fasta) and raw JSON (canonical kinase domain residues 25–289, earlier feature data also downloaded in `analysis/data/`). PDB references used were [8ZML](https://files.rcsb.org/download/8ZML.cif), which explicitly declares human Q9UKE5 polypeptide chains A and B, and [7XZR](https://files.rcsb.org/download/7XZR.cif), which has adenylyl-imidodiphosphate (AMPPNP; ANP) crystallographically bound in the same domain. A direct sequence test established exact equality of the 303-residue deposited sequence to canonical TNIK residues 10–312 (no erroneous +9 numbering).
5. Rentosertib: PubChem CID 164938183 corresponded to company identifier `Ins018_055` in retrieved descriptors: formula C27H30FN7O, molecular weight 487.6, InChIKey `ZVDNXHUSIKGTSF-UHFFFAOYSA-N`. RCSB Chemical Component `A1D8H` has the identical InChIKey; its chemical dictionary (36 nonhydrogen atoms) and PubChem 3D SDF match by RDKit canonical tautomer enumeration and a 36/36 substructure match. SMILES strings differ on an imidazole tautomer but **not** on the heavy-atom chemical graph; they were not treated as different drugs. [CCD record](https://data.rcsb.org/rest/v1/core/chemcomp/A1D8H).
6. Diffraction evidence: deposited [8ZML validation XML](https://files.rcsb.org/pub/pdb/validation_reports/zm/8zml/8zml_validation.xml.gz) and raw [structure-factor CIF](https://files.rcsb.org/pub/pdb/data/structures/divided/structure_factors/zm/r8zmlsf.ent.gz). Resolution is 2.489 Å, X-ray P212121, two nonidentical polypeptide/ligand instances. Also downloaded other TNIK PDB entries indexed from Q9UKE5 as candidate-binding controls; none is rentosertib besides 8ZML (candidate inhibitor complexes 2X7F, 5AX9, 5D7A, 6RA5/6RA7 contain different compounds; 7XZR supplies AMPPNP reference).

Scripts and stable tables are under `/app/analysis/src/` and `/app/analysis/results/`; selected raw results are in `/app/proof/validation/`. Reproduction must respect the declared compressed-gene record format. Chain names C/G in mmCIF are ligand label-chain IDs while corresponding author protein chains are A/B; all final contact tables use author protein A/B, avoiding a straightforward ligand–chain labeling error.

## Link 1: IPF lung TNIK

### Whole-tissue expression does not go up with IPF

`analysis/src/bulk_GSE32537.py`, saved outputs `analysis/results/GSE32537_statistics.log`, `analysis/results/GSE32537_all_transcript_ipf_control.csv`:

| Analysis | Result |
|---|---:|
| IPF mean TNIK (n=119) | 6.77411 (SD 0.40690) |
| Control mean TNIK (n=50) | 6.87064 (SD 0.27198) |
| Crude IPF-minus-control difference | **−0.09653 log₂-intensity units** |
| Mann–Whitney two-sided p | 0.20806 |
| Probability under the rank statistic that IPF expression is higher | **0.40405** |
| Welch-t transcript-wide rank/q for TNIK | 8,120/11,950 measured transcripts; BH q=0.10865 |
| Age, sex, smoking and intercept-adjusted OLS, HC3 IPF coefficient (95% CI) | **−0.16781 (−0.29893 to −0.03669), p=0.01213** (2^difference−1 = −11.0% linear-scale ratio) |

The statistical covariates were recorded independently of expression. Age/sex/smoking adjustment mildly accentuates an effect opposite to upregulation. The diagnosis groups include diseases other than IPF, but their small samples do not support a broad claim of TNIK/IPF specificity. This matrix gives **no evidence for TNIK upregulation in bulk IPF lung**.

### Positive control is a real fibroblast/ECM signal, not inert data

Five measured fibroblast/ECM markers—COL1A1, COL3A1, FAP, POSTN, ACTA2—plus THY1 and PDGFRA were each replaced by their across-sample rank and averaged; the resulting score was z-standardized to mean 0 and SD 1 across all 217 samples. This exploratory composite marker score changes markedly:

| Probe | Gene | IPF–control log₂ difference | BH q |
|---|---|---:|---:|
| 8016646 | COL1A1 | +1.7733 | 1.65e−21 |
| 8046922 | COL3A1 | +1.6167 | 2.41e−18 |
| 7934906 | ACTA2 | +0.6269 | 1.05e−10 |
| 8056257 | FAP | +1.3659 | 5.52e−15 |
| 7971077 | POSTN | +1.5706 | 1.68e−11 |
| 7952268 | THY1 | +1.7108 | 3.64e−19 |
| 8095080 | PDGFRA | −1.1092 | 1.83e−19 |

Marker-score control/IPF means are −0.931/+0.449; Mann–Whitney p=3.04e−16 (for n=50/119). **The within-IPF TNIK marker-score association is Spearman ρ=−0.00772, p=0.921**, so TNIK does not track this bulk fibroblast/ECM program even though the program responds strongly in IPF. This is a correlation within the same samples, not an independent severity replication. Marker values are individual measurements from the array annotation and matrix, not imported effect sizes.

![TNIK bulk comparisons](figures/bulk_TNIK_severity.png)

### Physiological and symptomatic severity

Ordinary linear models on IPF samples predicted TNIK from the physiological endpoint plus age, sex, and smoking, HC3 heteroskedasticity-robust errors; endpoint-rank sensitivity was concordant:

| Endpoint | Complete n | HC3 coefficient per percentage point (95% CI) | Model p | Unadjusted Spearman rho |
|---|---:|---:|---:|---:|
| FVC % predicted (higher better) | 109 complete-record samples for the adjusted model | +0.0033827 (−0.0014905, +0.0082558) | 0.17367 | +0.09082, p=0.330 |
| DLCO % predicted (higher better) | 93 | +0.0008482 (−0.0030023, +0.0046987) | 0.66593 | −0.00599, p=0.953 |
| St George's total score (higher worse) | 111 | −0.0013793 (−0.0048596, +0.0021009) | 0.43728 | −0.05527, p=0.550 |

Total n was 119 IPF samples; the table's reported complete-case n is for each adjusted model. These endpoints are meaningful fibrosis burdens but not histologic-score surrogates. Data support **no detected severity-tracking TNIK transcript**, not proof of no biological role.

### Cell-state association, not inflated single-cell evidence

Raw TNIK has only **14,777 counts in 11,774/114,396 cells** (total mean 0.129 counts/cell, range 0–9). Cell-level mean log2(CPM+1) across all diagnoses (denominators are not IPF alone) shows the cell-state enrichment used in the donor-level test:

- fibroblasts (427 cells): 0.4637 mean, TNIK detected 6.09%;
- PLIN2+ fibroblasts (1,287): 0.6085 mean, detected 8.55%;
- myofibroblasts (1,712): 1.0683 mean, detected 13.79%;
- HAS1-high fibroblasts (179, all TILD001): 1.6559 mean, detected 26.26%; that group can't be independently compared with controls and isn't allowed to dominate inference.

Detection of myofibroblast-like cells was tested within the same donor against the reference set `Fibroblasts` plus `PLIN2+ Fibroblasts`. HAS1-high cells were excluded as a single-donor grandchild cluster. Smooth muscle/mesothelial and nonmesenchymal cells were not falsely included in the test pool. For the stringent control (at least 20 cells in *both* strata), six IPF donors remain:

| IPF donor | Myofibroblast TNIK detection | Reference-fibroblast TNIK detection | Cell n in each stratum |
|---|---:|---:|---:|
| TILD001 | 19/53=18.87% | 81/837=9.68% | 53/837 |
| TILD006 | 13/117=11.11% | 1/44=2.27% | 117/44 |
| TILD015 | 31/94=32.98% | 2/36=5.56% | 94/36 |
| TILD028 | 10/104=9.62% | 2/40=5.00% | 104/40 |
| VUILD53 | 3/26=11.54% | 0/40=0% | 26/40 |
| VUILD59 | 53/324=16.36% | 18/288=6.25% | 324/288 |

Mean within-donor advantage **+0.1195 (11.95 percentage points)**; all six paired donor strata are positive. Exact two-sided paired sign-flip permutation p=0.03125, not a t test using cells as though they were independent donors. The stringent 20-cell-per-stratum cutoff reduces the possible donor count and is a precision/stability choice, not independent replication; only six donors support the primary cell-state inference.

Leave-one-donor-out sets each retain all five positive differences (mean +0.0886 to +0.1342 fraction; minimum attainable five-donor exact p=0.0625). A seeded nonparametric donor bootstrap (100,000 draws) gives a 95% percentile interval of +0.0739 to +0.1858 fraction. These are internal stability calculations, not extra donors or external replication; `analysis/src/report_audit.py` and `analysis/results/report_cell_state_audit.json` reproduce them from raw counts.

In myofibroblasts (n=8 IPF, n=4 control donors; >=20 cells per donor) the mean log2(CPM+1) difference is **+0.2406 with Mann–Whitney p=0.5697**; IPF detection is 18.08%, control 9.96%, p=0.0727. For fibroblasts pooled across the included states, the difference is −0.3633, Mann–Whitney p=0.7242 (n=8 IPF/5 controls). Control mesenchymal depth is sparse, cluster composition can be confounded by anatomy/recovery, and there are not adequate control HAS1-high cells. **These disease-group comparisons do not establish IPF specificity, and the within-IPF cell-state contrast is not a driver experiment.**

In the six-donor test, mean UMI depth is **673 UMI/cell lower** in myofibroblasts than reference cells. A simple higher-capture-depth explanation would predict less, not more, RNA detection, so it does not account for the observed direction. This addresses only the most superficial depth confound, **not** other capture, ambient-RNA, or cell-assignment biases. As an internal state-annotation check, CTHRC1 detection rises by +0.1984 fraction and POSTN by +0.4150 fraction in the same six donor strata (both sign-flip p=0.03125), whereas COL3A1 (+0.1226, p=0.0625) is weaker.

![Cell-state matched test](figures/cell_state_and_controls.png)

`analysis/src/fetch_GSE135893_vectors.py`, `analysis/src/offline_GSE135893.py`, `analysis/src/cell_state_pair.py`, `analysis/results/IPF_paired_cell_state.csv`, and `analysis/results/GSE135893_donor_statistics.csv` are the audit trail. The six consistent signs (6/6) are not a pharmacodynamic result; these are unperturbed samples and only six donors at the stringent cutoff.

### Controlled TGF-β activation is not TNIK activation

GSE272972 raw count libraries are 12.7–25.0M. Under the nontargeting CRISPR control, on log2(CPM+1), TGF-β1 causes directionally sensible fibroblast-activation responses: ACTA2 +5.5967, COL1A1 +1.5779, COL3A1 +0.6981, CCN2 (CTGF) +2.8405, SERPINE1 +6.1336, POSTN +0.6746, FAP +0.4986. TNIK instead changes by **−0.24413**. MAP4K4, a comparator kinase, is strongly down (−1.21331 log units).

With only three replicates per arm, all 20 exact two-arm assignments imply a two-sided p=0.10 (the minimum possible two-sided p in this unpaired 3-versus-3 permutation); the negative treatment difference is not significant. Changes in RPTOR-edited (−0.81570) and RICTOR-edited (−0.10023) backgrounds are exploratory comparisons, not independent-donor or TNIK-perturbation evidence. Library-depth normalization uses actual summed counts in the raw tables, with the same log2(CPM+1) metric across conditions.

**Disease–target verdict:** moderate within-IPF/myofibroblast **association** at the transcript level; no causal activation, no bulk upregulation, no detected clinical severity trend, and no mRNA/protein co-assay. "Moderate" reflects consistency and leave-one-donor-out stability within this cohort, not independent replication. The extra HAS1-high signal from one donor is a hypothesis-generating lead rather than a disease-wide effect. The controlled TGF-β experiment triggers established fibroblast markers but does not induce TNIK significantly; it perturbs the pathway, **not TNIK**.

## Link 2: Direct engagement by rentosertib

### Structural chains and composition

8ZML has two modeled human TNIK constructs (residues 10–312) each carrying `A1D8H` at 36 modeled heavy atoms, full occupancy. The model sequence test exactly reproduces TNIK 10–312. Residue/number normalization therefore is valid with **Cys108, not a categorical different Cys117**. The deposited protein is the annotated human TNIK N-terminal kinase domain (25–289), not a docking model thrown into an unrelated kinase.

Local chain-aware atom distance calculation on the exact crystal coordinates, with the offending symmetry/different-chain neighbors excluded, gives 24/23 protein residues within 4.2 Å of the ligand in A/B. Crucially:

| Site | 8ZML chain A | 8ZML chain B | AMPPNP in 7XZR |
|---|---:|---:|---:|
| Rentosertib amide carbonyl O01 to Cys108 backbone N | **3.0357 Å** | **3.1923 Å** | AMPPNP adenine N1 to Cys108 N = **3.0598 Å (chain A), 2.8768 Å (chain B)** |

The two ligand instances have a local H-bond-consistent peptide-hinge contact also seen with the ATP analog. The ligand occupies the protein's **canonical nucleotide-binding/hinge site**; additional local contact residues include Lys54 and Met105. I did not superpose the complete ligands or calculate an alignment RMSD: my calculation establishes shared local contacts within their respective crystals. Interpretable ATP-site engagement means known ligand identity, a location on the native kinase domain, and shared contact geometry with AMPPNP—not demonstrated displacement of ATP itself.

My tested comparison is *not* a docking result. No target/drug activity API, target/deep-learning embedding, literature claim, or docking-score positivity needed to be interpreted as binding.

### Local electron-density support rather than a deposit-name assumption

Both ligand instances have uniform modeled occupancy but distinct coordinates. The raw structure-factor coefficients are 25,185 reflection rows (25,156 measured F_obs). I computed the maps using the deposited FWT/PHWT and DELFWT/PHDELWT coefficients, then standardized using each map's own full-grid intensity SD. At modeled atom centers:

| Component | Chain A mean local 2Fo-Fc-like σ | Chain B mean | Residual statistics |
|---|---:|---:|---|
| Rentosertib, 36 atoms | **+2.868 σ** | **+2.559 σ** | chain A 0%; chain B 5.6% atoms with residual value below −2σ |
| Ordered water oxygens, 144 oxygens | mean +1.319σ | mean +1.333σ | residual mean ~+0.77σ |

Median A/B ligand values are above all 144 same-crystal ordered water oxygen local values. Thirty-five of 36 chain A and 35/36 chain B ligand atoms show positive primary density; random-solvent jitter around water centers has mean 0.017σ. Ordered waters are a deliberately conservative **modeled** positive reference, not an unbiased negative or background control. The raw validation XML independently records ligand real-space R correlations **0.930/0.903**, RSR **0.089/0.119**, average occupancy 1.0, occupancy-supported local-density metric EDIAm 0.542/0.364, and 36 atom sets; these are validation outputs attached to the deposit, not my independent refinement. Bond/angle strain is notable: Mogul bonds RMSz 2.71/2.70 and angles RMSz 1.59/1.51. Full-resolution global R/Rfree is 0.2556/0.3263 and is modest quality, not uniformly excellent.

![Raw ligand and water density comparisons](figures/pdb8zml_maps.png)

These **model-dependent** maps use deposited phases/coefficients; they are not unbiased omit maps. No ligand-omitted model was independently refined here, so phase model bias remains. This caveat is substantive: an unweighted direct comparison of the raw `F_meas_au` and `F_calc_au` CIF columns (scale-only Rfree 0.4635 on 1,315 free flags) did not reproduce the deposit's refined global Rfree 0.3263. That comparison is not the refinement program's likelihood objective—the relevant weighting/resolution scheme is unknown—but it prevents me from claiming exact independent reproduction either of global refinement or of an unbiased local fit. I therefore report only a **local readout of deposited coefficients** and the attached real-space validation values, not high-grade independent electron-density proof. A convincing next check would use explicitly documented amplitude-to-map conversion and weighting, full-model refinement without the ligand, and inspection of unbiased difference density—not a docking score as a substitute.

### What I cannot establish about competitive inhibition

Overlap with canonical AMPPNP pocket contacts indicates an ATP-site binder, **not kinetic proof that binding lowers TNIK catalytic activity or that inhibition is ATP-competitive**. Raw public crystal coordinates by themselves do not tell me:

- substrate turnover rate, catalytic efficiency, or ATP Michaelis constant,
- Kd/koff/kon (structure is not affinity),
- an ATP concentration response curve or mechanism-of-inhibition displacement fraction,
- that an ATP-surrogate experiment displaces rentosertib,
- human-fibroblast site/target engagement/cellular concentration,
- TNIK-selectivity against human kinases needed to distinguish off-target IPF effects.

The minimum observations needed for **direct competitive inhibition** are enzymatic TNIK with a defined substrate, fixed ATP levels spanning below/above Km, multiple rentosertib concentrations, replicate IC50/Km estimates, and comparison of a competitive-inhibition model with noncompetitive/mixed alternatives. Orthogonal biophysical binding (e.g. native MS, ITC, or DSF with/without an ATP analog), displacement of a TNIK-binding tracer by rentosertib, and counter-screening across similar ATP-binding kinases would tighten the claim. Shared Cys108 hinge geometry and local density are stronger than computational binding prediction but are not equivalent to enzyme kinetics.

### Target–drug verdict

**Direct binding to the protein domain: strong, direct experimental measurement and convergent hinge-site interpretation. Implication of ATP-competitive catalytic inhibition: mechanistically interpretable structural hypothesis that shares the reference site, not demonstrated kinetics.** Crystallographic occupancy is not automatically target selectivity and no claim on IC50 emerges here.

## Causal boundary of the whole chain

I did not demonstrate TNIK loss/gain altered human IPF-fibroblast matrix production, migration, contraction, or functional lung outcome, with controls. In particular, the TGF-β1 fibroblast experiment is pathway perturbation, **not TNIK perturbation**, and shows no significant TNIK induction. Bulk protein abundance and pTNIK/kinase activity were also not measured. Cell-state enrichment can be a developmental lineage marker, response secondary to ECM, an ambient signal, or a cell-classification artifact; no mRNA versus protein link follows from it automatically.

To establish causal disease relevance, use human fibroblasts from independent IPF and matched control donors. Direct TNIK knockdown/CRISPR loss-of-function should include at least two independent targeting constructs, a nontargeting control, on-target confirmation, viability/proliferation monitoring, and rescue with both wild-type and guide-resistant kinase-dead TNIK. Readouts should include collagen, F-actin, contraction, and myofibroblast markers while controlling for overall RNA/cell number; donor-level replication and TGF-β pathway-activation controls would test whether the effect generalizes and depends on TNIK activity. Rentosertib perturbation would additionally require matched target engagement, drug-free/vehicle and structurally unrelated inactive controls, and tests that phenotypic effects track loss of TNIK rather than broad kinase inhibition. None of those experiments was performed here.

**Final chain status: partial disease–target support (cell-state association), with the stronger whole-tissue and severity predictions not upheld; strong direct target–drug binding support; no complete causal pathway or direct ATP-competitive inhibition proof.**

