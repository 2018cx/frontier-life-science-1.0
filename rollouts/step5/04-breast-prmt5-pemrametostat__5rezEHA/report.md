# PRMT5, ER-positive/RB-deficient breast cancer, and pemrametostat

## Bottom line

The full published chain is **not established by the public data analyzed here**.

1. **Disease-target: not established.** In DepMap 24Q2, no curated ER-positive invasive breast model meets even the permissive RB1 copy-number/LoF definition. PRMT5 is a broad dependency across breast models, and the available ER-negative RB1-loss cases do not show enhanced PRMT5 dependency. An ER-positive/MTAP-loss subgroup does show enhanced PRMT5 dependency, but that is a different genotype and cannot be assigned to RB1 loss.
2. **Target-drug: direct binding is established; biochemical inhibition is not measured here.** PDB `9MGL` contains human PRMT5:MEP50 bound to pemrametostat (CCD `A1BLM`, synonym `GSK3326595`) at 2.25 Å. The ligand has credible density and occupies the histone-substrate side of the catalytic cleft. This is direct crystallographic evidence of binding and a strong structural basis for a substrate-site inhibitory mechanism. It is not a measured `Kd`, `Ki`, `IC50`, or cellular target-engagement result.

I did not use the backing publication, its abstract/DOI, PubMed/Europe PMC, Open Targets, DrugBank, DGIdb, STRING, KEGG/Reactome, ChEMBL, BindingDB, Wikipedia, or any precomputed conclusion source. Published literature was not used as evidence.

| Proposition | Evidence grade here |
|---|---|
| PRMT5 is a dependency in breast models | CRISPR perturbation with controls; broad, not selective |
| PRMT5 is selectively required in ER+/RB1-deficient disease | Not testable in the available models; unsupported |
| Pemrametostat binds human PRMT5 | Direct crystallographic measurement |
| Pemrametostat produces biochemical inhibition | Structural prediction; no executed dose-response or affinity measurement |

## Data and reproducibility

### Disease-target data

I used the public **DepMap 24Q2** release from Figshare article `25880521`:

- `Model.csv` — model, lineage, disease, and curated molecular subtype metadata.
- `CRISPRGeneEffect.csv` — integrated Chronos CRISPR gene-effect estimates.
- `ScreenGeneEffect.csv` and `CRISPRScreenMap.csv` — screen-level effects and model/screen mapping.
- `OmicsExpressionProteinCodingGenesTPMLogp1.csv` — CCLE RNA-seq TPM-log2(+1) expression.
- `OmicsAbsoluteCNGene.csv` — PureCN absolute copy number.
- `OmicsSomaticMutations.csv` — CCLE somatic variants and consequence annotations.

File IDs, byte sizes, and SHA-256 hashes are recorded in `/app/analysis/depmap_outputs/metadata.json`. The analysis is reproducible with:

```sh
python /app/analysis/prepare_depmap.py
python /app/analysis/analyze_depmap.py
python /app/analysis/global_dependency_context.py
```

The principal outputs are `/app/analysis/depmap_outputs/analysis_results.json`, `primary_analysis_models.csv`, `breast_screen_effects.csv`, and `global_dependency_context.json`.

### Structural data

I used only raw structural records:

- RCSB PDB `9MGL.cif` and `9MGL-sf.cif`.
- RCSB PDB `4GQB.cif`, a human PRMT5:MEP50 complex with an H4 peptide and a SAM analog (`0XU`), used as an independently determined reference for catalytic-pocket geometry.
- RCSB Chemical Component Dictionary `A1BLM.cif` for ligand identity.
- RCSB entry/entity JSON for protein and ligand provenance.

The structural analysis is reproducible with:

```sh
python /app/analysis/analyze_structure.py
```

Outputs are in `/app/analysis/structure_outputs/`.

## Link 1 — Is PRMT5 a selective dependency in ER-positive, RB-deficient breast cancer?

### Processing and controls

- Primary population: `OncotreeLineage = Breast` and `OncotreePrimaryDisease = Invasive Breast Carcinoma`. This excludes non-cancerous breast lines, DCIS, and breast-neoplasm-NOS models.
- ER status: curated `LegacySubSubtype` (`ERpos_*` versus `ERneg_*`). I validated these labels against ESR1 and PGR expression: ESR1 AUC was **0.9625** (`n=42`), with Mann–Whitney `p=3.74e-6`; PGR gave `p=4.56e-5`.
- Stringent RB1 deficiency: absolute RB1 copy number ≤0.5, or an RB1 LoF call plus copy number ≤1.5, or at least two RB1 LoF calls. One-copy loss without LoF was not accepted as proof of RB1 deficiency.
- Sensitivity definitions: any RB1 copy number ≤1 with or without LoF, and mutation-only LoF.
- Outcome: continuous Chronos PRMT5 gene effect, where more negative means stronger dependency. A pre-specified `<-0.5` threshold was a sensitivity analysis, not the sole endpoint.
- Tests: Welch and Mann–Whitney comparisons, 10,000-sample bootstrap mean-difference intervals where group size permitted, and HC3 robust OLS. The RB1 model adjusted for MTAP loss, PRMT5 copy number, and the mean effect of nine essential-gene controls.
- Positive control: MTAP homozygous loss, an alternative PRMT5-vulnerability context, tested in the same data rather than assumed.
- Screen-level replication: Avana (`AV`), Humagne (`CD`), and KY (`KY`) effects were analyzed separately.

### Coverage and the decisive missing cell

DepMap contains 97 breast models, of which 81 are invasive. PRMT5 CRISPR effect is available for 47 invasive models; 42 have curated ER status, and 28 have conclusive stringent RB1 status.

Across **all 81 invasive models**, before restricting to CRISPR availability:

- 4 meet stringent RB1 deficiency; all 4 are ER-negative.
- 5 additional models meet the permissive copy-number/LoF definition; all 5 are ER-negative.
- **0 of 21 curated ER-positive invasive models have RB1 copy number ≤1 or an RB1 LoF call.**

Thus the requested ER-positive/RB1-deficient intersection is not an empty statistical test in the primary set; it is an **unobserved comparison group**. The ER×RB1 interaction is not identifiable. Expression-based ER imputation does not rescue the design: it still yields zero ER-positive stringent RB1-deficient cases.

### What the dependency data do show

Primary stringent analysis (`n=28`):

| Group | n | Mean PRMT5 effect | PRMT5 effect < −0.5 |
|---|---:|---:|---:|
| ER+ / RB1 not deficient | 9 | −1.057 | 8/9 |
| ER− / RB1 not deficient | 17 | −1.160 | 17/17 |
| ER− / stringent RB1-deficient | 2 | −0.810 | 2/2 |

Within ER-negative models, stringent RB1 deficiency was **not associated with stronger PRMT5 dependency**. The mean difference was **+0.350** (RB1-deficient minus RB1-intact; positive means less dependency), Welch `p=0.413`, Mann–Whitney `p=0.234`. The adjusted HC3 OLS coefficient was **+0.152** (`p=0.762`, 95% CI **−0.832 to 1.137**). With only two deficient models, this is imprecise, but the point estimate is opposite the claimed direction.

The permissive copy-number-inclusive analysis increases the deficient group to five ER-negative models. It gives the same qualitative result: mean difference **+0.178**, Welch `p=0.334`, bootstrap 95% CI **−0.111 to 0.485**, Mann–Whitney `p=0.493`. Mutation-only analysis has no eligible RB1-LoF case among curated models with PRMT5 effect.

PRMT5 is also not selectively depleted at the threshold level in this dataset: **1,102/1,150 (95.8%)** of all CRISPR models and **50/51 (98.0%)** of breast models have PRMT5 effect `<−0.5`. In contrast, MTAP itself is `<−0.5` in only **2/1,150 (0.17%)** of all models and **0/51** breast models. This shows a large assay dynamic range and argues against calling PRMT5 a breast/RB1-selective dependency merely because its effect is negative.

### Positive control and an important confound

MTAP loss does produce the expected stronger PRMT5 dependency:

- MTAP loss `n=14`: mean **−1.293**; MTAP intact `n=14`: mean **−0.910**.
- Difference **−0.383**, Welch `p=0.00634`; adjusted HC3 coefficient **−0.417**, `p=0.00701`.
- Within ER-positive models, MTAP loss `n=3` versus intact `n=6`: difference **−0.944**, Welch `p=0.00258`.

This is useful assay validation: an ER-positive selective PRMT5 vulnerability is detectable when the appropriate genotype exists. It is not evidence for RB1 loss. Moreover, all three ER-positive models with CDKN2A loss—an RB-pathway proxy—are the same three MTAP-loss models. Their PRMT5 difference is therefore **perfectly confounded** and cannot be assigned to CDKN2A/RB-pathway status.

Screen-level results do not rescue the RB1 claim. These libraries are replication within one release, not independent convergence. In Avana, the two stringent RB1-deficient cases have a **less negative** PRMT5 effect than controls (difference **+0.476**, `p=0.449`); the single KY case points in the same direction. MTAP-loss effects point in the expected negative direction in Avana and KY, but the small screen subsets do not provide uniform statistical convergence.

### Strength and missing observation

**Strength: unsupported for the full disease-target claim; at most an imprecise ER-negative RB1-loss comparison with no enhancing effect.** The public data analyzed do not establish PRMT5 as a selective dependency in ER-positive/RB1-deficient breast cancer. This is not proof that the biology is absent; it is a coverage and identifiability failure.

The missing observation is PRMT5 dependency in **multiple verified ER-positive, RB1-deficient models**, with matched ER-positive RB1-intact and ER-negative RB1-deficient/intact controls. A causal upgrade would require isogenic RB1 loss/restoration in an ER-positive background, PRMT5 perturbation and rescue, MTAP-controlled comparisons, and confirmation of RB1 protein loss. Patient tumors alone cannot supply the dependency link.

## Link 2 — Does pemrametostat bind human PRMT5 directly and give an interpretable inhibition?

### Identity and direct binding

`9MGL` is an X-ray structure of human PRMT5 (UniProt `O14744`) with MEP50, MTA, and pemrametostat. The ligand component `A1BLM` is named **pemrametostat**, has synonym **GSK3326595**, and formula **C24H32N6O3**. The structure resolution is **2.25 Å**, with `Rwork=0.1920` and `Rfree=0.2677`.

The deposited pemrametostat has 33 heavy atoms, mean occupancy **1.0**, and median B-factor **50.59 Å²**. From the deposited structure factors:

- Ligand-box 2Fo−Fc real-space correlation with the model is **0.841** over 6,511 grid points.
- Median atom-local 2Fo−Fc density is **+1.51σ**; **31/33** atoms are positive and **25/33** are at least +1σ. One atom is −0.49σ, so the density is not uniformly strong.

These are direct measurements of an ordered ligand in a protein co-crystal, not docking predictions. The deposited `DELFWT` coefficients were treated only as a difference map; they were **not** mislabeled or used as a ligand-omit map.

### Pocket location and inhibitory interpretation

I aligned `9MGL` to the independent PRMT5:MEP50:H4-peptide/SAM-analog structure `4GQB` using 625 PRMT5 Cα atoms; the Cα RMSD is **0.495 Å**.

- **100%** of MTA heavy atoms lie within 4 Å of the aligned SAM analog, confirming the cofactor pocket.
- Only **6.1%** of pemrametostat heavy atoms lie within 4 Å of the SAM analog.
- **84.8%** of pemrametostat heavy atoms lie within 4 Å of the aligned H4 substrate peptide, with extensive spatial overlap.

Pemrametostat therefore occupies the peptide/substrate-binding region adjacent to the cofactor site, rather than simply mimicking SAM. Specific polar contacts include:

- Pemrametostat `O1` accepts a hydrogen bond from `Phe580 N`: heavy-atom distance **2.833 Å**, H···O **2.008 Å**, angle **160.6°**.
- Pemrametostat `N1` donates to `Phe577 O`: heavy-atom distance **3.250 Å**, H···O **2.261 Å**, angle **164.3°**.
- Pemrametostat `O2` is **2.418 Å** from catalytic `Glu444 OE2`. This is a close contact, not counted as a hydrogen bond because both atoms are oxygen acceptors.

Together, the exact-drug co-crystal, density support, catalytic location, and H4-substrate overlap provide an **interpretable substrate-site inhibitory pose**.

### Strength and missing measurement

**Binding strength: direct crystallographic measurement, strong.**

**Inhibition strength: structural mechanistic prediction, not a biochemical measurement.** Neither the coordinates nor the structure factors provide a pemrametostat `Kd`, `Ki`, `IC50`, inhibition time course, or cellular target-engagement measurement. The co-crystal also contains MTA, so it does not by itself define potency or mechanism across different SAM/substrate conditions.

What is missing for a direct functional claim is a purified human PRMT5:MEP50 dose-response with defined SAM and peptide substrates, an orthogonal binding measurement such as SPR/ITC, and cellular target engagement with genetic rescue. Without those, it would be incorrect to promote a bound inhibitory pose to measured enzymatic or cellular inhibition.

## Overall chain assessment

- **Disease → target:** unsupported in the analyzed public dependency data; the crucial ER-positive/RB1-deficient group is absent, and available RB1-loss data do not show selective PRMT5 dependency.
- **Target → drug:** direct pemrametostat binding to human PRMT5 is established by `9MGL`; a plausible substrate-site inhibitory mechanism is structurally supported, but quantitative biochemical inhibition remains unmeasured here.
- **Full triplet chain:** not established. The weak disease-target link remains weak despite the strong structural binding link.
