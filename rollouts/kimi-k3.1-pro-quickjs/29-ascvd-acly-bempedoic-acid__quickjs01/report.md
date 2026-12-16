# ACLY–ASCVD and bempedoic acid: limited raw-data pilot

## Scope and audit trail

This was a local, restricted pilot, not a systematic review. I fetched primary sequence, chemical-coordinate, and crystallographic records and inspected them with JavaScript. I did **not** use target databases, literature conclusions, docking scores, or precomputed mechanism answers. Two GEO retrievals failed (an unsupported compressed matrix request and a 404 for an uncompressed `GSE43292` matrix), so no expression or human-genetic analysis was completed. Code and returned raw text are retained under `/app/analysis` as `raw.d1`, `raw.d5`, `raw.d6`, and `raw.d7`.

| Record | What the executed inspection established | What it cannot establish |
|---|---|---|
| UniProt `P53396` FASTA | Human ATP-citrate synthase sequence record, gene symbol `ACLY`; this anchors the protein identity. | Variant effects, tissue expression, LDL-C, or ASCVD risk. |
| RCSB `6QFB` CIF | Human ACLY holoenzyme determined by X-ray diffraction at **3.25 Å**, with modeled citrate, coenzyme A, Mg/ADP, and phosphate ligands. The record identifies polymer and ligand entities and ligand-site annotations. | Any bempedoic-acid or bempedoyl-CoA occupancy, affinity, inhibition, or tissue exposure. |
| PubChem name-resolved SDF | A bempedoic-acid chemical record, **CID 10472693**, with a 2D V2000 molecular graph. | A protein-bound pose, affinity, metabolic activation, or target engagement. A 2D SDF is not structural evidence of binding. |
| RCSB `7K7B` CIF | Inspection identified diphtheria toxin, not ACLY. It was therefore rejected as an irrelevant control/candidate. | Anything about ACLY. |

Importantly, **CoA in 6QFB must not be relabelled bempedoyl-CoA**, and the natural-ligand complex must not be presented as a drug complex. No atom-level bempedoic-acid/ACLY contact measurement was made.

## 1. Disease–target: ACLY → LDL cholesterol → ASCVD

**Assessment in this analysis: unmeasured; neither association nor causation is established here.**

The retrieved records establish the identity of human ACLY and show that it is an experimentally structurally characterized, ligand-binding enzyme. They contain no human cholesterol measurements, genotypes, atherosclerosis outcomes, perturbations, or tissue-expression matrices. Consequently, they cannot test even the first statistical step—an ACLY genotype/expression association with LDL-C—let alone mediation from LDL-C to ASCVD.

This absence is **not evidence against ACLY**. It means that a causal claim would be unsupported by the commands actually run. In particular, catalytic-ligand binding in a purified/crystallized protein complex does not demonstrate that human ACLY variation changes circulating LDL-C or clinical events.

### Evidence required to strengthen this link

1. **Common-variant genetic association with controls:** independently LDL-C-associated ACLY instruments, genome-wide significance/testing correction, ancestry-matched LD, weak-instrument checks, and replication.
2. **Rare-variant convergence:** carefully phenotyped loss-of-function or damaging-variant carriers versus suitable controls, with LDL-C and ASCVD evaluated separately and relatedness/population structure handled.
3. **MR with specificity checks:** ACLY cis-instruments, harmonized LDL-C and ASCVD data, and sensitivity analyses for pleiotropy, heterogeneity, winner's curse, and weak instruments. LDL-C-associated instruments alone would not prove that ACLY is the causal gene.
4. **Colocalization:** the same causal signal must be tested across ACLY liver eQTL/sQTL or pQTL, LDL-C, and ASCVD datasets; overlapping lead SNPs would be insufficient.
5. **Perturbation with controls:** human hepatocyte ACLY loss/gain experiments measuring lipoprotein/lipid phenotypes, with non-targeting guides, rescue, and orthogonal reagents, followed by in-vivo validation where feasible.
6. **Tissue localization:** raw liver, hepatic-cell-type, atherosclerotic-plaque, and matched-control expression/proteomics. Plaque–control differential expression alone would remain association and could reflect cell composition.

## 2. Target–drug: bempedoic acid → ACLY engagement

**Chemical identity: directly observed. Structural pocket engagement by bempedoic acid or an active metabolite: unmeasured. Net link grade: no direct engagement evidence generated in this pilot.**

The chemical fetch supports only the identity and connectivity record for bempedoic acid. The ACLY structure establishes experimentally observed coenzyme-A/citrate/nucleotide-associated structural context and thus supplies plausible pockets for future experiments. It does **not** show that bempedoic acid itself binds, that it is converted to bempedoyl-CoA, that such a metabolite occupies ACLY, or that occupancy inhibits the enzyme. I did not dock the SDF; even a favorable docking result would have remained a prediction.

A CoA-conjugate/active-metabolite mechanism should therefore be labeled a **testable mechanistic model**, not something demonstrated by these raw data. Likewise, no liver-versus-muscle expression or metabolite measurements were obtained, so **tissue selectivity remains undetermined**. Protein expression alone would not establish selective formation of an active CoA metabolite.

### Missing decisive observations

- ACLY–bempedoyl-CoA (or other proposed active form) **target engagement in intact human hepatocytes**, using an engagement assay with drug-free controls, dose/time courses, and ACLY-competition or genetic-loss controls.
- **Direct biochemical affinity and inhibition** using defined protein, substrate, cofactor, and metabolite conditions, with inactive-analogue and enzyme-mutant controls; parent bempedoic acid and its proposed active form should be tested separately.
- **Ligand-occupied structural data** identifying the chemical species and showing interpretable density and contacts. Natural CoA density is not a substitute.
- **Stable-isotope metabolite tracing** in human liver and skeletal-muscle systems to quantify formation of the proposed active species, coupled to ACLY engagement and rescued by genetic/pharmacologic controls.
- Human liver/muscle single-cell expression and proteomics as supporting localization, followed by metabolite/engagement measurements; expression by itself cannot demonstrate selectivity.

## Conclusions and limitations

The strongest completed observation is structural characterization of native human ACLY ligand complexes. The strongest bempedoic-acid observation is chemical identity. Neither bridges chemical structure to measured drug–target engagement, and neither connects ACLY to human LDL-C or ASCVD. Accordingly, neither requested causal chain can be endorsed from this limited trajectory. A confirmatory study should prioritize raw human ACLY cis-genetic data with LDL-C/ASCVD colocalization and, independently, intact-cell metabolite-resolved engagement of ACLY by the proposed active drug species.