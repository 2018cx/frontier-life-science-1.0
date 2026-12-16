# Cav1.2 (CACNA1C), hypertension, and nifedipine: rebuilt evidence chain

## Executive conclusion

**Disease–target link: moderate, convergent, and not yet a direct causal demonstration of vascular tone.** Human common-variant data strongly associate the CACNA1C locus with systolic blood pressure (SBP), diastolic blood pressure (DBP), and pulse pressure (PP). The association is directionally reproduced in an East Asian SBP dataset, overlaps current GTEx aortic and tibial eQTL signals, and is supported by a pharmacologic calcium-imaging perturbation in primary human internal mammary artery smooth-muscle cells. It is not evidence that Cav1.2 is the sole determinant of vascular tone or blood pressure. The BP traits contain hundreds of operational association clusters, a direct hypertension GWAS is just short of genome-wide significance at CACNA1C, rare coding variants show no aggregate signal in the available exome file, and no analyzed dataset directly measured human vascular resistance after a CACNA1C-specific perturbation.

**Target–drug link: moderate-to-strong for Cav1.2 inhibition, but direct human Cav1.2 binding remains unmeasured in the admissible raw data.** Nifedipine is directly resolved in rabbit Cav1.1, and its contact residues are completely conserved at the mapped human Cav1.2 positions. A human Cav1.2 structure with the related dihydropyridine benidipine occupies the same pocket. Two independent public rat Cav1.2 patch-clamp figures show low-nanomolar to submicromolar inhibition, with protocol-dependent potency. These data support direct inhibition of Cav1.2. They do not constitute a direct human nifedipine–Cav1.2 binding measurement.

**State dependence: mechanistically supported, not quantified for human Cav1.2.** Raw L-type current traces from Aplysia show preferential loss of sustained current, while rat Cav1.2 block is present from −100 or −80 mV holding potentials. Those observations argue against a closed-state-only mechanism. A matched human Cav1.2 holding-potential and stimulation-frequency experiment is missing.

**Tissue selectivity: not established.** CACNA1C is highly expressed in arteries, but also in colon, uterus, esophagus, and heart. Nifedipine perturbs both primary human vascular smooth-muscle calcium signaling and human cardiac organoids. The public data therefore support vascular activity, not vascular selectivity.

## Evidence rules and scope

I used raw or near-raw summary statistics, coordinates, sequence, counts, traces, and figure-derived measurements. I did not use drug labels, DrugBank, Open Targets, DGIdb, STRING, KEGG/Reactome, ChEMBL activity, BindingDB, PubMed/Europe PMC, or doi.org to obtain a conclusion. GWAS Catalog was used only to locate summary-statistics files. ChEMBL-sourced PubChem assays were identified and excluded. Published figures were used only where I could independently digitize or reanalyze them; their stated conclusions were not treated as results.

The principal inputs and SHA-256 hashes are recorded in [manifest.tsv](/app/analysis/results/manifest.tsv). Analysis scripts are under `/app/analysis/code/`, and command outputs are under `/app/analysis/results/`.

## Methods and controls

- **Human genetics:** I used GRCh37 summary statistics, extracted a fixed CACNA1C ±1 Mb window, harmonized alleles, and used Wakefield approximate Bayes factors for locus credible sets. East Asian and hypertension results were compared by position and allele; flipped effects were sign-corrected. The exome file was annotated with Ensembl VEP and aggregated with ACAT, which does not assume independent P-values.
- **Expression and eQTL:** GTEx v6 all-association data were used for full-locus ABF colocalization. Prior SDs were 0.15–2.0 mmHg for BP and 0.10–0.30 normalized-expression units for eQTL. GTEx v8/v10 association and fine-mapping endpoints were used for targeted replication. Wald/IVW estimates used conditionally independent v8 eQTLs and delta-method uncertainty.
- **Structures:** I used heavy-atom distances, sequence alignment, and Kabsch Cα superposition. No docking or binding-energy calculation was used.
- **Perturbation data:** RNA-seq counts were normalized by median-of-ratios; GSE270406 used Welch tests with BH correction, and GSE129793 used donor-paired tests. Aplysia traces were baseline-corrected and paired by cell. Figure-derived values were digitized from rendered PDFs with explicit pixel calibration and sensitivity analysis.
- **Mouse phenotyping:** IMPC sex-specific counts, means, and SDs were converted to Hedges g and combined by inverse variance. IMPC's adjusted model result was retained as a comparator rather than replaced.


## Link 1: hypertension and CACNA1C

### Human common-variant association

I extracted CACNA1C ±1 Mb (GRCh37 chr12:1,079,952–3,802,108) from the Evangelou SBP, DBP, and PP summary statistics. The lead results were:

| Trait | Lead variant | Effect | SE | P | N |
|---|---:|---:|---:|---:|---:|
| SBP | 12:2434419, rs2239046 | +0.2082 mmHg per effect allele | 0.0322 | 9.58×10⁻¹¹ | 745,818 |
| DBP | 12:2521579, rs55935819 | +0.1271 mmHg | 0.0181 | 1.96×10⁻¹² | 756,596 |
| PP | 12:2436837, rs3819532 | −0.1337 mmHg | 0.0209 | 1.45×10⁻¹⁰ | 744,814 |

There were 30, 31, and 20 variants with P<5×10⁻⁸ in the SBP, DBP, and PP windows, respectively. Wakefield approximate-Bayes-factor credible sets contained 18, 21, and 9 variants at a prior SD of 0.4 mmHg; changing the prior SD to 0.15 or 1.0 changed the sets to 19/21/9 or 18/21/9. All three lead variants are intronic CACNA1C variants, and the credible-set ranges fall within the GRCh37 CACNA1C gene interval. This is **strong association evidence**, not by itself proof that CACNA1C is the causal gene.

A 145,505-person East Asian SBP dataset did not contain a genome-wide-significant CACNA1C-window variant. It did show directional replication: all 29 shared European SBP variants with P<5×10⁻⁸ had the same sign in East Asians, and 9 had nominal P<0.05. The rs1544502 allele associated with higher SBP in Europeans had East Asian P=0.019 with the same direction. Across 5,690 harmonized shared variants, signed Z-scores correlated at r=0.140. Because variants are in linkage disequilibrium, this correlation is descriptive rather than 5,690 independent replications. The result is **directional independent convergence**, not a genome-wide-significant East Asian locus.

For the binary disease phenotype, a 484,598-person UK Biobank hypertension GWAS had lead CACNA1C-window variant rs3819531 at P=7.6×10⁻⁸, with 23 variants at P<10⁻⁵. This is near, but above, the conventional genome-wide threshold. Of the SBP, DBP, and PP credible-set positions represented in this file, 16/18, 18/21, and 9/9 had hypertension P<0.05. The hypertension GWAS and the BP meta-analysis share UK Biobank participants, so this is not independent replication.

### Rare coding variation

The UK Biobank exome hypertension file contained 55 CACNA1C variants, all with effect-allele frequency below 1.1×10⁻⁴; 44 were protein-altering after Ensembl VEP annotation. No individual variant reached P<5×10⁻⁸. An ACAT aggregation of the 44 protein-altering P-values gave P=0.391; all 55 variants gave P=0.410. This is a **negative rare-variant screen**, but it is underpowered for ultra-rare alleles and is not a substitute for a prespecified loss-of-function burden test.

### Expression and eQTL convergence

GTEx v8 median expression placed coronary, tibial, and aortic artery at ranks 3, 5, and 6 among 54 tissues, at 26.33, 23.21, and 23.03 TPM. Colon sigmoid and uterus ranked higher, at 44.45 and 33.64 TPM. Heart atrial appendage and left ventricle ranked 9 and 11, at 11.04 and 10.65 TPM. GTEx single-nucleus data included no artery tissue, but in left ventricle the mean expression was 3.32 in cardiac myocytes, 2.51 in pericyte/SMC, and 0.72 in vascular endothelial cells. This supports abundant channel expression in vascular and cardiac tissue, but not vascular specificity.

The current GTEx releases show targeted convergence with BP:

- In GTEx v8 aorta, 12 CACNA1C associations passed the single-tissue association threshold. Nine were present in the BP GWAS, all nine had the same eQTL and BP effect direction, four were in the SBP 95% credible set, and five were in the PP credible set.
- GTEx v10 reproduced the same aortic cluster: 13 associations, 10 present in the BP GWAS, all 10 with the same direction; four were in the SBP credible set and six in the PP credible set.
- The v8 aortic variant rs1544502 had eQTL P=2.61×10⁻⁶ and NES=+0.175. The same alternate allele had SBP effect +0.1692 mmHg, P=5.91×10⁻⁸, and PP effect +0.1235 mmHg, P=6.19×10⁻⁹.
- GTEx v8 tibial eQTLs were farther from the BP credible sets. Their lead cluster had nominal DBP association around P=6×10⁻⁴, but no tibial fine-mapped variant was in a BP 95% credible set.

These are **prediction/association results**. CACNA1C was not called an artery eGene at q<0.05 in GTEx v8 or v10; the v8 eGene calls were fibroblasts and esophageal muscularis, and the v10 calls were spleen and tibial nerve. The artery association endpoint therefore cannot be treated as a strong, gene-level artery eQTL.

A full-locus colocalization using GTEx v6 aortic all-association data was negative. I harmonized 4,750–4,766 shared variants per BP trait and ran Wakefield ABF colocalization over the full CACNA1C ±1 Mb region and ±100, ±250, and ±500 kb windows around each trait lead. Under this ABF model and the stated prior ranges, the largest PP.H4 was 7.6×10⁻⁹⁰. The v6 aortic eQTL lead was at chr12:1,647,890 (P=6.75×10⁻⁵), not at the BP signal. This is evidence against a shared aortic eQTL in that release. It is not decisive for v8/v10 because the release, sample size, and eQTL architecture differ; stable full-association files for those releases were not available through the public endpoint used here.

Exploratory cis-MR-style Wald ratios were directionally consistent. The single v8 aortic instrument gave 0.969±0.273 mmHg SBP per unit normalized expression (P=0.00038), 0.309±0.122 for DBP (P=0.0116), and 0.707±0.193 for PP (P=0.00026). Two conditionally independent tibial instruments gave IVW estimates of 0.352±0.158 for SBP, 0.361±0.098 for DBP, and 0.003±0.104 for PP. These are **predictions under strong assumptions**, not causal estimates: the artery eQTLs were not gene-level eGenes, the aortic analysis has one instrument, and the full v6 colocalization was negative.

### Perturbation evidence relevant to vascular calcium signaling

A CC BY article deposited a figure from primary human internal mammary artery smooth-muscle cells. I rendered the PDF and digitized the Figure 8B/C bar heights. At 2 µM nifedipine, the AVP-induced peak F340/F380 ratio was 0.362 versus 0.557 in control, a 35.0% reduction. The response AUC was 2.67 versus 16.63, an 83.9% reduction. The figure legend reports n≥4 per condition. This is a **pharmacologic perturbation with controls in human vascular smooth-muscle cells**, but it is figure-derived rather than raw replicate data. It measures calcium signaling, not contraction or vascular resistance, and 2 µM is high enough that off-target channel effects cannot be excluded.

The same article reported a rat A7r5 high-K⁺ experiment, but I did not use its textual conclusion as evidence. The human-cell digitization is the more relevant observation.

### Mouse perturbation and target constraint

The IMPC Cacna1c record contained one allele and 574 statistical results, of which 282 were processed; six were marked significant. Homozygous animals were nonviable. No blood-pressure, systolic, or diastolic parameter was present, so this resource cannot test the BP mechanism.

The processed heterozygous ECG summaries allowed an independent reanalysis. Using sex-specific control and mutant counts, means, and SDs, I calculated Hedges g and combined sexes by inverse variance. PR interval g=−0.776 (P=0.00197, BH q=0.0111), ST segment g=−0.740 (P=0.00317, q=0.0111), and QRS g=+0.600 (P=0.0168, q=0.0392) differed from controls. Heart rate did not. This is **perturbation evidence for cardiac electrophysiology**, not vascular tone. It also highlights a cardiac liability of perturbing CACNA1C.

gnomAD v4 constraint for the MANE transcript showed loss-of-function observed/expected=0.132 (95% interval 0.094–0.186), pLI=1.0, and missense observed/expected=0.601. This supports strong evolutionary constraint and functional importance, but constraint is not disease-specific evidence.

### Evidence against a single-channel determinant

The full BP summary files contained 469, 491, and 423 operational 1-Mb clusters at P<5×10⁻⁸ for SBP, DBP, and PP; the hypertension file contained 295. These are not LD-clumped independent loci, but they demonstrate that the traits are highly polygenic. The rare-variant result was negative, the direct hypertension lead was just above genome-wide significance, and the full v6 aortic colocalization was negative. These observations prevent promoting CACNA1C from a contributor to “the determinant.”

### Disease–target judgment

**Strength: moderate.** There is strong human association, directional ancestry convergence, current-release eQTL overlap, and a human vascular smooth-muscle pharmacologic perturbation. The link is not a direct causal demonstration that Cav1.2 calcium influx determines human vascular tone or peripheral resistance. The most defensible conclusion is that Cav1.2 is a credible contributor to vascular calcium signaling and BP variation, while BP itself is too polygenic for one channel to carry the full causal claim.

## Link 2: nifedipine and Cav1.2

### Chemical identity

PubChem CID 4485 gave formula C17H18N2O6, molecular weight 346.3, and InChIKey `HYIMSNHJOBLJNT-UHFFFAOYSA-N`. The RCSB ligand C5U from PDB 6JP5 produced the same canonical SMILES and InChIKey. Thus the ligand in the structural analysis is nifedipine, independent of the entry title.

### Direct functional inhibition in rat Cav1.2

A public thesis figure reported whole-cell Ba²⁺ currents from rat Cav1.2 (accession M67515) coexpressed with rat β3 and α2δ1 in tsA-201 cells. The protocol used 100-ms steps to +10 mV at 0.033 Hz from −80 mV. I digitized the seven Cav1.2 mean points in Figure 3.2C and refit the stated Hill form. The fitted IC50 was 16.7 nM, Hill slope 0.895, and maximal block 0.914; the residual RMSE was 0.029. A ±1-pixel perturbation gave an IC50 range of 16.2–17.2 nM. That range reflects digitization precision only; biological and replicate uncertainty are larger. This is a **direct functional measurement in rat Cav1.2**, but it is figure-derived rather than raw current traces.

A separate public rat Cav1.2 figure used an 80-ms +10 mV pulse from −100 mV. Pixel calibration of its WT IC50 bar gave 0.152 µM, with a ±1-pixel range of 0.144–0.160 µM. The different auxiliary subunits, constructs, holding potentials, and digitization methods likely contribute to the roughly nine-fold potency difference. The two datasets are independent convergence for rat Cav1.2 inhibition and a warning that potency is protocol-dependent.

### Structural evidence

RCSB chemical-similarity search using the PubChem nifedipine SMILES returned one experimental structure: PDB 6JP5, a 2.9-Å rabbit Cav1.1–nifedipine cryo-EM complex. No human Cav1.2–nifedipine structure was found.

I calculated heavy-atom contacts directly from the coordinates. Nifedipine had 11 Cav1.1 residues within 4 Å and 16 within 5 Å. Global alignment of the resolved Cav1.1 and human Cav1.2 α1 chains gave 962 identical residues among 1,227 aligned non-gap positions (78.4%). All 11 nifedipine contacts within 4 Å, and all 16 within 5 Å, mapped to identical residues in human Cav1.2.

Human Cav1.2 PDB 8HMB is a 3.3-Å structure with the related dihydropyridine benidipine. Ten of the 11 mapped nifedipine-contact residues also contact benidipine within 4 Å; 14 of 16 overlap within 5 Å. Kabsch alignment of the 11 mapped pocket Cα atoms gave 0.525 Å RMSD between rabbit Cav1.1 and human Cav1.2. After alignment, the nifedipine and benidipine centroids were 1.76 Å apart.

This is **direct binding for a homolog plus strong structural prediction for human Cav1.2**. It is not direct human nifedipine binding, and no docking result was used.

### State dependence

The public trace dataset from Aplysia accessory radula closer muscle contained 1,024-sample current traces and voltage commands for control and several nifedipine concentrations. These are L-type channels, not mammalian CACNA1C, so they are mechanistic rather than target-specific evidence. I baseline-corrected each trace, paired repeated measurements by cell, and analyzed the late-step AUC. At 1 µM, the initial peak remained 89.9% of control (paired P=0.190), whereas late-step AUC fell to 0.8% (P=0.0338); end-step current was also strongly reduced (P=0.0303). A Hill fit to late AUC gave IC50=149 nM with a cell-bootstrap interval of 109–515 nM. One copied 10-µM cell-condition was detected and excluded.

This kinetic dissociation—relative preservation of the initial peak with loss of sustained current—is consistent with state-dependent block. Rat Cav1.2 inhibition at −100 and −80 mV shows that a closed-state-only mechanism is not required. However, the Aplysia traces are not Cav1.2, and no analyzed dataset applied matched holding potentials and pulse frequencies to human Cav1.2.

The structures also limit inference. The nifedipine-bound Cav1.1 pocket and Bay K8644-bound Cav1.1 pocket had 0.437 Å Cα RMSD, and ligand centroids were 0.65 Å apart after pocket alignment. Human Cav1.2 benidipine-bound and apo pocket residues had 0.488 Å RMSD. A shared pocket geometry across agonist, antagonist, and apo structures cannot by itself establish state dependence.

### Tissue selectivity

The human internal mammary artery smooth-muscle experiment shows vascular activity: 2 µM nifedipine reduced the AVP calcium peak by 35.0% and AUC by 83.9% in my digitization. A human embryonic-stem-cell cardiac organoid RNA-seq experiment (5 nifedipine, 5 DMSO, 8 h) showed 132 genes at FDR<0.05 and 32 at FDR<0.01. CACNA1C expression itself was essentially unchanged (log2 fold change 0.048, P=0.523, q=0.805), which is not surprising for a channel blocker and means that transcriptomics does not prove target engagement. The GEO metadata did not state the nifedipine concentration, so vascular and cardiac potency cannot be compared.

GTEx expression is also broad rather than artery-selective. Together, these data support activity in vascular smooth muscle and cardiac tissue. They do not establish tissue selectivity. A three-donor, 14-day iPSC-cardiomyocyte study had no FDR-significant nifedipine response in my paired analysis, underscoring that transcriptomic sensitivity depends on dose, duration, and model.

### Assay-source audit and missing direct human data

PubChem linked CID 4485 to 3,051 assay records. Exact text searches found two CACNA1C assays and 36 Cav1.2 assays; all exact human CACNA1C target-accession records were ChEMBL-sourced and were excluded. The only non-ChEMBL exact Cav1.2 record was a curated rat IUPHAR record without raw curves or a usable voltage protocol, so I did not use it to grade the link.

### Target–drug judgment

**Strength: moderate-to-strong for Cav1.2 inhibition; direct human binding is missing.** The strongest observations are direct nifedipine binding to Cav1.1, complete conservation of its contact residues in human Cav1.2, overlap with the human Cav1.2 benidipine pocket, and two rat Cav1.2 patch-clamp datasets. The claim that nifedipine directly inhibits Cav1.2 is well supported. The claim that this was directly measured as binding or current inhibition in human Cav1.2 is not established here.

## What remains uncertain and what would resolve it

For the disease–target link, the missing observation is an inducible, human vascular smooth-muscle CACNA1C loss-of-function experiment with matched controls and rescue, measuring membrane potential, calcium influx, myographic force, and vascular resistance. A current-release full-association eQTL colocalization with LD and multiple-causal-variant modeling is also needed. A well-powered rare loss-of-function burden test would address the weak coding-variant evidence.

For the target–drug link, the missing observations are a human Cav1.2–nifedipine structure or direct binding measurement, raw human Cav1.2 patch-clamp concentration-response curves at several holding potentials and stimulation frequencies, and matched vascular smooth-muscle versus cardiomyocyte responses at measured free concentrations. Those experiments would separately establish human target engagement, state dependence, and tissue selectivity.

## Reproducibility

The report is supported by [gwas_locus_summary.txt](/app/analysis/results/gwas_locus_summary.txt), [gwas_polygenicity_counts.txt](/app/analysis/results/gwas_polygenicity_counts.txt), [hypertension_polygenicity_counts.txt](/app/analysis/results/hypertension_polygenicity_counts.txt), [gtex_expression_summary.txt](/app/analysis/results/gtex_expression_summary.txt), [gtex_v8_v10_aorta_sign_concordance.txt](/app/analysis/results/gtex_v8_v10_aorta_sign_concordance.txt), [pubchem_audit_summary.txt](/app/analysis/results/pubchem_audit_summary.txt), [rat_cav12_2008_digitized_ic50.txt](/app/analysis/results/rat_cav12_2008_digitized_ic50.txt), [eas_sbp_replication.txt](/app/analysis/results/eas_sbp_replication.txt), [hypertension_common_locus.txt](/app/analysis/results/hypertension_common_locus.txt), [hypertension_exome_CACNA1C_annotated.txt](/app/analysis/results/hypertension_exome_CACNA1C_annotated.txt), [coloc_gtex_v6_aorta_windows.txt](/app/analysis/results/coloc_gtex_v6_aorta_windows.txt), [independent_eqtl_wald_ratios.tsv](/app/analysis/results/independent_eqtl_wald_ratios.tsv), [structure_ligand_contacts.txt](/app/analysis/results/structure_ligand_contacts.txt), [binding_pocket_comparisons.txt](/app/analysis/results/binding_pocket_comparisons.txt), [thesis_cav12_nifedipine_digitized_fit.txt](/app/analysis/results/thesis_cav12_nifedipine_digitized_fit.txt), [aplysia_ltype_analysis.txt](/app/analysis/results/aplysia_ltype_analysis.txt), [human_ima_smc_figure8_digitized.txt](/app/analysis/results/human_ima_smc_figure8_digitized.txt), [GSE270406_analysis.txt](/app/analysis/results/GSE270406_analysis.txt), [GSE129793_analysis.txt](/app/analysis/results/GSE129793_analysis.txt), [impc_Cacna1c_cardio_reanalysis.txt](/app/analysis/results/impc_Cacna1c_cardio_reanalysis.txt), and [gnomad_constraint_summary.txt](/app/analysis/results/gnomad_constraint_summary.txt).
