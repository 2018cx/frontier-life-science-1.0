# TYK2 in psoriasis and deucravacitinib engagement

## Executive conclusion

The public data support the disease–target–drug chain, but the two links do not have the same evidentiary strength.

1. **TYK2 → psoriasis: strong human-genetic and functional convergence, short of a definitive target-specific intervention.** A psoriasis GWAS of 39,358 cases and 821,298 controls makes the TYK2 coding allele P1104A (`rs34536443`) the strongest variant in the TYK2 region. The allele is protective, and a public experimental deep-mutational-scanning dataset shows that P1104A reduces TYK2 protein abundance. Rare predicted-deleterious TYK2 variants also show a protective burden signal, although that signal is not exome-wide significant. Two randomized, quadruple-masked phase 3 trials show that the TYK2-directed drug improves psoriasis, which is causal evidence for the drug effect but not, by itself, proof that TYK2 is the only relevant target.

2. **Deucravacitinib → TYK2: strong direct structural and cellular evidence for engagement; selectivity is less securely established.** A 2.35 Å X-ray structure contains the deucravacitinib molecular scaffold in the TYK2 JH2 pseudokinase pocket in two copies in the asymmetric unit, with good electron-density fit, deep burial, reproducible pose, and repeated protein contacts. Exact deucravacitinib inhibits a JAK1/TYK2-dependent cellular pathway at approximately 60–80 nM in three replicates without a greater than 20% viability loss in any replicate through 15.29 µM. A separate recombinant TYK2 assay shows little inhibition at 10 µM while two reference inhibitors fully inhibit TYK2, supporting an allosteric rather than catalytic-site mechanism. However, I did not obtain a raw matched JAK1/JAK2/JAK3 dose-response panel. Pocket comparisons show substantial sequence divergence, but that is structural plausibility, not a binding measurement.

**Overall:** the chain is well supported. The direct TYK2 engagement link is stronger than the selectivity claim. I would describe deucravacitinib as a directly measured TYK2 JH2 ligand with strong cellular pathway evidence and plausible family selectivity, while withholding a claim of quantitatively demonstrated JAK-family selectivity from the raw data analyzed here.

## Evidence grades

| Link or sub-link | Main evidence | Grade | Reason |
|---|---|---:|---|
| TYK2 functional variation → psoriasis | Coding-variant GWAS, exome burden, TYK2 DMS, randomized drug trials | **Strong causal convergence** | Germline coding perturbation, experimental function, and human intervention agree in direction. The locus is not explained by one variant, and the drug trials are not target-specific. |
| Deucravacitinib directly engages TYK2 JH2 | Co-crystal coordinates and density fit | **Direct measurement** | Ligand is resolved in two TYK2 JH2 copies with repeated contacts and good density. The crystal ligand is the protiated isotopologue, not an explicitly modeled d3 compound. |
| Deucravacitinib perturbs TYK2-dependent biology | NCGC qHTS, patent cellular assays, recombinant TYK2 assay | **Perturbation with controls** | Replicates, viability counter-screen, pathway controls, and reference inhibitors are present. The cellular pathway also depends on JAK1, so it is not a TYK2-only assay. |
| Deucravacitinib is selective over JAK1/JAK2/JAK3 | Pocket comparison and limited regulatory context | **Prediction / incomplete functional evidence** | The pocket is divergent, but no raw matched JAK-family panel was available. A secondary FDA summary reports only a 4.75-fold biochemical preference for TYK2 JH2 over JAK1 JH2. |

## Data provenance and source controls

The analysis used raw or near-raw files from the following sources:

- GWAS Catalog summary-statistics files for `GCST90984669`, `GCST005527`, and UK Biobank exome studies `GCST90081841`, `GCST90081842`, `GCST90077855`, and `GCST90077856`. GWAS Catalog metadata were used only to locate files and sample descriptions; curated association conclusions were not used.
- Ensembl VEP and UniProt for variant consequence, transcript, sequence, and domain coordinates.
- MaveDB score files for TYK2 DMS and VAMP-DMS abundance experiments.
- RCSB PDB coordinates, structure factors, and the wwPDB validation report for `6NZP`; RCSB `4L00` and `4FVP`; AlphaFold DB v6 for JAK3.
- PubChem compound identity and SDF for CID 134821691, plus non-ChEMBL PubChem BioAssay records `AID 1645849`, `AID 1645850`, and `AID 2284501`.
- Patent `KR20150081339A` / `WO2014074661A1` for compound synthesis and its tabular cellular assay results.
- ClinicalTrials.gov result records for `NCT03624127` and `NCT03611751`.
- 1000 Genomes GRCh38 phased genotypes and the 1000 Genomes sample panel for European-ancestry reference LD.

I did **not** use Open Targets, DrugBank, DGIdb, STRING, KEGG, Reactome, ChEMBL target/activity records, BindingDB, Wikipedia, PubMed/Europe PMC, the backing medicinal-chemistry publication, its abstract, or its DOI. PubChem listed 196 ChEMBL-derived and one BindingDB-derived assays for the compound; those records were excluded. Only the NCGC and other non-ChEMBL records identified above were analyzed. Narrative text in MaveDB, the patent, the FDA review, and RCSB was not used as the conclusion; the reported conclusions come from the coordinates, score files, assay measurements, trial counts, and my calculations.

All key input files, URLs, byte counts, and SHA-256 hashes are recorded in [evidence_manifest.json](/app/analysis/results/evidence_manifest.json). The principal numerical results are consolidated in [evidence_summary.json](/app/analysis/results/evidence_summary.json).

## Link 1: functional variation in TYK2 and psoriasis

### 1.1 The strongest human-genetic signal is a TYK2 coding allele

`GCST90984669` is a European-ancestry psoriasis meta-analysis with 39,358 cases and 821,298 controls. I queried the harmonized GRCh38 file across a 200 kb window around TYK2. The regional lead was `rs34536443`, which Ensembl maps to TYK2 P1104A on the canonical 1,187-residue transcript:

- effect allele C, other allele G;
- effect-allele frequency 0.0351;
- log-odds effect −0.4118, standard error 0.0260;
- odds ratio 0.662;
- `P = 1.641 × 10^-56`.

The older `GCST005527` summary statistics also showed protection: beta −0.7363, standard error 0.0988, odds ratio 0.4789, `P = 9.01 × 10^-14`. These studies are not guaranteed to be sample-independent, so this is convergence across study designs rather than assured independent replication.

The P1104A consequence was established from sequence and coordinates, not from a target database. Ensembl VEP reports `p.Pro1104Ala` on `ENST00000525621`, with SIFT 0 and PolyPhen 0.999. Those are predictions; the experimental function test is described below.

![TYK2 psoriasis locus](../analysis/figures/tyk2_locus.png)

### 1.2 P1104A has a measured functional effect

MaveDB contains a TYK2 deep-mutational scan covering more than 23,000 single-amino-acid substitutions. The abundance experiment used a VAMP-seq design, while the signaling experiment used an ISRE reporter in TYK2-knockout HEK293T cells reconstituted with STAT2 and IRF9.

For P1104A, the abundance score was **−0.2943 ± 0.0132**. The score is the variant-minus-wild-type abundance midpoint, so negative values indicate lower abundance. Controls support the assay:

- missense-variant median abundance score: −0.076;
- stop-variant median: −0.352;
- P1104A was at the 13.5th percentile of missense variants;
- abundance and 100 U/mL IFN-α signaling scores were correlated across variants (Spearman ρ = 0.291).

The signaling effect was smaller: the two 100 U/mL IFN-α score sets gave −0.212 ± 0.148 and −0.235 ± 0.101. Thus, the clearest experimentally measured consequence of P1104A in this system is reduced protein abundance, not a large loss of signaling per expressed protein.

Position 1104 is broadly intolerant: 18 of the other 19 substitutions at that position, including the stop, had equal or more negative abundance scores than P1104A; only P1104Val was milder. P1104A is therefore functionally abnormal, but it is not uniquely the most damaging substitution at its position.

![TYK2 DMS abundance](../analysis/figures/tyk2_dms_abundance.png)

### 1.3 Rare predicted-deleterious TYK2 variation is protective, but not exome-wide significant

The UK Biobank exome burden file for self-reported psoriasis contained 184,201 tests over 18,794 genes. The TYK2 M3.1 mask, defined in the file metadata as pLOF plus missense variants predicted deleterious by five algorithms at MAF ≤1%, gave:

- odds ratio 0.623;
- 95% CI 0.495–0.786;
- `P = 6.17 × 10^-5`;
- rank 6 among genes for that mask;
- TYK2 gene-level rank 14 by minimum P;
- gene-level BH false-discovery estimate 0.0706.

This is directionally consistent with loss of TYK2 function protecting against psoriasis, but it is **not** exome-wide significant. The pLOF-only M1.1 mask was uninformative: odds ratio 0.723, 95% CI 0.280–1.867, `P = 0.503`, reflecting the small number of carriers. The ICD-10 combined phenotype gave M3.1 odds ratio 0.646, `P = 7.38 × 10^-4`.

The burden signal may overlap the common P1104A signal and cannot be treated as an independent causal estimate. P1104A had no row at its GRCh38 coordinate in the UK Biobank variant-level summary file, so direct single-variant exome replication was unavailable. That file’s regional lead was A928V, with odds ratio 0.665 and `P = 0.00115`, but the DMS abundance score for A928V was 0.020 ± 0.051. I therefore did not use A928V as a functional anchor.

### 1.4 P1104A is not the only signal in the locus

I matched 664 of the 709 GWAS variants in the 200 kb window to 1000 Genomes genotypes from 503 European-ancestry samples and performed a Gaussian summary-statistic conditional analysis. This is reference-LD inference, not individual-level COJO.

P1104A remained the strongest selected signal, with joint `P = 4.92 × 10^-57`. After conditioning on P1104A, however, `rs75231016` remained significant at `P = 6.90 × 10^-20`; after selecting that variant, `rs280519` had conditional `P = 1.43 × 10^-6`. The locus therefore contains signals not explained by P1104A under this reference-LD model. P1104A is a strong causal candidate, not a variant that explains the entire TYK2 locus.

### 1.5 Randomized human intervention agrees with the genetic direction

ClinicalTrials.gov contains aggregate results for two randomized, parallel, quadruple-masked phase 3 trials. I ignored the posted adjusted analyses and calculated unadjusted risks, risk differences, risk ratios, and Fisher tests from the posted participant counts. Non-responder imputation was used at week 16.

| Trial | Endpoint | Deucravacitinib | Placebo | Risk difference (95% CI) | Risk ratio |
|---|---|---:|---:|---:|---:|
| `NCT03624127` | PASI 75 | 194/332 (58.4%) | 21/166 (12.7%) | 45.8 points (38.5–53.1) | 4.62 |
| `NCT03624127` | sPGA 0/1 | 178/332 (53.6%) | 12/166 (7.2%) | 46.4 points (39.7–53.0) | 7.42 |
| `NCT03611751` | PASI 75 | 271/511 (53.0%) | 24/255 (9.4%) | 43.6 points (38.0–49.2) | 5.63 |
| `NCT03611751` | sPGA 0/1 | 253/511 (49.5%) | 22/255 (8.6%) | 40.9 points (35.3–46.4) | 5.74 |

These are causal estimates for the drug effect. They do not exclude off-target pharmacology, so they support—but do not by themselves prove—TYK2 as the causal target.

### 1.6 Disease–target conclusion

The evidence supports a causal effect of reduced TYK2 function on psoriasis risk:

- a common coding allele is the strongest regional GWAS signal;
- the same allele has a measured reduction in TYK2 abundance;
- rare predicted-deleterious variants show a protective burden signal;
- the locus contains additional signals not explained by P1104A;
- randomized TYK2-directed treatment improves psoriasis.

The main limitations are the non-exome-wide burden result, absence of P1104A from the UK Biobank variant-level file, the modest P1104A signaling effect in the DMS assay, possible sample overlap among genetic datasets, and absence of an individual-level fine-mapping analysis. The most direct missing experiment would be base editing of P1104A or TYK2 loss-of-function in primary human keratinocytes or skin explants, followed by IL-23/IFN signaling and rescue with wild-type TYK2.

## Link 2: deucravacitinib engagement and selectivity

### 2.1 Chemical identity and the crystal ligand

PubChem CID 134821691 identifies deucravacitinib/BMS-986165 as a trideuterated compound with 31 heavy atoms and formula `C20H22N8O3`. The ligand in `6NZP`, CCD ID `LB7`, has the same 31-heavy-atom connectivity. After removing isotope labels, RDKit gave the same canonical SMILES and the same InChIKey, `BZZKEPGENYLQSC-UHFFFAOYSA-N`, and the two graphs were mutual substructures.

The crystal ligand contains zero modeled deuterium atoms, whereas PubChem deucravacitinib contains three. The structure is therefore direct evidence for the deucravacitinib scaffold and protiated isotopologue, not an isotope-specific measurement of the exact d3 material.

### 2.2 Direct structural engagement of TYK2 JH2

`6NZP` is a 2.35 Å X-ray structure of TYK2 residues 580–869, corresponding to the JH2 pseudokinase region rather than the catalytic JH1 region. Refinement values were Rwork 0.189 and Rfree 0.238.

Two ligand copies were present:

- all 31 ligand heavy atoms had occupancy 1.0 in both copies;
- median ligand B-factors were 43.0 and 43.1 Å²;
- wwPDB ligand real-space correlation coefficients were 0.96 and 0.95;
- real-space R values were 0.07 and 0.08;
- each ligand contacted 19 protein residues within 4 Å;
- ligand solvent-accessible surface area was reduced by 89.5% in both complexes;
- after aligning 257 common Cα atoms, the two ligand poses differed by 0.621 Å RMSD.

Repeated polar contacts included K642–ligand O1 at 2.67/2.88 Å, R738–ligand N6 at 3.07/3.13 Å, and S758–ligand O1 at 3.15/3.32 Å. The two copies also reproduced contacts to Q597, E688, V690, and the same 19-residue contact set. This is direct structural evidence of a non-covalent ligand in a defined TYK2 JH2 pocket.

### 2.3 Cellular pathway perturbation with a viability control

NCGC `AID 1645849` tested 47 JAK inhibitors in human skeletal muscle cells containing an endogenous HLA-B HiBiT reporter. The assay measures a type-I-interferon → MHC-I pathway that depends on JAK1/TYK2. Exact deucravacitinib CID 134821691 was tested in three replicates over 0.00078–45.87 µM.

The submitted AC50s were 0.0658, 0.0829, and 0.0658 µM. My independent four-parameter fits gave 0.0610, 0.0795, and 0.0611 µM, with R² values of 0.989, 0.991, and 0.996. Deucravacitinib ranked first among the 43 compounds with quantified submitted AC50s.

The matched CellTiter-Glo counter-screen, `AID 1645850`, showed no replicate below −20% viability through 15.29 µM. At the highest concentration, 45.87 µM, viability values were −10.7%, −38.2%, and −25.6%. The 15.29 µM concentration is 250-fold above the median independently fitted pathway IC50. This separates pathway inhibition from gross cytotoxicity, although it does not establish TYK2 over JAK1 because the pathway requires both proteins.

![Deucravacitinib qHTS](../analysis/figures/deucravacitinib_qhts.png)

The patent’s raw table supplies a second cellular measurement. Example 52 was synthesized from the deuterated `Int8` pyridazine carboxamide, the exact 2-methoxy-3-(1-methyl-1,2,4-triazol-3-yl)aniline, and cyclopropanecarboxamide. OCR of the table page reports:

- IL-23-stimulated Kit225 reporter IC50: 0.01 µM;
- IFN-α-stimulated Kit225 reporter IC50: 0.00921 µM.

The patent describes inhibitor-free and unstimulated control wells and nonlinear dose-response fitting, but it publishes summary IC50s rather than the underlying curves. These values are therefore near-raw functional evidence, not independently refitted measurements.

### 2.4 Evidence for an allosteric rather than catalytic-site mechanism

PubChem `AID 2284501` tested exact deucravacitinib in a recombinant TYK2 functional assay from 3 nM to 10 µM. Two reference inhibitors validated the assay:

- baricitinib reached 95.7% and 110.7% inhibition at 10 µM;
- TC JL 37 reached 98.0% and 104.0%;
- deucravacitinib reached only 8.67% and 6.86%.

One deucravacitinib replicate had an extrapolated partial-curve IC50 of 3.92 µM; the other was reported as >10 µM, and no geometric-mean IC50 was assigned. The raw record does not provide enough construct detail to call this an isolated JH1 assay, but the positive controls show that the assay could detect catalytic TYK2 inhibition. Together with the JH2 co-crystal, the result supports allosteric regulation rather than potent direct inhibition of the catalytic domain in that format.

### 2.5 Structural basis for possible JAK-family selectivity

I compared the 19 TYK2 contact residues with aligned JAK1, JAK2, and JAK3 pseudokinase sequences. Thirteen TYK2 residues made side-chain contacts within 4 Å.

| Protein | Structure source | Identity at 19 contacts | Identity at 13 side-chain contacts |
|---|---|---:|---:|
| JAK1 | Experimental `4L00` | 11/19 | 7/13 |
| JAK2 | Experimental `4FVP` | 10/19 | 6/13 |
| JAK3 | AlphaFold v6 | 9/19 | 6/13 |

Examples of divergence at side-chain-contacting positions include TYK2 V603→I, V640→I/L, A671→V, T687→E/Q, Y689→F, P694→S/A in JAK2/JAK3, and R738→K in JAK1/JAK2. The JAK3 AlphaFold contact residues had pLDDT values from 84.7 to 97.3, so the comparison is not driven by obviously low-confidence side chains. Nevertheless, several polar contacts are conserved or backbone-mediated. This establishes a plausible structural basis for discrimination; it is not a binding or selectivity measurement.

### 2.6 Evidence that limits the selectivity claim

The strongest missing observation is a raw, matched panel containing full-length or pseudokinase TYK2, JAK1, JAK2, and JAK3 under the same assay conditions, with positive controls, target abundance, and complete dose-response curves. The NCGC cellular assay is potent but JAK1/TYK2-dependent. The patent assays test IL-23 and IFN-α, not matched JAK1/JAK3 or JAK2/JAK2 signaling. The pocket comparison is predictive.

As secondary context only, the FDA multi-discipline review summarizes cell-free binding IC50s of 0.2 nM for TYK2 JH2 and 0.95 nM for JAK1 JH2, a 4.75-fold preference. The raw curves and underlying study report were not available in this analysis, so this number is not counted as independent evidence. It does, however, caution against interpreting “selective” as a very large biochemical margin at every JAK pseudokinase.

### 2.7 Target–drug conclusion

Direct engagement is strongly established:

- the molecular scaffold is resolved in the TYK2 JH2 pocket;
- electron density supports both ligand copies;
- the pose and contact network repeat across crystal copies;
- exact deucravacitinib inhibits TYK2-dependent cellular pathways at nanomolar concentrations;
- a viability counter-screen separates this activity from gross cytotoxicity;
- a recombinant TYK2 assay with active reference inhibitors supports an allosteric mechanism.

Selectivity is only moderately established. The structural pocket is divergent, and the pathway data are consistent with TYK2 inhibition, but a raw matched JAK-family panel is absent. The exact d3 compound is also not resolved in the crystal. A decisive next step would be matched full-length TYK2/JAK1/JAK2/JAK3 cellular dose-response curves, or matched competitive binding and co-structures, plus a TYK2 rescue experiment showing that the cellular effect depends on TYK2.

## Overall chain assessment

The chain is supported as follows:

1. **Disease → target:** P1104A is a strong psoriasis-associated coding allele, has a measured abundance effect, and is accompanied by a protective rare-variant burden signal. This is strong convergent human-genetic and functional evidence for a causal role of TYK2.
2. **Target → drug:** deucravacitinib’s scaffold is directly resolved in TYK2 JH2, and exact deucravacitinib perturbs TYK2-dependent cellular pathways. This is strong direct-engagement evidence.
3. **Selectivity:** pocket divergence and the allosteric assay behavior support selectivity, but the raw data analyzed here do not quantify it against every JAK family member.
4. **Human intervention:** two randomized trials establish that the drug improves psoriasis, closing the therapeutic chain but not excluding off-target contributions.

The most defensible final statement is: **functional reduction of TYK2 is strongly supported as causal in psoriasis, and deucravacitinib directly engages the TYK2 pseudokinase domain; its JAK-family selectivity is plausible and partially supported, but not demonstrated at the same raw-data level as direct engagement.**

## Reproducibility map

| Analysis | Command | Principal output |
|---|---|---|
| TYK2 GWAS extraction | `python /app/analysis/scripts/tyk2_conditional.py` | [tyk2_conditional.json](/app/analysis/results/tyk2_conditional.json) |
| UK Biobank burden | `python /app/analysis/scripts/analyze_burden.py` | [tyk2_burden_summary.json](/app/analysis/results/tyk2_burden_summary.json) |
| TYK2 DMS | `python /app/analysis/scripts/analyze_tyk2_dms.py` | [tyk2_dms_analysis.json](/app/analysis/results/tyk2_dms_analysis.json) |
| Randomized trials | `python /app/analysis/scripts/analyze_trials.py` | [psoriasis_trials_analysis.json](/app/analysis/results/psoriasis_trials_analysis.json) |
| Chemical identity | `python /app/analysis/scripts/chemical_identity.py` | [chemical_identity.json](/app/analysis/results/chemical_identity.json) |
| `6NZP` contacts and burial | `python /app/analysis/scripts/analyze_6NZP.py` | [6NZP_contacts.json](/app/analysis/results/6NZP_contacts.json) |
| Structure validation summary | `python /app/analysis/scripts/structure_summary.py` | [structure_summary.json](/app/analysis/results/structure_summary.json) |
| NCGC qHTS and viability | `python /app/analysis/scripts/analyze_ncgc_jak_qhts.py` | [ncgc_jak_qhts_analysis.json](/app/analysis/results/ncgc_jak_qhts_analysis.json) |
| Recombinant TYK2 assay | `python /app/analysis/scripts/aid2284501_summary.py` | [aid2284501_reference_summary.json](/app/analysis/results/aid2284501_reference_summary.json) |
| JAK pocket comparison | `python /app/analysis/scripts/compare_jak_pockets.py` | [jak_pocket_comparison.json](/app/analysis/results/jak_pocket_comparison.json) |
| Patent table OCR | `PYTHONPATH=/app/analysis/pysite python /app/analysis/scripts/ocr_patent_page.py /app/analysis/figures/patent_KR20150081339A_page40.png /app/analysis/results/patent_page40_ocr.json` | [patent_page40_ocr.json](/app/analysis/results/patent_page40_ocr.json) |
| Consolidated evidence | `python /app/analysis/scripts/compile_evidence.py` | [evidence_summary.json](/app/analysis/results/evidence_summary.json) |

