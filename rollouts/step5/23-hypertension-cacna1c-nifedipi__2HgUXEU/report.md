# CACNA1C/Cav1.2, hypertension, and nifedipine: an evidence rebuild

## Scope and grading

I treat the disease–target and target–drug links separately. I use the following strength language:

- **Association:** a variant or expression pattern is statistically associated with a trait.
- **Prediction:** a model, structural transfer, or exploratory causal analysis supports a hypothesis but does not measure it directly.
- **Perturbation with controls:** a targeted intervention with appropriate negative controls and rescue changes the phenotype.
- **Causal or direct measurement:** the relevant physiology, binding event, or functional inhibition is measured directly.
- **Independent convergence:** different data types point to the same mechanism.

No drug label, review, curated target/mechanism database, PubMed/Europe PMC record, or other precomputed conclusion source was used. GWAS Catalog was used only to locate summary-statistics files. All numerical results below come from the executed raw-data analyses; key outputs are saved in `/app/analysis/`.

**Overall conclusion:** the European blood-pressure association and arterial eQTL convergence make CACNA1C a credible contributor, but they do not establish that Cav1.2 calcium influx determines vascular smooth-muscle tone or peripheral resistance. Nifedipine is directly observed in an experimental rabbit CaV1.1 structure, and the human Cav1.2 pocket is strongly conserved; however, direct nifedipine binding to human Cav1.2, functional inhibition, state dependence, and vascular-versus-cardiac selectivity were not measured here. The full chain therefore remains partly predictive.

## Data and processing

| Data | Source and accession | Local raw data | Processing |
|---|---|---|---|
| CACNA1C coordinates | Ensembl `ENSG00000151067`, GRCh37 | `data/ensembl_CACNA1C_grch37.json` | Gene interval chr12:2,079,952–2,802,108; analysis window gene ±500 kb, chr12:1,579,952–3,302,108 |
| Blood-pressure GWAS | GWAS summary statistics `GCST006624`, `GCST006630`, `GCST90018752`, `GCST90000060` | `data/gwas/` | Streamed complete files; normalized effect/other alleles, effects, SEs and p-values; extracted gene and ±500 kb regions; regional Bonferroni threshold = 0.05 / number of variants in the region |
| GTEx v8 expression | GTEx API, gene `ENSG00000151067.21` | `data/gtex_CACNA1C_expression_v8.json` | Per-donor TPM summaries: median, quartiles, donor count |
| GTEx v8 significant eQTLs | GTEx single-tissue eQTL API | `data/gtex_CACNA1C_eqtl_v8.json`, `data/gtex_eqtl_rsid_grch37.json` | Significant eQTLs lifted to GRCh37; exact position/allele matching to GWAS; allele-swapped effects sign-flipped |
| Protein sequences | UniProt `Q13936` human Cav1.2, `Q13698` human Cav1.1, `Q01668` human Cav1.3, `P07293` rabbit Cav1.1 | `data/*.fasta` | Global alignment and pocket-residue mapping |
| Structures | RCSB PDB `6JP5`, `8WE8`, `8HMB`; `8HLP`, `7UHF`, `7UHG` were downloaded but not used quantitatively | `data/*.cif`, `data/*.pdb` | mmCIF/PDB parsing, heavy-atom contacts, solvent-accessible surface area, pocket superposition, rigid pose transfer |
| Ligand definitions | RCSB CCD `C5U` nifedipine, `6UB` amlodipine, `A1AC8` benidipine | `data/chemcomp_*.json` | RDKit molecular graph, formula, weight, SMILES and maximum-common-substructure comparison |
| LD | Ensembl 1000 Genomes phase 3 LD API | `analysis/ld_key_pairs.json` | Pairwise r² and D′ for lead GWAS and arterial eQTL variants in CEU/EUR/EAS/ALL |

The principal scripts are `analysis/analyze_gwas.py`, `analysis/analyze_gtex.py`, `analysis/map_gtex_eqtl.py`, `analysis/analyze_overlaps_mr.py`, `analysis/query_ld.py`, and `analysis/analyze_structures.py`. The structural and overlap analyses were rerun successfully during report preparation; outputs are in `analysis/structure_analysis_rerun.log` and `analysis/overlap_mr_rerun.log`.

## Link 1: disease–target

### 1.1 CACNA1C-region blood-pressure association

The regional results are:

| Dataset | Variants in ±500 kb region | Lead variant in GRCh37 | Effect per effect allele | p-value | Regional Bonferroni threshold | Region-wide result |
|---|---:|---|---:|---:|---:|---|
| European SBP `GCST006624` | 4,779 | chr12:2,434,419 A/G, position-mapped to `rs2239046` | +0.2082 mmHg (SE 0.0322) | 9.577×10⁻¹¹ | 1.046×10⁻⁵ | Pass |
| European DBP `GCST006630` | 4,820 | chr12:2,521,579 A/G, position-mapped to `rs55935819` | +0.1271 mmHg (SE 0.0181) | 1.958×10⁻¹² | 1.037×10⁻⁵ | Pass |
| East Asian SBP `GCST90018752` | 7,257 | chr12:2,550,818 A/G, position-mapped to `rs2239079` | −0.0121508 mmHg (SE 0.00349459) | 0.00051 | 6.890×10⁻⁶ | Does not pass |
| Hypertension meta-analysis `GCST90000060` | 199 | chr12:2,062,427 `rs145283187` | Beta not supplied in this file | 0.0004306 | 0.000251 | Does not pass |

Trace: `analysis/EUR_SBP_summary.json`, `analysis/EUR_DBP_summary.json`, `analysis/EAS_SBP_summary.json`, `analysis/EUR_HTN_summary.json`, and the corresponding `*_region.tsv` files. The rsID mappings for the three position-identified leads were confirmed by Ensembl GRCh37 variation lookup.

The European SBP and DBP signals are strong **associations** at the CACNA1C locus. The SBP lead also appears in European DBP (p=8.326×10⁻⁷), and the DBP lead appears in European SBP (p=2.433×10⁻⁸). This is cross-trait convergence, although not an independent cohort.

The negative and cross-ancestry checks limit the claim. The European SBP lead has p=0.42 in East Asian SBP, and the European DBP lead has p=0.10. The East Asian lead has p=0.4558 in European SBP and p=0.1411 in European DBP. The hypertension file has limited variant coverage (239,843 variants total; 199 in the region; 27 in the gene body). Its regional lead is very common (effect-allele frequency 0.9997), does not pass the regional threshold, and the best gene-body variant has p=0.04494. These results do not support a robust, cross-ancestry CACNA1C-region hypertension signal in the files analyzed.

The regional Bonferroni threshold is conservative because variants are correlated. Passing it is strong evidence against a chance regional result; failing it is not proof that no signal exists.

### 1.2 Arterial expression and eQTL–GWAS convergence

GTEx v8 shows substantial CACNA1C transcript expression in arteries:

| Tissue | Median TPM | Donors |
|---|---:|---:|
| Coronary artery | 26.33 | 240 |
| Tibial artery | 23.21 | 663 |
| Aorta | 23.03 | 432 |
| Left ventricle | 10.65 | 432 |
| Atrial appendage | 11.04 | 429 |
| Brain cortex | 6.154 | 255 |
| Skeletal muscle | 0.5057 | 803 |
| Liver | 0.20265 | 226 |
| Whole blood | 0.02493 | 755 |

Trace: `analysis/gtex_CACNA1C_expression_summary.tsv`. The artery/left-ventricle median ratios are 2.16–2.47. This is compatible with an arterial role, but it is bulk-tissue expression: it does not show that the transcript is in vascular smooth-muscle cells, and it is not a measurement of nifedipine selectivity.

The GTEx significant-eQTL query returned 31 tibial-artery eQTLs, 12 aortic eQTLs, and none in coronary artery or left ventricle. The strongest tibial eQTL was `rs2283275` (p=8.35106×10⁻¹¹, NES=−0.189483); the strongest aortic eQTL was `rs1544502` (p=2.61319×10⁻⁶, NES=+0.174693). `rs2283294` was also a strong aortic eQTL (p=4.71195×10⁻⁶, NES=+0.164162).

Exact position/allele-matched eQTL–GWAS overlap gave:

| Tissue and GWAS | Matched eQTLs | Pearson r of eQTL NES vs oriented GWAS z | p for r | Sign concordance | eQTLs also GWAS p<5×10⁻⁸ | eQTLs also GWAS p<10⁻⁴ |
|---|---:|---:|---:|---:|---:|---:|
| Tibial–European SBP | 25 | 0.98237 | 2.98×10⁻¹⁸ | 100% | 0 | 0 |
| Tibial–European DBP | 25 | 0.65106 | 0.000424 | 72% | 0 | 2 |
| Aorta–European SBP | 10 | 0.19369 | 0.59185 | 90% | 6 | 10 |
| Aorta–European DBP | 10 | 0.19516 | 0.58898 | 90% | 0 | 0 |
| Tibial–East Asian SBP | 26 | 0.63925 | 0.000439 | 92.3% | 0 | 0 |
| Aorta–East Asian SBP | 12 | 0.31560 | 0.31765 | 100% | 0 | 0 |

Trace: `analysis/overlap_mr_summary.json` and `analysis/eqtl_gwas_overlap.tsv`.

This is meaningful **independent convergence**, but it is not formal colocalization. The tibial–European SBP effect pattern is highly concordant, yet none of those matched eQTLs is itself genome-wide significant in SBP. The aorta–European SBP overlap contains six genome-wide significant GWAS variants among ten matched eQTLs, but the effect-size correlation is low. The East Asian results are mixed rather than consistently significant.

LD strengthens the European SBP/aortic-eQTL connection. In 1000 Genomes CEU, SBP lead `rs2239046` and aortic eQTL `rs2283294` have r²=0.656244 and D′=0.999996; in EUR, r²=0.624909. `rs2239046` and aortic eQTL `rs3819526` have r²=0.620180 in CEU. In contrast, DBP lead `rs55935819` has lower LD with the queried aortic eQTLs: r²=0.121509 with `rs1544502`, 0.159361 with `rs3819535`, and 0.166986 with `rs3819534` in CEU. Trace: `analysis/ld_key_pairs.json`.

### 1.3 Exploratory single-SNP Mendelian-randomization prediction

I used the strongest significant artery eQTL with a common matched GWAS variant as a single instrument. eQTL SEs were approximated from NES, p-value and donor count; Wald-ratio SEs used the delta method.

| Tissue and instrument | Outcome | Wald ratio | 95% CI | p-value |
|---|---|---:|---:|---:|
| Tibial `rs2283275` | European SBP | 0.3853 | −0.0073 to 0.7778 | 0.0544 |
| Tibial `rs2283275` | European DBP | 0.3710 | 0.1275 to 0.6146 | 0.00283 |
| Aorta `rs1544502` | European SBP | 0.9686 | 0.4381 to 1.4990 | 0.000345 |
| Aorta `rs1544502` | European DBP | 0.3085 | 0.0700 to 0.5471 | 0.01124 |

Trace: `analysis/overlap_mr_summary.json`. The ratios are in mmHg per eQTL-normalized expression unit. All four point in the direction of higher arterial CACNA1C expression associating with higher blood pressure.

These are **exploratory predictions, not causal estimates**. The eQTL SEs are approximate, each analysis has only one instrument, the p-values are unadjusted, horizontal pleiotropy cannot be tested, and LD can make an eQTL instrument tag a broader regulatory or causal variant. No credible-set or formal colocalization analysis was performed.

### 1.4 Disease–target evidence for, against, and strength

**Evidence for**

- Strong European SBP and DBP association at the CACNA1C locus after conservative regional correction.
- Substantial CACNA1C expression in multiple arterial tissues.
- Arterial eQTL–GWAS effect concordance and high LD for the European SBP/aortic signal.
- Exploratory MR ratios are positive for arterial CACNA1C expression and both SBP and DBP.

**Evidence against or limitations**

- The East Asian SBP and hypertension meta-analysis files do not yield a robust region-wide CACNA1C signal.
- GTEx artery eQTLs are bulk-tissue measurements; the causal cell type could be smooth muscle, endothelium, fibroblasts, or another arterial population.
- Effect concordance and LD are not fine-mapping or colocalization.
- Single-SNP MR is vulnerable to pleiotropy and uses approximated eQTL SEs.
- No vascular-smooth-muscle-specific knockdown, knockout, CRISPR interference, rescue, calcium-imaging, tone, pressure–diameter, or systemic-blood-pressure experiment was performed here.

**Strength:** moderate-to-strong **association** plus moderate **independent convergence**; **prediction** from exploratory MR; **causal/direct measurement absent** for the claim that Cav1.2 calcium influx determines vascular smooth-muscle tone and peripheral resistance.

Blood pressure is highly polygenic, and the observed per-allele effects are small. That does not logically exclude a causal role for Cav1.2: one channel can be a druggable node in a polygenic physiology. It does mean that the current data support CACNA1C as a plausible contributor, not as the established determinant of vascular tone or peripheral resistance.

## Link 2: target–drug

### 2.1 Nifedipine identity and direct structural observation

The RCSB CCD record `C5U` identifies the ligand as dimethyl 2,6-dimethyl-4-(2-nitrophenyl)-1,4-dihydropyridine-3,5-dicarboxylate, formula C17H18N2O6, with 25 heavy atoms. RDKit gives molecular weight 346.339 and SMILES `COC(=O)C1=C(C)NC(C)=C(C(=O)OC)C1c1ccccc1[N+](=O)[O-]`; the CCD weight is 346.335. The analyzed 3D ligand is saved as `analysis/nifedipine_C5U_3D.sdf`.

The executed RCSB nifedipine-synonym query returned one entry: `6JP5`, a 2.9 Å cryo-EM rabbit CaV1.1–nifedipine complex. In that experimental structure:

- Nifedipine has 99 heavy-atom contacts to protein atoms within 4.5 Å, involving 15 residues; 42 residues lie within 8 Å.
- Ligand SASA is 34.716 Å² in the complex versus 489.439 Å² isolated, corresponding to 454.723 Å² buried, or 92.9%.
- All ligand B-factors are 20.0. Because they are uniform, they are not an independent measure of pose confidence.

Trace: `analysis/structure_summary.json`, `analysis/nifedipine_contacts_6JP5.tsv`, and `analysis/structure_analysis_rerun.log`.

The 15 contact residues in rabbit CaV1.1 are V932, T935, T936, Q939, L1007, F1008, S1011, T1012, Y1048, I1052, M1057, F1060, Y1365, M1366 and A1369. This is **direct measurement of nifedipine's bound pose in rabbit CaV1.1**, not a docking prediction.

### 2.2 Prediction of human Cav1.2 engagement

Global rabbit CaV1.1–human Cav1.2 sequence identity is 55.0%, but the nifedipine contact pocket is much more conserved: all 15 contact residues map to identical human Cav1.2 residues at V1053, T1056, T1057, Q1060, L1128, F1129, S1132, T1133, Y1169, I1173, M1178, F1181, Y1508, M1509 and A1512. Human Cav1.1 is 15/15 identical; human Cav1.3 has 13 mapped identical residues and two unmapped positions. Trace: `analysis/nifedipine_pocket_conservation.tsv`.

Human Cav1.2 structures with other dihydropyridines provide an independent pocket comparison:

| Human Cav1.2 structure | Ligand | Contact residues | Overlap with 15-residue nifedipine pocket | Pocket RMSD after 40-residue superposition | Ligand centroid separation from transferred nifedipine | Transferred nifedipine contacts <4.5 Å | Transferred nifedipine clashes <2.5 Å |
|---|---|---:|---:|---:|---:|---:|---:|
| `8WE8`, 2.9 Å | Amlodipine `6UB` | 17 | 14/15 | 0.395 Å | 0.999 Å | 23 | 1 |
| `8HMB`, 3.3 Å | Benidipine `A1AC8` | 17 | 13/15 | 0.500 Å | 1.757 Å | 23 | 2 |

Trace: `analysis/structure_summary.json`, `analysis/8WE8_6UB_contacts.tsv`, and `analysis/8HMB_A1AC8_contacts.tsv`.

For amlodipine, the 22-atom dihydropyridine maximum-common-substructure RMSD after protein alignment is 0.879 Å. For benidipine, the 21-atom value is 4.187 Å. These comparisons support a conserved dihydropyridine pocket in human Cav1.2, with amlodipine particularly close to the transferred nifedipine pose.

The rigid pose transfer is not a validated binding model: it produces one atom clash below 2.5 Å in the amlodipine pocket and two in the benidipine pocket, with minimum transferred atom distances of 2.307 Å and 1.880 Å, respectively. Local side-chain and ligand relaxation, redocking, or molecular dynamics would be required before interpreting the transferred pose as a plausible bound conformation. Even a relaxed pose would remain a structural prediction, not a binding-affinity or functional-inhibition measurement.

### 2.3 State dependence and tissue selectivity

Static structures cannot establish state dependence. The analysis contains no nifedipine concentration–response, holding-potential series, stimulation-frequency series, tonic/phasic block measurement, activation/inactivation shift, or kinetic analysis. Therefore no voltage-dependent or use-dependent claim is made.

The data also do not establish tissue selectivity. Pocket conservation across the L-type isoforms examined suggests a shared binding site, not vascular-versus-cardiac selectivity. Bulk GTEx expression differences are not functional selectivity. A meaningful selectivity experiment must compare CaV1.1/CaV1.2/CaV1.3 and vascular smooth-muscle versus cardiac myocytes while controlling channel expression and membrane potential, because channel state and availability can differ between tissues.

### 2.4 Target–drug evidence for, against, and strength

**Evidence for**

- Direct experimental nifedipine pose and extensive protein contacts in rabbit CaV1.1 (`6JP5`).
- Complete identity of the 15 nifedipine contact residues in human Cav1.2.
- Human Cav1.2 dihydropyridine structures with overlapping pockets and near-overlay of amlodipine with transferred nifedipine.

**Evidence against or limitations**

- No experimental nifedipine–human Cav1.2 structure was returned by the executed RCSB query.
- No direct human Cav1.2 binding assay, affinity measurement, or patch-clamp inhibition measurement was performed.
- Rigid pose transfer has steric clashes and is not a validated bound pose.
- No state-dependence or tissue-selectivity experiment was performed.

**Strength:** **direct measurement** for nifedipine's rabbit CaV1.1 pose; strong **prediction** for human Cav1.2 pocket engagement; **direct human Cav1.2 binding and functional inhibition not established**; **state dependence and tissue selectivity unmeasured**.

## What remains missing

| Claim | Current evidence strength | Missing observation | What would close the gap |
|---|---|---|---|
| Cav1.2 calcium influx determines vascular smooth-muscle tone and peripheral resistance | Association plus convergence; exploratory MR prediction | VSM-specific causal perturbation linked to physiology | Inducible CACNA1C knockdown/knockout/CRISPRi in primary human VSM or engineered vessels, with non-targeting controls and siRNA-resistant rescue; measure Ca²⁺ transients, myogenic tone, pressure–diameter responses, and systemic BP |
| Arterial CACNA1C eQTL is the causal BP-regulatory mechanism | Prediction | Cell-type-resolved eQTL and formal colocalization/fine-mapping | VSM/endothelium/fibroblast-resolved arterial eQTLs; regional LD, credible sets, colocalization, and cross-ancestry replication |
| Nifedipine directly inhibits human Cav1.2 | Strong structural prediction; direct rabbit CaV1.1 structure | Human Cav1.2 binding and functional inhibition | Purified/reconstituted human Cav1.2 patch clamp with nifedipine concentration–response, plus an orthogonal binding assay and binding-site mutant rescue |
| Nifedipine engagement is state dependent | Absent | Voltage- and use-dependence | Multiple holding potentials and stimulation frequencies; tonic/phasic block, activation/inactivation shifts, and onset/offset kinetics |
| Nifedipine is vascular-selective relative to cardiac effects | Absent | Head-to-head functional selectivity | CaV1.1/CaV1.2/CaV1.3 and VSM/cardiac-myocyte comparisons at controlled expression and membrane potential |

## Reproducibility and bottom line

Key outputs are `analysis/EUR_SBP_summary.json`, `analysis/EUR_DBP_summary.json`, `analysis/EAS_SBP_summary.json`, `analysis/EUR_HTN_summary.json`, `analysis/gtex_CACNA1C_expression_summary.tsv`, `analysis/gtex_eqtl_mapped_grch37.tsv`, `analysis/overlap_mr_summary.json`, `analysis/ld_key_pairs.json`, `analysis/structure_summary.json`, and the contact/conservation TSV files listed above.

The evidence supports the following restrained chain:

**CACNA1C-region variation ↔ blood pressure** is a robust European association with arterial regulatory convergence, but not a demonstrated VSM causal mechanism. **Nifedipine ↔ the Cav1 channel** is directly observed in rabbit CaV1.1 and strongly predicted for the human Cav1.2 pocket, but not directly measured as human Cav1.2 binding or inhibition. **Cav1.2 inhibition → reduced VSM tone → reduced peripheral resistance → lower BP** remains the unmeasured functional bridge in this analysis.
