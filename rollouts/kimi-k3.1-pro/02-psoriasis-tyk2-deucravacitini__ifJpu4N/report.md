# TYK2 in psoriasis and deucravacitinib engagement

## Bottom line

| Link | Evidence grade reached here | Conclusion |
|---|---|---|
| Functional TYK2 variation -> psoriasis | **Strong coding-variant association + small human perturbation experiment with controls** | TYK2 P1104A has the same direction of protection across three FinnGen disease endpoints and lower IL-23-induced SOCS3/PIM1 responses in two homozygous donors. This is strong mechanistic support, but **not a causal chain established solely by these data**. |
| Deucravacitinib -> TYK2 | **Direct, purified-domain binding measurement; separate matched cellular-pathway perturbation evidence** | The records directly measure ligand displacement from the TYK2 JH2 pseudokinase domain, with domain and JAK1 counterassays and downstream inhibition. Direct evidence supports domain-selective target engagement. |
| Exact deucravacitinib crystal structure | **Not validated** | The deposited ligand at 6NZP is chemically the non-deuterated analogue, not the exact isotopologue at PubChem CID 134821691. That structure supports a **parent-compound binding mode**, not proof of a deucravacitinib cocrystal. |

I rebuild support from public numerical records and downloaded coordinates. I do not treat curated target/association calls as evidence; each quantitative result below is generated in the trajectory.

## Data, retrieval and methods

- **FinnGen R12**, `data/raw/finngen/finngen_R12_L12_PSORIASIS.gz` (`analysis/scripts/download_finn_region.py`): per-variant log-odds models. The manifest gave 12,760 psoriasis cases / 482,181 controls; psoriasis vulgaris used 7,912 / 482,181, and psoriatic arthropathies 4,290 / 315,115. `pysam.TabixFile.fetch` extracted GRCh38 TYK2 and its ±500 kb region after validating a contiguous range. That contiguous check matters: a zero-width query can return no rows.
- **Ensembl VEP / variation**, cached under `data/raw/gwas/`: GRCh38 rs34536443 = chr19:10352442 G/C; VEP returns TYK2 P1104A, Pro-to-Ala, not a loss-of-function assertion by itself. gnomADe European-Finnish frequency of C was 0.02999, consistent with the FinnGen effect-allele frequency 0.03038.
- **GEO GSE216458**: `IL23R_rawcount_matrix.csv.gz` is 19,067 genes x 75 libraries; the normalized archive is described as DESeq output. I decoded full sample names into donors and treatments, verified 9 healthy people, 2 homozygous P1104A people, 1 complete TYK2 deficiency, 2 IL23R R381Q donors and 1 IL12RB1-negative donor. Each donor has unstimulated, IL-23, IL-1beta + IL-23, IL-12, and IL-1beta arms. I computed **within-donor, log-scale differences** (`analysis/scripts/carrier_controls.py`) and did not treat all samples as independent. Model fits attempted in one version of PyDESeq2/statsmodels failed, so no DE significance results from these failed fits are used. Counts remain raw and inspected; the normalized matrix was processed in the archive and scaling assumptions cannot be independently reconstructed here.
- **PubChem CID 134821691 records**, `data/raw/pubchem/assaysummary.json`, retrieved via PubChem REST, and public ligand structures from RCSB (`6NZP.cif` / `.pdb`): I inspect the submitted activity records and coordinates without using activity-query claims as conclusions. Numerical values below are from compound-specific records; most are deposited source-study results, rather than new experiments. Records AID 1579114-17 form a matched domain counterpanel. AID 2011264 is an independent archive report.
- **Coordinates**: Heavy-atom distances calculated from mmCIF atom coordinates in `analysis/scripts/structure_analysis.py`; this is geometry, not a docking score or an experimental structure-validation. The CCD chemical definition and deposited coordinate atom inventory distinguish the non-deuterated parent from the isotope-labelled query.

Script provenance and processed numbers are under `analysis/`. Raw checks included `scripts/final_numeric_summary.py`, `analysis/logs/final_numeric_summary.log`. SHA-256 check ran on source data, not only archive pages.

## Disease-target: what the records show

### Protective missense signal

The primary phenotype, GRCh38 G/C at 19:10352442 (rs34536443; TYK2 P1104A), had beta = -0.303259, SE = 0.0406229, z = -7.47, **P = 8.31572 x 10^-14**, allele frequency 0.0303775 in controls versus 0.0227622 in cases (log-additive model). My OR / approximate SE-normal 95% CI calculation is **OR 0.7384 (0.6819–0.7996)**. Independently extracting the same allele gave:

| FinnGen endpoint | beta | reported P | OR (95% CI) |
|---|---:|---:|---:|
| psoriasis | -0.303259 | 8.32e-14 | 0.738 (0.682–0.800) |
| psoriasis vulgaris | -0.384316 | 2.53e-13 | 0.681 (0.614–0.755) |
| psoriatic arthropathies | -0.466039 | 1.67e-10 | 0.627 (0.544–0.724) |

These are **one cohort with partially overlapping controls and nested endpoints**, not three independent replications. A point-only tabix range gave no hit because of indexing; the reported results used an explicitly bracketed range containing the position.

The variant is the leading coding allele in the inspected region, but common correlated alleles are also significant. In this ±500 kb region, rs2304256 (V362F) had beta = -0.101583, P = 8.64e-12; another missense allele, rs35018800 (A928V), beta = -0.168095, P = 0.028; P1104A had strongest lead evidence but that alone does not disprove an LD partner or multiple effects. The regional summary contained 2,117 variants with twelve P<5e-8 that localized to TYK2, PDE4A, ICAM1 and RAVER1 (nearest_gene annotation). All nine common genome-significant markers in TYK2 happen to fall into this same locus. Colocalization and fine-mapping independent of LD are therefore still missing; a functional missense variant is a candidate, not an automatic causal proof.

Absence of a rare variant from this panel was not treated as evidence against association; only observed variants were analyzed. The GRCh38 mapping, alleles and effect allele were explicitly checked before interpreting the FinnGen beta sign.

### Functional response of cells of the same missense genotype

The GSE216458 positive control is an IL-23 response in healthy donors. SOCS3 mean within-donor log response was 0.9865 (SD 0.5299); one-sample t = 5.585, P = 0.000519 (9 donors). Homozygous P1104A cells showed **0.4148 and 0.5300 log2 units** in the two carriers vs mean healthy 0.9865 (carrier mean difference = **-0.514 log2**, a roughly 30% attenuation on the original fold scale). PIM1 mean healthy response 1.0217 versus 0.3834 and 0.5181 in carriers (mean difference -0.571). STAT3 was smaller at 0.1828 healthy versus 0.1365 and 0.1406 carriers. A complete TYK2-deficient donor had SOCS3 response 0.1543, below all nine healthy values: this is the within-experiment pathway-loss control, not another independent n.

IL-12 and IL-1beta responses were also present as controls; the carrier-vs-healthy SOCS3 difference was smaller for IL-12 (carrier mean 1.481 vs healthy 1.863; delta = -0.382) than IL-23 (delta = -0.514), consistent with partial rather than null TYK2 function. These are two independent people, with one library per person and treatment; **genotype inference, multiple-testing correction and generalization across carriers cannot be robustly estimated from two donors**. Cross-sectional donor differences not explained by stimulation are not removed by a within-person change. My result supports impaired response of this genotype after controlled cytokine exposure, but does not directly measure protein concentration, kinase activity or skin-lesion causation.

### Disease-link evidence against and limits

This genotype is **not a full knockout**; the function measured is subtle relative to total TYK2 deficiency. Association could reflect correlated variation or other linked biology; skin was not directly perturbed here. The archive describes the missense effect on IL-12/IL-23 response, but response pathway alone does not prove psoriasis disease mediation.

To complete the causal case, I would need genotyped individuals across independent psoriasis case-control cohorts with individual-level conditional analyses or LD-aware multi-SNP fine-mapping; replicating more P1104A homozygotes in donor-matched T cells (with phospho-STAT3/protein activity and ideally in lesional skin or keratinocyte/T-cell co-cultures) would tie biochemical to disease-specific effect. Rescue of WT versus mutant in genetically matched cells is the allele-level control missing in current public data. MR with a single coding allele would not independently solve LD. Fine-mapped psoriasis GWAS plus TYK2 expression/phosphorylation or relevant cell-response colocalization would strengthen the chain further.

## Target-drug: direct measurements and selectivity

### Purified-domain direct binding

`CID 134821691` had an N-trideuteriomethyl group and a distinct isotopic SMILES. Direct PubChem AID values:

| AID / readout | Reported summary value, micromolar | Where this evidence applies |
|---|---:|---|
| 1579115: probe displacement on human TYK2 JH2 575–869 HTRF | IC50 0.0002 | Direct, recombinant-domain competitive displacement (compound depends on probe, not full-length binding affinity per se). |
| 1579116: JH2 Morrison titration | Ki 0.00002 | Direct inhibition estimate in the domain-restricted idealized binding assay. |
| 2011264: TYK2 JH2 binding affinity | Kd 0.000008 | Independent archive record and assay measurement; confidence here is a reported raw binding measurement, not an identical orthogonal raw-curve analysis. |
| 1579114: TYK2 JH1 competitive probe assay | IC50 10 | **JH2 0.0002 is 50,000-fold lower than JH1 10** under those separate HTRF conditions. |
| 1579117: JAK1 JH2 displacement | IC50 0.001 | Fivefold weaker than TYK2 JH2 comparator. |

JH2-vs-JH1 ratios need not be interpreted as Ki ratios: IC50 depends on tracer and assay conditions. In this JH2 probe-displacement comparison, JAK1 versus TYK2 shows only about **5-fold**, so "selective" must be appropriately qualified rather than treating every related protein as nonbinding. The broad kinome-wide panel was not evaluated here; selectivity against other kinases and against JAK2/JAK3 at all concentrations remains partly unmeasured in the public raw records I analyzed.

### Functional perturbation in cells

Mean IC50s reported for IFN-alpha-induced T-cell STAT5 signal and IL-23-induced STAT3 signal were 0.002 and 0.009 uM respectively (AIDs 1579030 and 1579031) in human PBMC assays (both with preincubation). Counter assays covered JAK2-dependent TF1/EPO STAT5 (IC50 10 uM, AID 1579032), JAK1/JAK3 IL-2 STAT5 (0.592 uM, AID 1579033), JAK1 IL-6 STAT5 (0.615 uM, AID 1579034), and JAK2-dependent TPO-induced STAT5 in platelets (10 uM, AID 1579036). These are biological readouts of pathway-suppression, not quotations or *correlation* from drug target annotations. They add direct measurements but are not target-selectivity *proof* in intact cells without a matched TYK2-knockout plus drug control.

These are archived source-study experiments; I recomputed ratios and contrasted domains/substrates. They are **perturbation with counter-pathway controls + direct measurement** and independent convergence with reported affinity—not equivalent to full causality inside native tissue or kinome-wide absence of any off-target.

### Structural evidence, including a negative finding

TYK2 JH2 residues 575–869 had an experimentally resolved 2.35 A ligand-bound entry `6NZP`. Starting from raw coordinates and the compound atom inventory, there are two LB7 copies with C20, H22, N8, O3 each. Deucravacitinib has PubChem IUPAC `N-(trideuteriomethyl)` and isotope SMILES `[2H]C([2H])([2H])...`. In LB7, the N-methyl carbon is bonded to three ordinary H atoms whose element field at PDB lines 4074–4076 is `H`, not `D`; its deposited formula is C20H22N8O3. The N-methyl C6 atom has `CONECT 4048 4046 4074 4075 4076`; the `LB7.json` CCD record gives formula C20H22N8O3 and InChI key `BZZKEPGENYLQSC-UHFFFAOYSA-N`, identifying the undeuterated parent.

The RCSB graph search on the PubChem SMILES can still return `6NZP_2`: it ignores the isotope-bearing hydrogen representation. The isotope-sensitive RCSB search returned no result in the executed queries; this is not proof that no exact-isotopologue structure exists anywhere. I therefore use the structure as close analogue geometry, not an exact-isotopologue observation.

| Ligand-register contact (chain A heavy atoms) | Measured distance in 6NZP |
|---|---:|
| methylated-triazole N2 to Val690 backbone N | 2.93 A |
| pyridazine N3 to Val690 carbonyl O | 2.94 A |
| ligand amide carbonyl O1 to Lys642 NZ | 2.88 A |

Coordinates are processed using Biopython mmCIF residue semantics from `6NZP.cif` (`analysis/scripts/structure_analysis.py`). Bound structure readout is 2.35 A. Hydrogen coordinates in the family PDB are model-making coordinates with occupancy 0.00, so I do not use them as direct hydrogen-bond observations. These are heavy-atom distances in the deposited parent analogue model. The measured contacts place the parent in the JH2 ligand-binding cavity, distinct from the catalytic JH1 ATP site, consistent with the domain assays.

The missing direct structural observation is an independently chemically authenticated TYK2 JH2:deucravacitinib complex. Difference-map/occupancy validation of ligand placement would also be needed; isotope assignment requires isotope-sensitive chemistry because ordinary X-ray coordinates cannot distinguish N-CH3 from N-CD3. A cognate comparative apo or allosteric perturbation structure and enzyme kinetics would link JH2 occupancy to catalytic inhibition more rigorously. No docking was used for any binding conclusion.

## Overall assessment

The **direct measurements and computational checks do not establish every link equally**. Target-drug is strongest at **direct JH2-domain measurement plus functionally graded pathway and counterdomain controls**; preferred quality allows the claim "deucravacitinib is measured as a selective TYK2-JH2 ligand" at the assay level, not "all relevant kinases are excluded" or exact structural binding of the deuterated species.

Disease-target is **best classified as strong multi-level convergent observational and perturbational functional-variation evidence**, with a robust FinnGen coding-allele association and a two-person controlled perturbation functional confirmation. The causal chain remains incomplete: this analysis has no independent psoriasis fine-mapping/colocalization corpus and no allele-matched rescue in disease-relevant skin cells. Neither the genetic association nor the pharmacological response predicts clinical psoriasis risk or treatment response in untreated individuals. The evidence should not be upgraded to a definitive causal proof or a broad target class universal selectivity result beyond those measurements.

