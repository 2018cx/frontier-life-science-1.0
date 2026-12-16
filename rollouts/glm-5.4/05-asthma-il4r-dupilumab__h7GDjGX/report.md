# IL4R in asthma and engagement by dupilumab

## Assessment

**Disease–target link: weak and not established at the requested causal, pathway-mediated level.** IL4R-region variants are associated with asthma, and two tissue-specific expression instruments give negative Wald ratios in two asthma datasets. However, the instruments are correlated, colocalization is inconsistent for lung and strongly favors distinct signals for blood, and possible regulation of a neighboring transcript remains. These data do not establish that genetic regulation of IL4R causes asthma, much less that the effect is mediated through the Th2/IL-4/IL-13 pathway.

**Target–drug link: strong direct structural evidence for binding, with structural support for competition.** The experimental complex 6WGL directly measures a dupilumab Fab–IL-4Rα interface. Its epitope is extracellular and overlaps receptor residues used in both the IL-4 and IL-13 experimental complexes. Receptor-based superposition predicts extensive Fab–cytokine steric clashes. Competition itself was not measured here and remains a structural inference.

Thus, the full causal chain is **not supported at a strong evidence level**, although the drug engages the relevant receptor by a direct structural measurement.

## Data and processing

1. **IL4R regulation.** I queried the indexed GTEx gene-expression files distributed through eQTL Catalogue: GTEx lung, QTS000015/QTD000271, n=510; and GTEx blood, QTS000015/QTD000356, n=670. Ensembl places GRCh38 IL4R at 16:27,313,462–27,365,558. Remote tabix queries extracted chr16:27,300,000–27,450,000. I retained SNPs, filtered to ENSG00000077238, and used effect allele = GTEx ALT. The lung file yielded 590 IL4R records and blood 612; there were 527 and 549 SNPs, respectively, before GWAS matching.

2. **Asthma association.** GCST90476024 was used as the denser primary GWAS (European ancestry; 36,823 cases and 398,278 controls; N=435,101). I located its summary-statistics file through GWAS Catalog metadata and downloaded only the same region through remote tabix. GWAS Catalog association conclusions were not used. The file contained 1,154 regional variants. All `standard_error` fields were missing, so I used log(odds ratio) as beta and derived its SE from the reported 95% CI: `SE = [log(CI_upper) − log(CI_lower)] / 3.92`.

3. **Replication.** FinnGen R12 endpoint `J10_ASTHMA_EXMORE` (“Asthma (more control exclusions)”; 59,100 cases, 259,839 controls) was queried variant by variant. Of 539 queried variants, 486 returned and 31 returned HTTP 404. Many returned FinnGen phenotype rows were untested and had missing beta/SE. After allele and position matching, valid coloc input comprised 259 lung-matched and 262 blood-matched variants. FinnGen is therefore treated as sparser replication, not as the primary fine-mapping dataset.

4. **LD and annotation.** Pairwise LD came from Ensembl REST using 1000 Genomes phase 3 CEU. Nearby-gene eQTL effects were examined in the same GTEx regional files and annotated with Ensembl.

5. **Structures.** I analyzed mmCIF coordinates for:

   - **6WGL**: Crystal Kappa dupilumab Fab complexed with IL-4Rα; heavy chain A, light chain B, receptor C.
   - **6WGB**: uncomplexed dupilumab Fab, used as a construct/sequence control.
   - **1IAR**: IL-4–IL-4Rα complex; IL-4 chain A, receptor B.
   - **3BPO**: IL-13–IL-4Rα–IL-13Rα1 complex; IL-13 chain A, receptor B.

   UniProt P24394 defines IL4Rα residues 26–232 as extracellular, with the transmembrane helix at 233–256. In 6WGL, mature receptor residue 1 is Met and maps to precursor residue 26, so the numbering offset is +25.

## Disease–target analysis

### Association and provisional MR

I matched variants by chromosome, position, and both alleles. Disease beta was multiplied by −1 when the GWAS effect allele was opposite to GTEx ALT. For the lead eQTL in each tissue, I calculated the outcome/exposure Wald ratio

`beta_MR = beta_asthma / beta_IL4R-expression`,

with the conventional outcome-based SE `SE_asthma / |beta_IL4R-expression|`. These are provisional ratios, not definitive causal estimates. Matching yielded 511 lung and 534 blood variants in GCST90476024.

| Instrument | Expression effect (SE), P | F | GCST90476024 Wald OR (95% CI) | FinnGen Wald OR (95% CI) |
|---|---:|---:|---:|---:|
| Lung, rs2239348 (16:27347627:A:G) | −0.17669 (0.046228), 1.4915×10⁻⁴ | 14.61 | 0.838 (0.761–0.923) | 0.780 (0.725–0.839) |
| Blood, rs6498011 (16:27320573:A:G) | +0.218465 (0.034001), 2.53342×10⁻¹⁰ | 41.28 | 0.909 (0.844–0.979) | 0.811 (0.763–0.863) |

ORs are per 1 SD higher genetically predicted IL4R expression. The lung instrument is below genome-wide significance and has F=14.61, so weak-instrument bias is a material concern. Blood has a stronger expression instrument but a weaker disease association in GCST90476024 (beta=−0.02078, SE=0.008242, P=0.009137).

![Provisional Wald ratios](mr_forest.png)

The asthma associations themselves replicate more strongly in FinnGen: at rs2239348, beta=+0.0438312 per ALT allele, SE=0.00656656, P=2.4740×10⁻¹¹; at rs6498011, beta=−0.0457269, SE=0.00686936, P=2.8016×10⁻¹¹. This establishes replicated **association**, not mediation by IL4R expression.

### Colocalization and controls

I implemented the `coloc.abf` equations directly from coloc 5.2.3 source: approximate Wakefield Bayes factors, prior SD 0.15×estimated expression SD for eQTLs and 0.20 for the case-control trait, default priors p1=p2=10⁻⁴ and p12=10⁻⁵, and the package's large-region prior adjustment. H4 means one shared causal variant; H3 means distinct causal variants; H2 means association with asthma but not expression. The model allows only one causal variant per trait.

| Tissue / GWAS | Variants | H2: asthma only | H3: distinct | H4: shared |
|---|---:|---:|---:|---:|
| Lung / GCST90476024, full region | 511 | 0.437 | 0.080 | **0.466** |
| Lung / FinnGen R12, available region | 259 | **0.746** | 0.118 | 0.137 |
| Blood / GCST90476024, full region | 534 | <0.001 | **0.963** | 0.0038 |
| Blood / FinnGen R12, available region | 262 | <0.001 | **0.998** | 0.0017 |

Window sensitivity supports the same interpretation. For lung in GCST90476024, H4 was 0.524 within ±20 kb and 0.481 within ±50 kb; in FinnGen it was 0.141 and 0.138. Blood H4 remained below 0.023 in every tested window. Lung is ambiguous in the first GWAS and unfavorable for sharing in replication; blood consistently favors distinct causal signals. Missing FinnGen variants prevent a fully dense replication, but the direction of its result is clear in the available data.

Additional controls weaken a simple MR interpretation:

- The lung and blood leads should **not** be pooled as independent instruments: rsID-level CEU LD is r²=0.460696 (D′=0.963796). This is an rsID-level comparison; rs2239348 is multiallelic, so it is not an allele-specific LD estimate for the A:G instrument.
- At the lung lead, IL4R is the smallest-P transcript, but NSMCE1-DT also has a nominal eQTL (P=0.017212). At the blood lead, NSMCE1-DT has P=0.001330 versus IL4R P=2.53342×10⁻¹⁰. IL21R is not associated at either lead (P=0.894798 and 0.550789). Thus there is some specificity for IL4R, but horizontal pleiotropy through NSMCE1-DT cannot be excluded.

No summary-statistic method used here measures mediation. In particular, these results cannot distinguish an IL4R-expression-mediated effect from linkage to a different asthma-causing variant or from regulation of another transcript.

## Target–drug structural analysis

### Directly measured complex

I parsed polymer atom coordinates and defined an interface contact as any heavy-atom pair with center-to-center distance ≤4 Å; waters and glycans were excluded. In 6WGL, 121 atom contacts connected the Fab to 12 IL-4Rα residues: **Q38, F41, L42, L43, S44, E45, H47, D66, D67, V69, A71 and D72**. Heavy-chain Fab interface residues were 30–107 and light-chain residues 31–101.

The epitope maps to IL4R precursor residues 63–97, entirely inside the annotated extracellular domain (26–232). This is direct structural evidence of binding by the Fab; it is not a docking prediction.

As a construct control, 6WGL and 6WGB had identical heavy-chain sequences over all 208 common CA-matched residues and no differences in either chain through residue 120. Light-chain differences began only at residue 203. Every measured Fab interface residue lies in the unchanged variable region. The analysis therefore does not depend on the constant-region Crystal Kappa differences, although it still measures a Fab rather than full-antibody avidity.

### Cytokine-interface overlap

Independent interface measurements in 1IAR and 3BPO gave 14 IL-4-contacting and 12 IL-13-contacting IL4Rα residues. The dupilumab epitope shares six residues with the IL-4 interface (F41, L43, D67, V69, A71, D72) and five with the IL-13 interface (F41, D67, V69, A71, D72). Respective Jaccard overlaps were 0.300 and 0.263.

![IL-4Rα interface residues](interfaces.png)

The overlap persisted across contact cutoffs. At 3.5 Å, three receptor residues were shared with each cytokine interface; at 4.5 Å, nine were shared with IL-4 and six with IL-13. At 5 Å, the counts were ten and seven.

For superposition, I matched identical IL4Rα residues by residue number and amino acid and performed a CA Kabsch fit to 6WGL. This used 176 CA atoms for 1IAR (RMSD=1.728 Å) and 173 for 3BPO (RMSD=2.027 Å). After transforming the cytokines into the drug complex's receptor frame:

- IL-4 had 519 atoms within 3 Å of a Fab atom and 353 within 2 Å; minimum distance 0.125 Å.
- IL-13 had 395 atoms within 3 Å and 279 within 2 Å; minimum distance 0.100 Å.

These impossible overlaps in the superposed experimental structures predict that the Fab cannot bind this receptor surface without sterically excluding either cytokine. This is a **structural competition prediction**, stronger than docking but not a direct competition assay. A solution competition experiment, or a structure containing drug, receptor, and cytokine, would be needed to measure competition directly.

## What is missing

To strengthen disease causality, the key missing observation is a genome-wide significant IL4R cis-eQTL in a disease-relevant cell type that colocalizes with asthma under a multiple-signal model and remains after conditioning on the asthma lead. This requires dense, allele-matched eQTL and asthma statistics, ideally in independent cohorts, followed by conditional and fine-mapping analyses.

To establish pathway mediation specifically, IL4R expression needs to be perturbed with appropriate controls in an asthma-relevant Th2 model, with IL-4/IL-13 pathway readouts and rescue by restored IL4Rα expression. Summary statistics alone cannot supply that intervention or identify the mediating pathway.

For the drug link, the missing direct measurements are solution affinity/kinetics and competition against both IL-4 and IL-13. The deposited complex already supplies strong direct evidence for extracellular IL4Rα binding; it does not supply those quantitative affinity or competition measurements.

## Reproducibility

Code and intermediate data are under `/app/analysis/`. Main scripts are `genetic_analysis.py`, `fetch_finngen_region.py`, `replication_finngen.py`, `structure_interfaces.py`, `compare_fab_constructs.py`, and `make_figures.py`. Raw outputs include the GTEx regional extracts, GCST90476024 regional statistics, FinnGen variant responses, LD JSON files, PDB mmCIF files, interface contact tables, and coloc results. The numerical values above come from the executed commands and saved outputs referenced by these files.
