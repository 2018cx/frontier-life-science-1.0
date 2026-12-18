# IL4R in asthma and dupilumab engagement: evidence reconstructed from public data

## Bottom line

| Link in claim | My evidence grade | Conclusion |
|---|---|---|
| **Dupilumab–IL-4Rα** | **Direct structural measurement**, with independent ligand-complex convergence | Strong for the measured domain. A dupilumab Fab is directly co-crystallized with the receptor. The Fab contacts the extracellular domain and, after receptor alignment, sterically clashes with both IL-4 and IL-13. This supports receptor-interface masking, not a measured affinity or binding kinetics. |
| **Genetic IL4R regulation → asthma, through IL-4/IL-13/Th2 signaling** | **MR-like genetically instrumented association**, with convergence across exposures; **does not establish exclusive causal allocation** | Suggestive, not conclusive causal/pathway proof. Multiple cis-eQTL datasets give a consistent direction, and IL4R-associated variants survive LD clumping. However, restricted single-effect colocalization usually favors separate signals, highly correlated locus variants do not supply independent causal tests, and the same local instruments can affect neighboring genes. |
| **Full chain, end to end** | **Composable biological hypothesis; not established as an experimental chain by these data** | Genetic regulation is specifically measured, whereas the drug structure specifically measures the common receptor. Neither alone proves that the asthma genetic effect acts through the same ligand-dependent pathway that Fab occupancy suppresses. |

I did not use curated target/drug/mechanism conclusions, pathway databases, literature conclusions or small-molecule-style docking. The calculations were executed locally on raw data.

## 1. Data and processing

### Asthma associations

I fetched the full FinnGen R11 `J10_ASTHMA_EXMORE` summary-statistics file by tabixed chr16 requests (GRCh38), requiring exact finite biallelic variants. The public phenotype endpoint reports **52,144 cases and 238,922 controls**. Fields used were position, REF/ALT, beta, SE, `mlogp`, and allele frequencies. I crosschecked the reported beta/SE-derived two-sided P and the supplied `mlogp` for all nonzero printed P values in the extraction.

The chr16 association with greatest `mlogp` in the saved 2-Mb interval was **rs144651842**, 16:27,344,903 G>A: beta −0.122808, SE 0.0132594, P=2.00678×10⁻²⁰, control/case ALT frequencies 0.0780632/0.0718094. This is the observed local asthma lead, not proof that it changes IL4R or is the causal mechanism.

Code: `analysis/genetic_evidence.py`, `analysis/final_evidence_tables.py`; result: `analysis/logs/final_evidence_tables.log`.

### Expression quantitative genetics

The eQTL Catalogue release-8 raw `dataset.all.parquet` summary statistics were selected remotely on molecular trait (Ensembl gene), chromosome and position, not by a preselected significant variant. Exact chromosome/position/REF/ALT matches to the GWAS table were used so sample-allele orientations could not be confused.

| Exposure | Dataset | n |
|---|---|---:|
| INTERVAL whole blood | `QTD001000` | 4,729 |
| GTEx v10 whole blood | `QTD000356` | 800 |
| GTEx v10 lung | `QTD000271` | 601 |
| OneK1K CD4 central-memory/naive-helper T cells | `QTD000891` | 997 |

The local-gene comparison set was `IL4R`, `NSMCE1`, `KDM8`, `IL21R`, `GTF3C1`. Exposure processing saved all matched local summary statistics, not only significant pairs. IL4R (chr16 plus/minus 25 kb around 27,313,668–27,364,778) was the primary focus.

### Reference LD

For sensitivity MR, high-coverage phased 1000 Genomes chr16 genotypes were fetched through the public `CCDG` index, keeping the **633 samples with `Superpopulation == EUR`**. Exact chr16/position/REF/ALT keys were required. The script greedily keeps P<10⁻³ eQTL variants with pairwise genotype r²<0.05 in this reference. Clumping used actual phased-genotype derived dosage, not an inferred rsID mapping.

Code: `analysis/current_ld_mr.py`; output: `data/intermediate/current_ld_mr.tsv`.

## 2. Disease–target: IL4R regulation and asthma

### Positive evidence

At `rs8060025` (16:27,315,893 T>G), which is common and well-powered in INTERVAL, ALT associates with higher normalized IL4R mRNA and lower asthma log odds in every sampled exposure. At that same *same allele, same GWAS cohort*, an arithmetic Wald ratio is:

| Exposure | Expression beta ± SE; P | Asthma beta ± SE; P | Wald OR per expression unit (first-stage-delta 95% CI) |
|---|---|---|---|
| INTERVAL blood | 0.214386 ± 0.008630; 4.60608×10⁻¹²⁸ | −0.04427 ± 0.007273; 1.15207×10⁻⁹ | 0.007885 (0.005714–0.010881) |
| GTEx blood | 0.194945 ± 0.017553; 1.28970×10⁻²⁶ | same GWAS | 0.012233 (0.008865–0.016881) |
| GTEx lung | 0.085786 ± 0.023024; 2.15006×10⁻⁴ | same GWAS | 0.144019 (0.104369–0.198731) |
| OneK1K CD4 TCM | 0.136057 ± 0.035162; 1.16446×10⁻⁴ | same GWAS | 0.046265 (0.033527–0.063840) |

These are ratios of the same variant's asthma and expression effects, **not four independent asthma replicates**. Only the exposure changes in this table. Their CIs use delta-method SE from outcome error conditional on this single-SNP numerator-denominator delta approximation, not automatically a valid instrument; a ratio of GWAS to expression effects at weak expression associations would be unreliable.

Across the local window, among local variants with IL4R-eQTL P<10⁻⁴:
- INTERVAL: **165/210** have expression beta × asthma beta <0; **137** additionally asthma P<0.01.
- GTEx blood: **105/107** negative-product; **104** additionally asthma P<0.01.
- GTEx lung: **55/55** negative-product; **53** additionally asthma P<0.01.
- CD4 TCM: **42/62** negative-product; **39** additionally asthma P<0.01.

This is directional convergence, *not 414 independent observations*: LD among SNPs is extensive; blood compartments are related, while lung and CD4 T-cell exposures provide contextual rather than asthma-specific replication.

The 1000G r²<0.05 clumping sensitivity test, choosing all local IL4R-eQTL instruments at P<10⁻³ then retaining pruned IL4R-only selections, produced the following **fixed-effect IVW-like** summaries (SE uses only the GWAS component of the ratio variance):

| Exposure | n after clumping | log-OR | OR (95% CI) |
|---|---:|---:|---:|
| INTERVAL blood | 24 | −0.15098 | 0.85986 (0.82764–0.89334) |
| GTEx blood | 4 | −0.24539 | 0.78240 (0.73432–0.83364) [unrounded interval 0.734315–0.833637] |
| GTEx lung | 2 | −0.38299 | 0.68182 (0.62058–0.74910) |
| CD4 TCM | 3 | −0.16387 | 0.84885 (0.80071–0.89988) |

This model favors reduced asthma log-odds with higher IL4R normalized expression. It is a **genetic association under valid-instrument assumptions**, not an observation of treatment, not a predicted dupilumab dose/effect, and it does not imply that upregulating IL4R will treat asthma. The point estimates were selected from the same outcome region and may be winner's-curse optimistic. The exposure SEs were not propagated into these particular inverse-variance-like weights, and modest F statistics in some data mean results must not be read as exact clinical causal effects. They are a valid-direction sensitivity summary under strong assumptions, not validation of MR exclusion. More importantly, INTERVAL, CD4 and GTEx blood clumps had `conditional_delta_std` (the reported asthma-Z minus LD-predicted asthma-Z diagnostic) of **9.348, 9.199 and 9.871**; lung had **1.305**. The INTERVAL post-clump sign test has **14/24** negative Wald ratios (two-sided sign P=0.541) despite the weighted negative mean. Sign tests at GTEx blood (4/4), lung (2/2), and CD4 (3/3) were not significant. Thus these pooled point estimates are fragile to selection, heterogeneity and weak instruments; the replicated directional pattern cannot by itself validate instruments or causal exclusivity.

### Controls, falsification and contrary evidence

**1. Colocalization was checked, not invoked as proof.** A corrected five-hypothesis approximate-Bayes calculation (H0 no signal; H1/H2 one trait only; H3 distinct causal variants; H4 one shared variant) with ABF variance 0.09 and priors p1=p2=10⁻⁴, p12=10⁻⁵ was checked against numerical independent-signal/shared-signal/null toy tests and the official coloc ABF source. At IL4R plus/minus 25 kb it gave:

| Exposure | PP3 distinct | PP4 shared |
|---|---:|---:|
| INTERVAL blood | 1.000000 | 4.5656×10⁻⁸ |
| GTEx blood | 0.916347 | 0.0836530 |
| GTEx lung | 0.814353 | 0.180161 |
| CD4 TCM | 0.999669 | 2.85058×10⁻⁵ |

These restrict each trait to **one causal variant** and denominator priors are deliberately simple. Multiple IL4R eQTL and asthma signals violate this model, so PP3 here is not proof of no relationship. Conversely, the negative H4 tests mean I cannot claim the required shared-signal proof. Conditional fine-mapping is still needed. Script: `analysis/coloc_reaudit.py`; outputs: `analysis/tables/final_coloc.tsv`.

**2. The asthma lead is not automatically the functional eQTL.** The local rs144651842 asthma lead is absent from the saved IL4R exposure extracts at its exact coordinates. Absence from these summary files may reflect call/imputation choice, not necessarily biological null. This prevents treating the strongest asthma association as an independently confirmed IL4R expression changer.

**3. A missense variant must not be relabeled an expression instrument.** `rs1801275` had INTERVAL expression effect −0.002868 (SE 0.010514; P=0.785047), despite asthma beta −0.027866 (P=0.00141241). The GWAS association is compatible with function or LD elsewhere, but the measured expression association is null; an expression Wald ratio here is unstable and not reported.

**4. Pleiotropy remains.** The pruned sensitivity routine also found local effects at several neighboring genes. Therefore “the IL4R regional signal predicts asthma” is better supported than “only IL4R mediates it.” The presented ratios do not identify whether the causal effect is receptor abundance, other cis-regulated genes, developmental effects, lineage composition or another nearby mechanism. Inter-tissue eQTL sharing cannot resolve this.

**5. A failed pathway-control analysis was not promoted to evidence.** I downloaded all **21 raw CEL files** for GSE19182 and validated that they contained 1,102,500 finite nonnegative intensity records, with 10-byte interleaved mean/SD/pixel count blocks. However the archive's numeric reporter IDs are not CEL row indices (they are near 7.9–8.2 million), and I did not obtain a validated reporter-to-position map. Quantile normalization and pathway gene contrasts without that mapping would be invalid, so **no gene-level array result is used**. Raw-array availability is not an experimental positive control.

### Disease–target conclusion and what is missing

My strongest defensible assignment is **convergent cis-eQTL/asthma association with MR-like direction**, not an exclusive causal allocation and not proof of the Th2 mediation clause. The question “alter IL4R regulation and change asthma incidence causally?” requires all MR identity, exclusion and independence assumptions; public observed association plus weakly pruned instruments does not test them.

Needed to upgrade this link: variant-to-gene fine-mapping or multi-stage/multi-effect colocalization of asthma and IL4R expression using adequate LD, explicitly including lung and relevant immune cells; larger independent well-powered eQTL × asthma analyses; and ideally direct IL4R regulatory perturbation with matched controls measuring receptor abundance, IL-4/IL-13–dependent STAT6 phosphorylation and ligand-dependent transcriptional output and asthma-relevant cellular phenotypes. Randomized functional measurements or protein-level instruments would be important where observations of RNA cannot distinguish total cellular expression from pathway activity. An epistasis/rescue experiment using an IL4R perturbation and ligand-independent STAT6 activation would specifically test pathway dependence.

## 3. Target–drug: direct receptor occupancy and masking

### Raw structures and chain identification

Raw mmCIF coordinates were read directly. RCSB metadata (not a mechanism/mechanism database) identifies:

- **6WGL**, X-ray **2.82 Å**: chains A dupilumab Fab heavy, B dupilumab Fab light, C human IL-4Rα extracellular domain.
- **3BPN**, X-ray **3.02 Å**: chain A IL-4, chain B IL-4Rα.
- **3BPO**, X-ray **3.00 Å**: chain A IL-13, chain B IL-4Rα.

Only standard amino-acid heavy atoms were kept for contact and fit calculations; water, glycans and hydrogens were not used as contacts. I used the deposited model's first model, and preserved actual coordinates. Contact was defined a priori as minimum heavy-atom distance ≤4 Å to the partner chain. The full ≤5 Å per-residue distances are retained in `data/intermediate/structural_contacts.tsv`.

### Measured epitope and direct ligand comparison

| Complex | Contacting IL4R residues | Minimum partner–receptor heavy-atom distance |
|---|---:|---:|
| 6WGL dupilumab heavy A | 10 | 2.482 Å |
| 6WGL dupilumab light B | 6 | 2.426 Å |
| 3BPN IL-4 A | 15 | 2.341 Å |
| 3BPO IL-13 A | 15 | 2.667 Å |

The Fab heavy + light union is **12 unique IL4R residues**: Q38, F41, L42, L43, S44, E45, H47, D66, D67, V69, A71, D72.

The name alone has no docking assumption (no antibody docking was used): a co-crystal **directly reports a physically assembled dupilumab-Fab/IL4Rα state** at experimental resolution. The second two crystal structures report direct IL-4–IL4Rα and IL-13–IL4Rα states, respectively.

To test interface masking, each human receptor in the ligand complexes was superposed onto the antibody receptor by its **173** identical amino-acid Cα positions with identical author residue numbering. RMSD was **2.1483 Å (3BPN)** and **2.0274 Å (3BPO)**. The rigid transformation itself was algebraically checked against the fitted coordinates. The transformed ligand and antibody had minimum heavy-atom separation of **0.204 Å** for IL-4 and **0.100 Å** to the respective Fab chains. Within measured coordinates these are severe clashes, not plausible simultaneous binding states. Between the two reference contacts there were five common residue identities: **F41, D67, V69, A71, D72**; these five are one third of each ligand's 15 contact residues. The overlap does not exclude additional away-from-interface or conformational competition.

Controls on interpretation: superposition measured on different crystal forms is sensitive to hinge/domain positions and crystallization. A ~2 Å sparse-domain Cα RMSD means a qualitative steric conclusion is stronger than a finely fitted atomic geometric claim; I did not perform molecular dynamics or affinity fitting. Deposited ligand-bound receptors include construct changes (N28Q, N73Q, N151Q, L182C; MET1/PHE1 also differed at the terminus). The canonical-residue-only fit discarded these differing positions. Contact at residue 182 was recorded but not promoted as identical reference epitope overlap.

### Strong conclusion and missing observation

**Dupilumab–IL4R binding and steric masking reach direct structural measurement**, supported by three independent deposited complexes: one actual antibody–receptor complex plus two actual cytokine–receptor complexes aligned to it. This is not a docking or biochemical affinity result. Resistant receptor mutants or directed epitope-mutant receptor binding (positive/negative controls), competition ELISA/SPR/Octet kinetics, native protein KD and stoichiometry, and ligand-displacement time courses were not obtained. A direct biochemical competition assay is the missing observation needed to go from *strong steric support* to *measured ligand-competitive occupancy*.

## Reproducibility / numeric anchors

- Raw sources: URLs are embedded in `analysis/genetic_evidence.py`, `analysis/current_ld_mr.py`, `analysis/fetch_airway.py`; CIF retrieved from RCSB and analyzed in `analysis/structural_interface.py`.
- `analysis/tables/final_single_snp.tsv`, `final_direction_counts.tsv`, and `final_coloc.tsv`: final summary calculations. `analysis/logs/final_evidence_tables.log`: printed numeric trace including lead and missense check.
- `analysis/current_ld_mr.py`'s `IVW_IL4R` printed lines are the multi-instrument table; `data/intermediate/current_ld_mr.tsv` records clumped counts and heterogeneity diagnostics.
- `data/intermediate/structural_summary.json`: all contact lists, substitutions, fit counts/RMSDs and minimum clash distances; `analysis/logs/` and `analysis/final_evidence_tables.py` rerun the final summary arithmetic.
- Exploratory failed earlier colocalization and array-mapping results are excluded. `analysis/README.md` explains accepted versus discarded scripts. No quantitative pathway-signature conclusion from the CEL files entered this report.

The two strongest claims are therefore separate: **direct receptor contact/masking by dupilumab is established structurally; heritable IL4R regulation in asthma is supportive but not fully causally or pathway-specifically established.** Joining them into the detailed clinical claim still requires the functional/biochemical observations listed above.
