# SLC5A2 (SGLT2), HFrEF, and dapagliflozin

**Assessment date:** 2026-12-17. The two links are assessed separately. The disease–target link is an indirect renal hypothesis, with no causal human-genetic result in this analysis. Dapagliflozin directly engages and inhibits human SGLT2 in a solved human complex, with substantial but incomplete functional selectivity over human SGLT1. Together these facts do not establish a complete causal chain from SLC5A2 perturbation through HFrEF benefit to dapagliflozin action.

## Conclusions and evidence ceilings

| Link | What the data establish | Strength | Main missing observation |
|---|---|---|---|
| HFrEF – SLC5A2 | Adult human SLC5A2 expression is concentrated in kidney; heart expression is negligible in GTEx. This supports a renal or systemic route, not a local cardiac route. | Association/localization plus mechanistic prediction | A controlled SLC5A2 perturbation specific to HFrEF, or a well-powered human genetic effect with mediation |
| Dapagliflozin – human SGLT2 | A 2.8 Å human SGLT2 cryo-EM model contains dapagliflozin in an extracellular-open binding cavity. Functional assays independently show low-nanomolar SGLT2 inhibition and roughly 10^3-fold weaker SGLT1 inhibition in representative assays. | Direct measurement plus independent functional convergence | No SGLT1–dapagliflozin structure in the RCSB search; no equilibrium binding constant or exposure–selectivity model was measured here |

The human-genetic component of the disease–target link is **inconclusive**, rather than a demonstrated protective or harmful effect. The local common-variant HFrEF scan was null, but its null result does not exclude rare coding effects. The target–drug link is strong. The **complete SLC5A2–HFrEF–dapagliflozin chain remains incomplete** because clinical benefit of an intervention is not evidence that SLC5A2 mediates that benefit.

## Disease–target evidence

### Tissue localization

I downloaded the GTEx v8 gene-median TPM table generated from adult human bulk RNA-seq and extracted SLC5A2 and its paralog SLC5A1 across all 54 tissues (`analysis/01_expression.py`; full rankings in `analysis/out/gtex_v8_SLC5A2_median_tpm.tsv` and `...SLC5A1...`). The values below are median TPM, not fold changes inferred from a literature annotation.

| Tissue | SLC5A2 TPM | SLC5A1 TPM |
|---|---:|---:|
| Kidney – cortex | 36.0052 | not in top SGLT1 group |
| Kidney – medulla | 25.3299 | not in top SGLT1 group |
| Heart – atrial appendage | 0.0401 | 24.0102 |
| Heart – left ventricle | 0.0227 | 45.4234 |
| Liver | 0.0940 | 1.0429 |
| Small intestine – terminal ileum | 0.7403 | 97.9083 |

SLC5A2 had a median of 0.2613 TPM across the 54 tissues and a maximum/median ratio of 137.8; only four tissues exceeded 1 TPM (kidney cortex, kidney medulla, testis, and cerebellar hemisphere, the last at 1.074 TPM). This is strong localization evidence for kidney and weak support for direct adult cardiac action. It is an association, not a perturbation.

SLC5A1 shows the reciprocal pattern: 24.01 and 45.42 TPM in heart and 97.91 TPM in terminal ileum. Bulk adult expression cannot exclude expression in a rare cardiac cell state or induction during established HFrEF. Those are specific missing observations. The near-zero cardiac SLC5A2 signal makes a direct cardiomyocyte mechanism less plausible, while renal sodium/glucose transport and consequent systemic effects remain plausible. It does not identify which systemic mechanism, if any, improves HFrEF.

### Human genetics against HFrEF

I used the exact HFrEF summary-statistics file `GCST90654628` (GWAS Catalog used only to locate the file; downloaded from the EBI FTP record). Its metadata describe 23,749 cases and 456,520 controls in a cross-ancestry meta-analysis, GRCh37 coordinates, and 4,800,324 variants with MAF ≥0.01. I did not use GWAS Catalog association calls.

For kidney-cortex expression, I queried the complete nominal GTEx v10 kidney-cortex gene eQTL table directly from eQTL Catalogue dataset `QTD000261` (103 samples) and selected all 2,309 tested variants for SLC5A2. The strongest nominal eQTL p-value was 0.00934. I lifted GRCh38 coordinates to GRCh37, matched alleles (reversing the expression direction when the HF effect allele was the eQTL reference allele), and matched 971 of these variants to the HFrEF summary file (`analysis/09_harmonize_mr.py`). Among matched variants, the strongest eQTL was rs9934108 (GRCh38 chr16:31,450,703 A/G; p=0.00951) with an eQTL z-score of -2.658 and instrument F=z^2=7.07. It had no detectable HFrEF association (HF beta=-0.0065, SE=0.0117, p=0.578). **No cis variant reached p<5×10^-8 and no variant had F>10.** The relevance assumption for Mendelian randomization therefore fails. I do not interpret the resulting Wald ratio or p-value as causal evidence.

To test the gene region without conditioning on the weak eQTL, I scanned HFrEF association across SLC5A2 ±100 kb (GRCh38 chr16:31,383,122–31,590,769). Using phased genotypes from the 1000 Genomes GRCh38 panel to estimate LD, I matched 314 HFrEF variants at MAF ≥1% and applied an unweighted, LD-aware SKAT quadratic statistic to the HF z-scores. The statistic was 93.0 (null expectation 314.0); a 200,000-draw fixed-seed simulation using the genotype-LD eigenvalue spectrum gave upper-tail p=0.969. The strongest matched local variant had |z|=1.48 (min p=0.1385; Bonferroni-adjusted p=1). The common-variant scan therefore finds no HFrEF signal in or near the gene (`analysis/11_gene_skat.py`, `analysis/out/slc5a2_gene_region_skat_summary.txt`). The analysis cannot test rare coding variants because this HFrEF file's lower MAF limit is 0.01; it also uses an approximate multi-ancestry LD reference for a cross-ancestry meta-analysis. Consequently the result is no detected common effect, not proof that SLC5A2 variation is irrelevant to HFrEF.

The most informative missing genetics are an HFrEF rare-variant burden test of SLC5A2 loss-of-function/coding variants, an adequately powered eQTL or protein-QTL instrument in disease-relevant kidney cells, and colocalization or mediation at a locus that actually contains both a target perturbation and an HFrEF signal. None is present here.

Clinical efficacy of dapagliflozin in HFrEF would establish a useful intervention effect but would not, by itself, establish that SLC5A2 is the molecular mediator. The drug could act through renal physiology, other transporters, systemic metabolism, or combinations of mechanisms. I therefore did not use clinical trial claims to raise the disease–target evidence category here; target-specific attenuation, mediation, or an appropriately controlled perturbation would be required.

## Target–drug evidence

### Identity, direct complex, and binding pocket

PubChem CID 9887712 identifies dapagliflozin as C21H25ClO6, molecular weight 408.9, InChIKey `JVHXJTBJCFBINQ-ADAARDCZSA-N`. RCSB entry **8HEZ** is a 2.8 Å cryo-EM structure of human SLC5A2–MAP17 with dapagliflozin (EMDB EMD-34705). Its ligand component `LE6` has the same formula, molecular weight, and InChIKey as PubChem dapagliflozin. The wwPDB validation record reports ligand atom inclusion 0.9643 and Q-score 0.667. Thus the ligand was modeled into the deposited map, not placed by docking.

I parsed `8HEZ.cif` directly, removed hydrogens, and computed every protein-heavy-atom to ligand-heavy-atom distance (`analysis/03_structure.py`). LE6 residue 802 contacts 23 SGLT2 residues at ≤4.5 Å and 20 at ≤4.0 Å. The closest contacts are shown below; distances are coordinate distances in the deposited model and do not themselves prove bond energies.

| SGLT2 residue | Closest atom pair | Distance (Å) |
|---|---|---:|
| Gln457 | OE1–O6 | 2.64 |
| Ser287 | OG–O4 | 2.68 |
| Asn75 | ND2–O5 | 2.80 |
| His80 | NE2–O5 | 2.87 |
| Glu99 | OE2–O5 | 3.05 |
| Lys321 | NZ–O5 | 3.14 |
| Trp291 | NE1–O4 | 3.24 |
| Asp454 | OD1–C14 | 3.43 |
| Phe453 side chain | CB–C12 | 3.52 |
| Tyr526 | OH–C15 | 3.66 |

The complete contact table is `analysis/out/8HEZ_dapagliflozin_contacts_4p5A.json`. These contacts span both sugar-like polar groups and the substituted phenyl/aglycone portion; calling them a 23-residue binding-pocket shell is supported by the measured distances. Hydrogen bonding and affinity require energetic measurements beyond this distance analysis.

### Conformational state

I determined accessibility from the coordinates rather than assigning a state from the entry name. I defined the extracellular direction as opposite the vector from the SGLT2 centroid to the mean of the first and last ten Cα positions, used a 1 Å grid with the ligand removed, excluded points within 3.0 Å of a protein heavy atom, and flood-filled the ligand-adjacent free component. In 8HEZ that component reaches only the extracellular boundary. As controls, the apo inward-facing structure **7YNK** reaches only the intracellular boundary, while substrate-bound occluded **7YNJ** reaches neither (`analysis/13_cavity_connectivity.py` and `...sensitivity.py`). The extracellular-only result for 8HEZ remains unchanged over exclusion cutoffs 2.7–3.1 Å and becomes disconnected at 3.2 Å at the narrow protein neck. This supports an **outward-open (extracellular-open), ligand-bound conformation**. The dependence on probe radius is expected for a tight pocket and is reported as a limitation of the geometric test.

### Selectivity over human SGLT1

I used functional transport measurements, separated by human target accession: P31639 for SGLT2 and P13866 for SGLT1. PubChem assays AID 318036 and 318037 are head-to-head human-cell functional inhibition records. Dapagliflozin EC50 was 1.1 nM for SGLT2 and 1,390 nM for SGLT1, a computed SGLT1/SGLT2 ratio of 1,263.6. I then paired compound-level records from PubChem's assay summary only when both human accessions appeared in the same publication and activity metric. Across 22 paired assay groups with a named publication, the SGLT1/SGLT2 potency ratio ranged from 39.4 to 2,250, with median 736 and geometric mean 505 (`analysis/05_assay_selectivity.py`; `analysis/out/pubchem_head_to_head_selectivity.tsv`). Dapagliflozin is therefore active at SGLT1 in these experiments, but tens- to thousands-fold less potent than at SGLT2. This is functional selectivity, not proof of selectivity at every exposure or tissue concentration. I did not re-fit the underlying concentration–response curves; the analysis uses compound-level assay measurements.

Finally, a UniProt sequence alignment of human SLC5A2 (672 aa) and SLC5A1 (664 aa) found 59.15% identity over 661 aligned residue pairs. Of the 23 dapagliflozin-contact positions in 8HEZ, 17 are identical in SGLT1 and six are substitutions when mapped by sequence: S287T, V286L, V157A, V95I, L283M, and S460T (`analysis/06_contact_conservation.py`). These are sequence-based mappings, not an observed SGLT1–dapagliflozin interface. An RCSB text search returned 8HEZ for “dapagliflozin SGLT2” and no entry for “dapagliflozin SGLT1” or “dapagliflozin SLC5A1.” The conserved pocket can explain residual SGLT1 inhibition, but it cannot by itself quantify selectivity or establish a comparative binding pose.

## Overall judgment

The disease–target link is best described as **kidney-localized association plus an indirect mechanistic prediction**. It is biologically plausible that pharmacological SGLT2 perturbation changes renal handling and systemic HFrEF physiology, but this analysis found no valid human-genetic causal instrument and no disease-specific perturbation with controls. A direct cardiac SLC5A2 mechanism is disfavored by adult expression but is not formally excluded.

The target–drug link meets a higher standard: **direct structural measurement in human SGLT2 plus independent functional inhibition**, with approximately three orders of magnitude functional preference over SGLT1 in representative matched assays. It does not establish how much dapagliflozin's HFrEF benefit is caused by SLC5A2 inhibition, because a target-engagement measurement alone cannot identify the therapeutic mediator.

## Provenance and reproducibility

The principal input files were the GTEx v8 median TPM release, eQTL Catalogue dataset QTD000261 (generated from GTEx v10), EBI GWAS summary statistics `GCST90654628`, the RCSB coordinate and validation files for 8HEZ and state-control structures 7YNK/7YNJ, UniProt FASTA P31639/P13866, the 1000 Genomes GRCh38 chr16 reference VCF, and PubChem CID 9887712/AIDs 318036–318037. Commands and intermediate outputs are retained under `/app/analysis`; SHA-256 checksums of the main downloaded and derived files are in `/app/analysis/out/key_files.sha256`.
