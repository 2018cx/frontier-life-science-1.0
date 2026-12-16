# ERBB2 (HER2), HER2-overexpressing breast cancer, and trastuzumab

## Scope and evidence standard

I rebuilt only evidence supported by data retrieved and processed in this run. The established trastuzumab–HER2–breast-cancer triplet was not used as an input conclusion. I separate (i) disease–target evidence from (ii) physical target–drug engagement and (iii) attribution of antitumour activity to engagement.

## Data and processing

- **RCSB PDB 1N8Z (`1N8Z.pdb`)**: X-ray coordinates deposited as “extracellular domain of human HER2 complexed with Herceptin Fab.” The file specifies an engineered Herceptin Fab light chain (chain A), heavy chain (chain B), and human ERBB2 extracellular-domain chain C; reported resolution **2.52 Å**.
- **UniProt ERBB2 FASTA, P04626 (`P04626.fasta`)**: human ERBB2 canonical sequence, **1,255 residues**, header gene `ERBB2`.
- Parsing was done locally from coordinate and sequence text. I assigned element/chain/residue fields from PDB fixed-width columns, excluded hydrogens, and calculated Euclidean interatomic distances. A 5 Å spatial grid limited the contact search; the search tested all relevant neighbouring cells, with exact pairwise distances calculated within those cells.
- I reconstructed chain C from `SEQRES`, converted three-letter to one-letter residues, scanned it against the full UniProt sequence, and used the unique best alignment to map epitope numbering.

No docking or structural prediction was used.

## Link 2a: trastuzumab directly engages HER2 — strong direct structural measurement

The coordinate analysis found:

| Measurement | Result |
|---|---:|
| HER2 chain C non-hydrogen atoms | 4,491 |
| Fab chains A+B non-hydrogen atoms | 3,287 |
| Minimum interchain non-hydrogen-atom distance | **2.417 Å** |
| HER2–Fab atom pairs within 4.5 Å | **221** |
| Unique residue–residue pairs within 4.5 Å | **42** |
| HER2 contact residues | **19** |
| Light-chain (A) contact residues | **10** |
| Heavy-chain (B) contact residues | **10** |

The HER2 residues within 4.5 Å of the Fab were chain-C positions **557, 558, 560, 561, 569–573, 579, 591, 593, 596, 598, 600, and 602–605**. Both antibody chains contact the same HER2 polypeptide, as expected for an antibody variable-domain interface rather than an incidental single-chain clash.

Chain C had **607/607 residues exactly matching UniProt P04626 at offset 22**, corresponding to canonical ERBB2 residues **23–629**. Adding that offset places the crystallographic HER2 contact residues at canonical positions **579, 580, 582, 583, 591–595, 601, 613, 615, 618, 620, 622, and 624–627**. This independently confirms that the contacted construct is the human ERBB2 extracellular region and allows reproducible epitope mapping.

### Interpretation and limitations

This is **direct measurement of a physical HER2–Herceptin-Fab complex at atomic resolution**, substantially stronger than docking or affinity prediction. It supports direct engagement by the Fab, in this crystallographic construct and condition. It is not, by itself, a measurement of affinity, association kinetics, selectivity against other receptors, binding on living tumour cells, or full-length trastuzumab IgG activity. In particular, a Fab structure cannot demonstrate Fc-dependent effector functions.

No experimentally negative control (irrelevant Fab, epitope-mutant HER2, or competition condition) accompanies this coordinate comparison. The missing control measurements would be binding assays using matched irrelevant antibody and HER2 epitope variants, plus cell-surface competition with labelled trastuzumab. The structure alone therefore does not close the causal efficacy argument.

## Link 2b: antitumour activity is caused by HER2 engagement — not established here

I obtained **no raw tumour-growth, viability, pharmacodynamic, xenograft, or patient-outcome measurements** in this run. Accordingly, I cannot claim that antitumour effects are attributable to HER2 binding. Such attribution requires treatment perturbation with contemporaneous controls and engagement-specific comparisons, ideally:

1. HER2-positive cells or tumours treated with trastuzumab, vehicle, and matched irrelevant IgG;
2. HER2 loss or an epitope-disrupting HER2 mutant that abolishes binding while retaining receptor expression, compared with binding-competent rescue;
3. matched growth and pathway-output measurements;
4. where full-antibody mechanisms are tested, Fab or Fc-silent trastuzumab and Fc-competent IgG to separate receptor engagement from immune-effector contributions.

Without these, structural engagement must remain separate from therapeutic causality.

## Link 1: ERBB2 amplification/overexpression defines a growth-dependent breast-cancer subset — not tested with data in this run

I fetched no breast-tumour copy-number matrix, matched transcript/protein measurements, clinical annotations, or perturbation/dependency counts. The FASTA confirms target identity but provides no disease association. Thus this run supplies **no independent disease–target association and no evidence of growth dependence**.

A defensible reconstruction would need, at minimum:

- quantitative ERBB2 copy number alongside ERBB2 RNA and protein in breast tumours, comparing amplified/high-expression cases with non-amplified cases and controlling for overall copy-number and expression variation;
- enrichment of HER2-directed dependency among amplified models, with non-amplified models as controls;
- isogenic ERBB2 knockout or repression, rescue with signalling-competent ERBB2, and testing of whether HER2 engagement is necessary for trastuzumab response.

Even a strong amplification–expression correlation would establish only association. Dependence would require the controlled perturbation component.

## Overall judgement

| Chain component | Strength supported by this analysis |
|---|---|
| Herceptin Fab physically engages human HER2 | **Direct crystallographic measurement** |
| Trastuzumab antitumour activity is attributable specifically to that engagement | **Not established here** |
| ERBB2 amplification/overexpression marks a HER2-signalling-dependent breast-cancer subset | **Not established here** |

The strongest defensible conclusion is therefore narrow: **the deposited 1N8Z coordinates directly demonstrate a specific atomic interface between Herceptin Fab and the extracellular domain of human ERBB2, with epitope residues mapped exactly to UniProt P04626.** The public-data retrieval attempted for a GEO expression series was not completed because only uncompressed text was permitted and the candidate matrix was gzip-compressed. I did not substitute published assertions for missing raw disease or efficacy data, and I do not promote this structural result into a complete causal or clinical chain.