# Rebuilding support for CGRP-pathway migraine genetics and erenumab engagement of CALCRL/RAMP1

## Scope and outcome

I treated the three-part hypothesis as fixed and attempted to reconstruct its evidence without relying on pre-curated mechanism or association conclusions. This pilot could only complete sequence retrieval, structural-record inspection, and an initial coordinate audit before the turn/tool limit. It therefore **does not establish either requested link**. In particular, I did not obtain migraine summary statistics, patient tissues, perturbational measurements, an erenumab sequence, or an erenumab–receptor complex.

The strongest result obtained is a molecular-identity control: the CALCA translation product parsed from UniProt contains the exact mature α-CGRP peptide, and the CALCRL/RAMP1 sequences correspond to receptor components visibly present in a public experimental CGRP-receptor-family structure. That is useful for identifying the correct molecules, but is not disease-genetic evidence or evidence of antibody engagement.

## Data and reproducible processing

All inputs below were downloaded as raw records and all reported calculations were executed on those records. Inputs and the executed JavaScript were retained under `/app/analysis/`.

| Input | Raw identifier | Content actually retrieved | Use in this pilot |
|---|---|---|---|
| UniProt FASTA | `rest.uniprot.org/uniprotkb/P06881.fasta` (`raw.d3`) | Human CALCA/CGRP1 precursor, `PE=1`, `SV=4` | Mature-peptide sequence reconstruction |
| UniProt FASTA | `rest.uniprot.org/uniprotkb/Q16602.fasta` (`raw.d5`) | Human CALCRL/CGRP type 1 receptor precursor | Receptor length/domain audit |
| UniProt FASTA | `rest.uniprot.org/uniprotkb/O60894.fasta` (`raw.d6`) | Human RAMP1 | Receptor-component and sequence-composition audit |
| UniProt FASTA | `rest.uniprot.org/uniprotkb/P01258.fasta` (`raw.d2`) | Human CALCA locus alternative product, calcitonin precursor | Alternative-product/control check |
| mmCIF coordinates/metadata | `files.rcsb.org/download/5V6Y.cif` (`raw.d7`) | Experimental human CLR:RAMP1 extracellular-domain complex with altered adrenomedullin | Molecule-identity and composition control |
| mmCIF coordinates/metadata | `files.rcsb.org/download/6E3Y.cif` (`raw.d9`) | Retrieved for comparison | Output was truncated before its metadata could be reported; no claim is based on it |

For every FASTA I removed the header and newline characters and computed amino-acid count, cysteine count, and N-terminal 25-residue composition. CGRP processing was reconstructed using residue numbering within the CALCA translation product: the first dibasic site after the N-terminal pro-region is `KR` at precursor residues 55–56, the following 37 residues are residues 57–93, and `GKR` occurs at residues 94–96. This is a sequence reconstruction of known precursor organization, not a biochemical processing experiment.

For the CALCRL structure, the mmCIF metadata were parsed directly from the text and its entity polymer sequence was matched, as exact contiguous substrings, against the newly retrieved UniProt sequences. Distances or binding energies were **not** calculated.

## Molecule-level checks that succeeded

The executed sequence analysis produced the following values:

| Product | Residues | Cys residues | Approximate N-terminal signal-peptide-region residues | Interpretation supported by the raw sequence |
|---|---:|---:|---:|---|
| CALCA/CGRP1 precursor | 128 | 3 | 25 | Contains the 37-residue α-CGRP sequence in its precursor |
| CALCA calcitonin alternative product | 141 | 7 | 25 | Distinct translation product from the same gene record family; presence of CALCA signal cannot by itself specify which peptide mediates it |
| CALCRL | 184 aa visible in retrieved FASTA | 4 | not applicable to the displayed fragment | GPCR-related receptor fragment; a lone receptor fragment cannot demonstrate a complete receptor complex |
| RAMP1 | 148 | 4 | 26 | Small, highly hydrophobic single-pass accessory protein; not an antibody target demonstrated by this sequence alone |

The reconstructed mature peptide is:

```text
ACDTATCVTHRLAGLLSRSGGVVKNNFVPTNVGSKAF
```

It is exactly 37 amino acids and contains the two cysteines required for its N-terminal disulfide-ring architecture. The CALCA precursor retains a C-terminal glycine after the peptide, consistent with the precursor encoding an amidated mature peptide; the FASTA itself does not assay amidation.

These checks are **molecular-identity/annotation consistency**, not target validation. The fetched CALCRL FASTA appears incomplete/truncated relative to a full class-B GPCR (it ends in the seventh-transmembrane-region sequence), so no structural inference was made from that FASTA alone.

The 5V6Y record explicitly reports `X-RAY DIFFRACTION` and describes a human **CLR:RAMP1 extracellular-domain heterodimer** with a synthetic adrenomedullin variant. Its engineered fusion polymer includes exact contiguous sequence matches to the RAMP1 and CALCRL FASTA sequences. It simultaneously contains maltose-binding protein and terminal histidine-tag sequence and an adrenomedullin peptide carrying substitutions `S45W, K46L, Q50W, Y52F`. Thus:

- it independently confirms that these sequence-defined receptor components can form a peptide-binding receptor assembly;
- it is **not native full-length CGRP-receptor pharmacology**, because the construct is truncated and fused and the ligand is altered adrenomedullin rather than native CGRP;
- it contains **no erenumab**, so it cannot demonstrate antibody binding or blockade.

## Link 1 — migraine → CALCA/CALCRL genetic evidence

**Status: untested in this run; no defensible evidence grade can be assigned.**

No migraine cases, controls, variants, allele counts, effect sizes, or summary-statistic rows were obtained. UniProt precursor sequences and PDB coordinates say nothing about disease association. Accordingly, I make no claim of a significant CALCA or CALCRL association, no claim about allele direction, and no MR or colocalization result.

A credible locus-level test still needs genome-wide or appropriately powered targeted migraine summary statistics with genomic build, variant identifiers, effect/other alleles, effect sizes, standard errors, sample counts, and ancestry. The minimum analysis would be:

1. harmonize alleles and genome build and inspect allele frequencies and strand ambiguous variants;
2. test variants in predefined CALCA and CALCRL intervals while correcting for the number of variants/tests and accounting for linkage disequilibrium;
3. distinguish a genuine locus signal from a single borderline variant, and replicate in an independent migraine cohort;
4. for causal gene attribution, obtain suitable tissue/cell eQTL data, perform colocalization with the migraine association, and use independent genetic instruments with sensitivity analyses for pleiotropy and weak-instrument bias;
5. separately address gene-product ambiguity at CALCA (CGRP versus calcitonin) rather than treating locus association as proof of a peptide mechanism.

Fine-mapping a locus would still be **association**, not proof that CGRP drives disease. Patient tissue expression or proximity genomics would likewise remain correlative unless paired with controlled perturbation. The missing causal observation is an appropriately controlled human or experimentally valid cellular/organismal perturbation linking the genetically implicated allele/gene product to a migraine-relevant phenotype.

## Link 2 — erenumab → CGRP-receptor binding and signalling blockade

**Status: untested directly; structural target plausibility only, not binding evidence.**

No erenumab variable-domain sequence or antibody-containing coordinates were obtained. Sequence conservation between the receptor record and 5V6Y does not identify an antibody epitope. Even if a computational docking model were built, docking would remain a prediction and could not establish affinity, selectivity, antagonism, or cellular signalling blockade.

Direct engagement would need at least one of:

- experimental coordinates or a high-resolution map of erenumab bound to CALCRL/RAMP1, with the antibody chains and receptor chains unambiguously identified;
- purified-component binding measurements using native receptor and full-length receptor controls, including RAMP-dependence, irrelevant-isotype antibody controls, and an independent related-antibody or ligand comparison;
- orthogonal biophysics (for example SPR/BLI) with kinetic constants and controls against receptor-related and unrelated proteins.

Pharmacological blockade is a separate requirement from binding. It would need CGRP-induced second-messenger or downstream-signalling measurements in CALCRL/RAMP1-expressing cells, concentration–response curves before and after erenumab, vehicle and isotype controls, a signalling-inactive/nonbinding antibody control, and confirmation of receptor-expression dependence. A signalling-only result without receptor-binding data would support functional antagonism but not distinguish receptor occupancy from pathway interference. Rescue with receptor re-expression or ligand-independent activation downstream of the receptor would sharpen the mechanistic interpretation.

## Evidence and limitations

| Link | Highest result actually reached here | What it does not show |
|---|---|---|
| CALCA/CALCRL–migraine | Correct precursor and receptor sequences identified | No disease association, fine mapping, MR, colocalization, or causal perturbation |
| CALCA→α-CGRP | Exact 37-aa peptide reconstructed from raw precursor | No human secretion, processing, receptor activation, or migraine causation |
| CALCRL+RAMP1 receptor assembly | Sequence identity plus an independent experimental receptor-family complex record | No erenumab engagement and no complete native CGRP pharmacology |
| Erenumab binding | None | No affinity, epitope, selectivity, or co-structure |
| Erenumab signalling blockade | None | No functional assay, controls, dose response, or rescue |

## Conclusion

The raw sequence/structure pilot validates the identity of the pathway components and cautions against conflating the CALCA precursor, its alternative peptide products, and the two-component receptor. It supplies **no quantitative disease-genetic support and no direct antibody-engagement support**. Consequently, neither link can honestly be promoted beyond untested here. The decisive missing data are harmonized migraine association statistics followed by locus-aware/replication/colocalization analyses, and independently controlled erenumab–receptor binding plus CGRP-signalling perturbation measurements (ideally supplemented by an experimental antibody–receptor structure). No conclusion about erenumab efficacy or about migraine causality should be drawn from this pilot.