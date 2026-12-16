# TYK2 in TDP-43-pathology-positive Alzheimer’s disease and deucravacitinib engagement

**Evidence-grade notice.** This proposition rests on a preprint and therefore has a lower evidence grade than the classical genetic tasks. I did not use the backing publication, its abstract or DOI, or the prohibited annotation, pathway, binding, and target databases to obtain the conclusion. The analyses below use public raw measurements, deposited coordinates, chemical identity records, and code executed for this report.

## Conclusions

| Link | Strength reached here | Conclusion |
|---|---|---|
| TDP-43-positive AD brain → type-I-interferon/TYK2 activation | **Auxiliary perturbation with controls in mouse microglia; the required human AD association is not established** | The available raw data support an interferon response to a TDP-43 perturbation, but do not establish pathway activation specifically in TDP-43-pathology-positive human AD brain. |
| Deucravacitinib → direct TYK2 engagement | **Strong direct structural measurement for the same non-deuterated scaffold; exact isotopic drug not directly resolved** | PDB 6NZP and its deposited experimental map directly demonstrate the compound’s TYK2 pseudokinase-domain binding pose. The deposited ligand has deucravacitinib connectivity but an N-methyl rather than N-trideuteriomethyl group. |
| TYK2 selectivity over JAK1/2/3 | **Prediction with independent structural convergence; not a functional selectivity measurement** | Rigid pose-transfer tests consistently favor TYK2 over JAK1/2/3, but they are not affinities. Replicate-level biochemical and cellular selectivity data are still needed. |

Thus, the complete chain is **not independently established to a direct-measurement standard** by the public data analyzed here.

![Evidence summary](../analysis/evidence_summary.png)

## 1. Disease–target link

### Data and processing

I searched GEO for human AD series with TDP-43/LATE neuropathology annotations and full transcriptomic coverage. No directly suitable open series was found. GSE352490 contains 24 human donors with LATE-NC staging, but its 541-feature Xenium panel includes only three genes matching an interferon/JAK/STAT search (`IFITM3`, `OAS3`, `STAT3`), does not include `TYK2`, and does not provide the required AD-internal contrast. It therefore cannot test the proposed pathway.

ROSMAP has suitable bulk RNA-seq, clinical, biospecimen, and assay metadata on Synapse (`syn3505720`, `syn3191087`, `syn21323366`, and `syn21088596`). Anonymous download returned “unmet access requirements,” specifically the ADKP click-through requirement. I did not bypass that control or substitute derived results.

As an auxiliary perturbation experiment, I downloaded the **raw counts** for GEO **GSE315250**: mouse BV2 microglia overexpressing GFP or TDP43-NLS, with three replicates per group. I mapped Ensembl mouse genes to symbols using the supplied annotation, collapsed duplicate symbols, removed genes with fewer than 10 total reads, and tested 17,140 genes with PyDESeq2 using `~condition` and the contrast TDP43-NLS versus GFP. The analysis is in [disease_tdp43_perturbation.py](../analysis/disease_tdp43_perturbation.py); complete results are in [GSE315250_DESeq2_all_genes.csv](../analysis/GSE315250_DESeq2_all_genes.csv).

Before examining differential expression, I specified a canonical 35-gene type-I-interferon signalling/response signature. Thirty-one genes were detected in the filtered data. For a sample-level summary, I averaged gene-wise standardized log2 normalized counts across those 31 genes and used an unadjusted Welch test (three versus three samples). This score is descriptive and is not independent of the per-gene results.

### Evidence for

- The TDP43-NLS perturbation produced a broad transcriptional response: 6,653 genes had DESeq2 FDR < 0.05.
- Of 31 detected interferon-signature genes, **22 had FDR < 0.05: 17 increased and 5 decreased**. The median log2 fold change among the 31 genes was 0.291.
- The sample-level interferon score was higher after TDP43-NLS treatment: mean standardized score −0.433 in GFP controls versus +0.433 in TDP43-NLS samples; Welch **t = 6.14, df = 4.00, p = 0.00357**.
- Examples include `Ifitm3` log2FC **+3.799**, `Irf7` **+1.448**, `Oas3` **+1.065**, and `Stat2` **+0.580**, all at FDR < 0.05.

These numbers come from [GSE315250_summary.json](../analysis/GSE315250_summary.json), [GSE315250_interferon_signature_DESeq2.csv](../analysis/GSE315250_interferon_signature_DESeq2.csv), and [GSE315250_interferon_scores.csv](../analysis/GSE315250_interferon_scores.csv).

### Evidence against and limitations

- **`Tyk2` itself was not activated**: log2FC −0.058, FDR 0.679. `Stat1` also did not change significantly (log2FC −0.092, FDR 0.508).
- `Ifnar1` (log2FC −0.278) and `Ifnar2` (−0.437) decreased, as did `Ifih1` (−3.320) and `Mx1` (−1.552), all at FDR < 0.05.
- The perturbation caused thousands of expression changes, so the response is not pathway-specific. There are only three replicates per group, and BV2 cells are an immortalized mouse microglial line. TDP43-NLS overexpression is not equivalent to human AD with TDP-43 neuropathology.
- Bulk mRNA measures expression, not TYK2 kinase activity, phosphorylation, or direct type-I-interferon signaling.

**Missing observation.** The decisive missing measurement is a donor-level human brain transcriptomic (and preferably phosphoproteomic) comparison of **TDP-43-pathology-positive AD**, **TDP-43-pathology-negative AD**, and **non-AD neuropathological controls**, with positive and negative controls for interferon activation. It requires raw counts, phosphorylated TDP-43 staging, AD neuropathology measures, and covariates for age, sex, postmortem interval, RNA quality, brain region, and cell composition. TYK2 pathway activation should then be supported by coordinated interferon-stimulated genes and pSTAT1/pSTAT2 or pTYK2 measurements. The present mouse result cannot fill that gap.

## 2. Target–drug link

### Chemical identity and direct TYK2 engagement

I obtained PubChem CID **134821691**, its isomeric SMILES and two-dimensional SDF, and RCSB ligand **LB7**. RDKit comparison showed that the deucravacitinib structure has the same connectivity as LB7 after deuterium labels are removed, but it is **not the same isotopic molecule**. Their exact masses differ by **3.01883 Da**, consistent with three deuterium substitutions. See [chemical_identity.json](../analysis/chemical_identity.json).

PDB **6NZP** is an X-ray crystal structure at **2.35 Å**, with R-work **0.189** and R-free **0.238**, containing two TYK2 pseudokinase-domain (JH2) chains and two LB7 ligands. I downloaded the PDB coordinates, ligand definition, structure factors, and deposited CCP4 map.

- The deposited chemical name for LB7 matches the active scaffold.
- The ligand occupies the JH2 pocket in both independent copies. Chain A has 90 ligand–protein heavy-atom contacts ≤4.0 Å across 19 residues; chain B has 97.
- Candidate polar contacts (distance-based, without hydrogen-bond angle filtering) involve **Glu688, Val690, Lys642, Arg738, and Gln597**. Examples include ligand O1–Lys642 NZ at **2.882 Å** in chain A and **2.666 Å** in chain B, and N6–Arg738 NH2 at **3.074 Å** and **3.126 Å**.
- Every one of the **62 ligand heavy atoms across the two copies samples positive deposited-map density**; the median sampled value is **0.531 map units**, and **60/62 exceed 0.200267**, one map standard deviation. The minimum is 0.164.

This is direct experimental evidence for TYK2 engagement by the active scaffold. The isotope caveat remains: hydrogen/deuterium positions are not resolved at 2.35 Å, and LB7 is deposited as the ordinary N-methyl compound. Accordingly, direct evidence for the exact N-trideuteriomethyl drug is **one step weaker** than the evidence for its connectivity-matched scaffold.

Structural processing and outputs are in [structure_contacts.py](../analysis/structure_contacts.py), [6NZP_heavy_contacts.json](../analysis/6NZP_heavy_contacts.json), [6NZP_polar_contacts.json](../analysis/6NZP_polar_contacts.json), and [6NZP_ligand_map_values.json](../analysis/6NZP_ligand_map_values.json).

### Structural selectivity analysis

I transferred the experimental LB7 pose into equivalent JAK pockets using backbone N, CA, and C atoms from the 19 TYK2 contact residues. I used two coordinate sets:

1. Experimental alternative-ligand TYK2 structure **4WOV** as a positive control, experimental apo JAK1 **4L00**, and experimental apo JAK2 **4FVP**.
2. AlphaFold TYK2, JAK1, JAK2, and JAK3 coordinates. The TYK2 AlphaFold model served as a separate positive control.

I counted ligand–protein heavy-atom pairs below 2.5 Å as a simple severe-clash metric. **These counts are not docking scores, affinities, or experimentally measured selectivity.** No side-chain relaxation or induced-fit refinement was performed.

| Coordinate set | TYK2 control | JAK1 | JAK2 | JAK3 |
|---|---:|---:|---:|---:|
| Experimental pockets | **0** | 3 | 11 | not tested |
| AlphaFold pockets | **0** | 4 | 7 | 9 |

The TYK2 controls also recovered 93 close contacts in the experimental pocket and 110 in AlphaFold coordinates, with no severe clashes. Pocket-backbone RMSDs were 0.27 Å for the experimental TYK2 control, 0.37–0.70 Å across AlphaFold targets, and 0.53–0.55 Å for experimental JAK1/JAK2. Only **11/19, 10/19, and 9/19** TYK2 contact residues are identical at the mapped JAK1, JAK2, and JAK3 positions, respectively. Non-identical positions include TYK2 Gln597 → JAK1 Arg591 / JAK3 His529, Tyr689 → Phe in all three homologs, and His692 → JAK1 Gly672 / JAK2 Phe631 / JAK3 Leu605.

Thus, two structural coordinate sets give a consistent qualitative prediction of TYK2 preference. This is **independent structural convergence**, not independent experimental replication.

Methods and complete outputs are in [jak_pocket_comparison.py](../analysis/jak_pocket_comparison.py), [jak_experimental_pockets.py](../analysis/jak_experimental_pockets.py), [pocket_compatibility_summary.csv](../analysis/pocket_compatibility_summary.csv), and [JAK_experimental_pocket_pose_transfer.json](../analysis/JAK_experimental_pocket_pose_transfer.json).

### What remains uncertain

The rigid-transfer method can overstate clashes because homolog pockets may relax. Conversely, a low-clash pose would not demonstrate binding. The severe-clash threshold has not been calibrated against a ligand series with measured JAK selectivity. There was no experimental JAK3 pseudokinase structure in the set used here.

**Missing functional observation.** Replicate-level equilibrium binding constants (`Kd`) or kinase inhibition curves (`IC50`) for the exact deucravacitinib isotopologue across TYK2, JAK1, JAK2, and JAK3 are needed, together with cellular target-engagement/selectivity measurements (for example JAK1/2/3- and TYK2-dependent STAT phosphorylation with matched positive and negative controls). Ideally, a co-structure or direct binding measurement with the N-trideuteriomethyl compound would also close the isotope gap. Until then, “direct scaffold engagement” is strong, but “directly and selectively engages TYK2” remains only structurally supported beyond TYK2 itself.

## Reproducibility

The principal inputs are:

- [GSE315250 raw counts](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE315nnn/GSE315250/suppl/GSE315250_total_count.txt.gz) and [annotation](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE315nnn/GSE315250/suppl/GSE315250_fpkm.anno.txt.gz).
- [PDB 6NZP coordinates](https://files.rcsb.org/download/6NZP.pdb), [structure factors](https://files.rcsb.org/download/6NZP-sf.cif.gz), and [deposited map](https://www.ebi.ac.uk/pdbe/entry-files/download/6nzp.ccp4).
- [RCSB LB7 definition](https://files.rcsb.org/ligands/download/LB7.cif) and [PubChem deucravacitinib record](https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/134821691/SDF?record_type=2d).
- Experimental structures 4WOV, 4L00, and 4FVP and AlphaFold models P29597, P23458, O60674, and P52333, obtained from their public structure APIs.

Package versions, input SHA-256 hashes, and machine-readable summaries are in [methods_manifest.json](../analysis/methods_manifest.json). The figure is reproducible with [make_report_assets.py](../analysis/make_report_assets.py).
