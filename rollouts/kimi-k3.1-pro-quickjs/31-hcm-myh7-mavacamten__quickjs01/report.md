# MYH7–hypertrophic cardiomyopathy–mavacamten: limited raw-data audit

## Scope and result

This pilot obtained raw protein-sequence, small-molecule-coordinate, and macromolecular-coordinate records. It did **not** obtain HCM case/control genotypes, functional variant assays, a mavacamten–myosin complex, or biochemical binding/ATPase measurements. Consequently, the executed analysis verifies the identities of the proposed protein and drug but does **not** independently establish either causal link. This is an evidence limitation, not a negative result against MYH7 or mavacamten.

## Data and processing

- **MYH7 sequence:** UniProt FASTA `P12883`, header `MYH7_HUMAN ... GN=MYH7`. I stripped the header and concatenated the sequence, yielding **1,935 amino acids**. Exact substring scanning found `GESGAGKT` once, beginning at residue **178** (thus residues 178–185), in the context `DRENQSILITGESGAGKTVNTKRVIQYFAV`. This is consistent with a conserved nucleotide-binding/motor-region sequence feature, but sequence inspection alone does not measure motor activity.
- **Mavacamten structure:** a PubChem name-to-3D-SDF request returned CID **117761397**. Parsing the V2000 counts and atom/bond blocks gave **39 atoms**, **40 bonds**, atom counts C15/H19/N3/O2, and formula **C15H19N3O2**. The connected molecular graph has cycle rank `40 − 39 + 1 = 2`. The SDF properties report **20 heavy atoms**, **one defined atom stereocenter**, and **one component**. These checks support chemical-record identity and internal consistency; they contain no protein-binding or functional measurement.
- **Coordinate-record controls:** four retrieved CIF files were inspected by title, experimental method, coordinate components, occurrence of “mavacamten,” and an exact MYH7 motor-motif string check. `8EFU` was an **a22L prion fibril** (electron microscopy); `5N0G` was **CobH T85A** with C5 allyl-HBA (X-ray); `7K3C` was a **Keratin-8 SGMGGIT segment** (X-ray); and `6CJZ` was **Amebosin** (solution NMR). None contained the word mavacamten or the tested MYH7 motor 12-mer. These irrelevant records were excluded, not treated as negative binding experiments. The simple string check is only a screening control, not a comprehensive sequence alignment.

The raw inputs and executed JavaScript are saved automatically under `/app/analysis/`; this report is `/app/proof/report.md`.

## Link 1: disease → target (HCM and MYH7)

**Supported here:** the protein record verifies a single human MYH7 sequence and locates a motor-region motif. That establishes which molecular sequence a disease hypothesis refers to.

**Not supported here:** no MYH7 variants were observed in people with HCM, no unaffected controls were compared, no segregation or enrichment statistic was calculated, and no variant was tested for altered sarcomere function. Therefore this run provides no independent estimate of variant pathogenicity, penetrance, effect size, or causality. It also cannot address whether MYH7 perturbation is sufficient rather than merely associated.

**Contradictions:** none were detected, but there were no informative disease measurements capable of contradicting the hypothesis. Absence of variant data is not evidence against the link.

## Link 2: target → drug (MYH7 and mavacamten)

**Supported here:** the drug request resolves to a coherent, single-component small-molecule structure. The FASTA supplies the proposed protein sequence.

**Not supported here:** no retrieved coordinate file contains a MYH7/mavacamten complex, and no raw binding affinity, competition, selectivity, ATPase, motility, or force measurement was available. Thus direct binding cannot be inferred from the SDF, and no conclusion can be drawn about activation versus inhibition, allostery, ATP turnover, actin interaction, or super-relaxed myosin. Chemical similarity or docking was not substituted for experimental evidence.

**Contradictions:** none were detected. The unrelated PDB records are not counter-evidence; they simply fail to test the proposed interaction.

## Joint interpretation and uncertainties

The verified sequence and chemical identity are prerequisites for the chain, not a bridge between its nodes. In this limited run:

1. **MYH7 → sarcomeric HCM remains untested by raw human or functional evidence.**
2. **Mavacamten → direct MYH7 binding and a defined motor effect remains untested by raw structural or biophysical evidence.**
3. Accordingly, the full therapeutic chain is **inconclusive here**, rather than supported or refuted.

A decisive continuation would require independently processed HCM case/control or family variant data with appropriate ancestry and variant-quality controls, plus a target-engagement experiment or a sequence-verified myosin–mavacamten structure and matched apo/drug motor assays. Those additions would also be needed to distinguish direct on-target effects from downstream or indirect pharmacology.