# Public-data assessment: EPAS1/HIF-2α in ccRCC and belzutifan

## Scope and sources

I downloaded the two allowed numeric workbooks to `/app/data/raw/`. I used their sheet names, experimental-group labels, and numeric cells only. Workbook A (`JCI201639.sdval.xlsx`) contains RCC model labels (786-O, A498, HKC8, UMRC2), perturbations of THOC2/ALYREF/SOCS3, and some HIF-2α add-back groups. Workbook B (`JCI204613.sdval.xlsx`) contains HIF-2α readouts and belzutifan/PT2399 treatment groups in immune-cell contexts; it has no ccRCC growth assay. Thus its observations do not answer whether EPAS1 supports renal cancer growth.

For reproducibility, `python /app/analysis/analyze.py` prints the workbook sheet inventory, the replicate means/SDs used below, and the ligand-pocket contact list from the downloaded coordinate file. `python /app/analysis/sequence.py` aligns the modeled chain to human EPAS1 (UniProt Q99814). The structure file and retrieved metadata are in `/app/analysis/structures/`.

## Disease to target: functional contribution to ccRCC growth

**Verdict: not established by these public measurements.** The workbook gives no direct EPAS1/HIF-2α depletion or knockout followed by a cancer-cell growth/viability measurement with a matched non-targeting control and rescue. HIF-2α abundance, pathway-associated readouts, or a model’s ccRCC identity alone would be association, not dependence.

There is a suggestive but indirect perturbation/rescue observation in workbook A, Figure 1L. In 786-O, the sheet labels empty vector versus wild-type HIF-2α and control versus two THOC2 guides and two ALYREF guides. The three reported values per group (output of `analyze.py`) have means: THOC2 sg1 0.157 (EV) versus 0.337 (HIF-2α WT), sg2 0.200 versus 0.370; ALYREF sg1 0.187 versus 0.350, sg2 0.193 versus 0.347. These are 1.79–2.15-fold higher in the HIF-2α-WT columns. However, the sheet does not identify the numerical readout in its metadata, and HIF-2α is an ectopic add-back during perturbation of other genes, not the perturbed target. This is at most a controlled, indirect rescue consistent with HIF-2α affecting the phenotype; it does not isolate a requirement for endogenous EPAS1 or prove that the endpoint is growth.

Workbook A also has Figure 3 add-back groups labeled SOCS3, GFP, and HIF-2α. From the three replicates, the SOCS3+HIF-2α group mean is 0.780 versus 0.372 for SOCS3+GFP in one block, and 0.815 versus 0.428 in the next (about 109.5% and 90.3% increases; see `analyze.py`). Those data are an add-back in a SOCS3 perturbation context; the sheet does not label a direct HIF-2α loss-of-function growth test, and the cells/endpoint are not specified in those rows. They cannot upgrade the dependence claim.

Accordingly, among the named ccRCC models, 786-O has an indirect add-back observation, but no model in these workbook values reaches target-specific causal evidence for HIF-2α-dependent growth. The missing decisive observation is a reproducible EPAS1-specific loss-of-function effect on a defined growth endpoint in identified ccRCC models, controlled by non-targeting guides and on-target rescue (ideally with independent guides and orthogonal perturbation). A prediction or expression association cannot substitute for this.

## Target to drug: physical engagement

**Verdict: direct binding is observed for the modeled mouse HIF-2α construct; direct engagement of human HIF-2α is not established by the selected structure.** RCSB entry 7W80 is an experimental X-ray structure titled “Crystal Structure of the Heterodimeric HIF-2 in Complex with Antagonist Belzutifan,” at 2.75 Å resolution. The deposited complex contains ligand 72Q, whose RCSB chemical-component name is 3-{[(1S,2S,3R)-2,3-difluoro-1-hydroxy-7-(methylsulfonyl)-2,3-dihydro-1H-inden-4-yl]oxy}-5-fluorobenzonitrile. The structure’s chain B is annotated as mouse Epas1/Hif2a; chain A is mouse Arnt. Thus the structure is direct physical, crystallographic evidence for belzutifan in the HIF-2α PAS-B pocket, rather than a docking prediction. (Entry title and ligand/construct annotations are structural metadata, used here to identify the complex.)

A coordinate calculation with Biopython in `analyze.py` finds 23 HIF-2α residues with at least one ligand heavy-atom distance below 4.0 Å, including His248 (3.08 Å), Met252 (3.10 Å), Tyr281 (3.19 Å), His293 (2.93 Å), and Asn341 (3.20 Å); the same calculation found no ligand contacts to the ARNT chain. These are geometric contact counts/distances, not affinity estimates. RCSB metadata reports X-ray resolution 2.75 Å. UniProt Q99814 and the modeled chain were aligned by `sequence.py`; the structure chain is mouse, and an analogous human binding pocket is therefore supported by homology, not measured in this structure.

This establishes a direct structural interaction with mouse HIF-2α and strongly supports the conserved-target mechanism as a hypothesis for human EPAS1. It does **not** meet the requested species-specific direct-measurement standard for human HIF-2α. The missing observation is a direct binding/engagement measurement using human HIF-2α (for example, a human-protein co-structure or purified-protein binding assay, with appropriate negative/competition controls). Cellular downstream response to belzutifan, gene-expression changes, or docking to a human model would not by itself demonstrate physical engagement.

## Strength grading

| Link | Evidence in these sources | Grade and limit |
|---|---|---|
| ccRCC → HIF-2α growth dependence | Indirect HIF-2α add-back during other-gene perturbations; no EPAS1-specific growth loss-of-function | Perturbation with partial controls, hypothesis-supporting only; target-specific causality missing |
| Belzutifan → HIF-2α | Experimental 7W80 crystal with ligand in mouse HIF-2α pocket; 23 modeled-chain contacts under 4 Å | Direct measurement for mouse construct; independent direct measurement in human target absent |
