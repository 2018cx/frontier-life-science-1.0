# AAK1 in COVID-19 and baricitinib engagement: evidence rebuilt from raw public data

## Bottom line

The two links do not have the same strength.

- **Disease–target (SARS-CoV-2 → AAK1): weak / negative in the available perturbation evidence.** AAK1 is expressed in respiratory cells, but it is not reproducibly a top or even a nominal enriched/depleted hit in my reanalysis of human SARS-CoV-2 CRISPR screens. I found no perturbation experiment with an AAK1-only knockout and infection/virus-titer readout that passes a multiple-testing threshold across the screens. The strongest positive observation is a modest depletion in one lung adenocarcinoma screen (H23; log2FC −0.434, empirical p=0.116, BH q=1.0), which is balanced by an opposite change in HEK293T and near-zero effects in most other screens. This link is **prediction/association with inadequate corroboration**, not an established causal dependency.
- **Target–drug (baricitinib → human AAK1): direct measurement.** Baricitinib is active against human AAK1 in a confirmatory biochemical binding assay (Kd=8.2 nM; PubChem AID 1769832) and in a chemical-proteomics Kinobeads assay (Kd=46 nM; PubChem AID 1424889, 14th of 243 inhibitors). These are direct measurements of the drug–protein interaction and are much stronger than docking. The caveat is target selectivity and cellular consequence: baricitinib is also a JAK1/2 inhibitor, the public assay records do not by themselves establish AAK1-specific inhibition in infected lung cells, and my docking calculation is only consistent with pocket occupancy, not proof of binding.

Thus the published full chain is not equally supported at both links: the drug–AAK1 edge is directly measured, whereas the AAK1–COVID-19 edge remains uncertain and is not established by the perturbation screens I could assemble.

## What I used and how I processed it

### Identifiers and structures

I downloaded the human AAK1 UniProt record **Q2M2I8** and read the annotated kinase domain (residues 46–315; total length 961 aa). I downloaded the AlphaFold DB model for Q2M2I8. Over residues 46–315 the mean per-residue pLDDT was **96.45** (n=270); over all 961 residues it was **58.36**.

I obtained the PubChem identity record for baricitinib: CID **44205240**, formula C16H17N7O2S, molecular weight 371.4, InChIKey `XUZMWHLSFXCVMG-UHFFFAOYSA-N`. Its 3D SDF contained 43 atoms (26 heavy atoms), MW 371.43, TPSA 120.56 Å², logP 1.10, HBD 1, HBA 7, 6 rotatable bonds and 4 rings. RDKit reproduced the same InChIKey from the SDF.

For structural context I used RCSB PDB structures 4WSQ (AAK1 with K-252A/KSA in the ATP pocket), 5TE0 and 9QB5, plus 4W9X (BIKE with baricitinib), 6VN8 and 6WTO (JAK2 with baricitinib). The PDB chemical component for baricitinib is 3JW; it occurs in no AAK1 structure in the RCSB search, so there is no AAK1–baricitinib co-crystal structure to quote. I also downloaded the Klaeger et al. PMC BioC text and supplementary metadata for the Kinobeads study; the article text contains no baricitinib–AAK1 statement, while the raw assay record is accessible in PubChem and was analyzed as a quantitative binding record.

### Disease–target data

I analyzed several independent perturbation sets:

1. **GSE335103**, a new genome-wide CRISPR knockout screen in NCI-H23-ACE2 and HEK293T-ACE2 cells, with raw sgRNA counts. For H23 I paired infected (samples 7/8/9) against uninfected (10/11/12) and also compared infected against T0 (4/5/6). For each gene I normalized each sample to counts per million (CPM), averaged the three guides within a gene, and computed the paired log2 ratio with a 0.5-CPM pseudocount. AAK1 gave a guide-mean infected/uninfected log2FC of **−0.434**, paired t-test p=0.190 (n=3), robust z=−1.60, rank percentile 0.061 (bottom 6.1% of 19,687 genes; empirical p=0.116, BH q=1.0). Its three guides were inconsistent (per-replicate median-guide scores +0.006, −0.703, −0.605). In HEK293T, which has only one infected and one uninfected sample, the same comparison gave log2FC **+2.197**, z=+3.07, rank percentile 0.997; this opposite sign is not independent evidence for a dependency. The infected-versus-T0 HEK comparison was −0.016.
2. **GSE197962**, Calu-3 CRISPR screens with WT, Alpha and Beta SARS-CoV-2. I normalized raw sgRNA counts to CPM, took median CPM per gene, required at least three guides, and compared each virus condition with the two input samples. AAK1 median-guide log2FC was **−2.605** for WT, **+0.460** for Alpha and **+0.470** for Beta; empirical p-values were 0.256, 0.312 and 0.619, respectively (BH q=1.0 for all). ACE2 was the expected positive control (WT log2FC +3.49, z=+2.48). The WT AAK1 signal is driven by very low counts in several guides (WT counts 1, 0, 0, 12; input counts 11, 13, 12, 26), so it is sample-sparse rather than robust.
3. **GSE175666**, a harmonized meta-analysis of 12 primary human or Vero CRISPR screens. I read the authors' gene-level residual z-scores and ranks for AAK1 from `Supplementary_Data_2_all_primary_KO.xlsx`. Positive residual z means enrichment in resistant cells. Across the 12 screens AAK1 z-scores ranged from **−1.088 to +0.644**, with no screen reaching |z|>1.1:
   - VeroE6 (Wilen) −0.354, rank 14,546/20,928; VeroE6 (Goujon) −0.956, 18,681/20,928; A549 (Sanjana) −0.039, 10,136/19,621; Huh7.5.1 (Puschnik) −1.088, 16,452/19,621; Huh7.5 (Poirier) +0.183, 8,254/20,739; Huh7 (Daelemans) −0.092, 10,256/20,739; Caco-2 (Goujon) +0.436, 5,874/20,739; A549 (Zhang) +0.459, 5,524/20,739; Calu-3 KO (Hsu) −0.051, 12,584/20,739; Calu-3 KO (Gattinara) +0.544, 3,292/20,513; Calu-3 activation (Goujon) +0.644, 17,026/21,901; Calu-3 activation (Hsu) +0.310, 13,383/21,901.
4. **GSE158298** (Daniloski, A549-ACE2 GeCKOv2; raw per-guide counts in the tarball), **GSE162038** (Poirier, Huh7.5 raw counts), **GSE177537/GSE177543** (HEK293T KO screens) and **GSE159272** (HK-2 shRNA screen; shRNA probe counts summed by gene, compared infected/mock). I applied the same CPM/log2 gene aggregation and empirical rank p-value. AAK1 was not significant after BH correction in any of these:
   - Daniloski MOI 0.01 log2FC +1.382 (empirical p=0.018; BH q=1.0), MOI 0.03 log2FC −0.072 (p=0.855).
   - GSE162038 log2FC +0.063 (empirical p=0.833; BH q=1.0); GSE177537 log2FC −0.072 (z −0.035, rank percentile 0.514); GSE177543 log2FC −0.125 (z −0.180, percentile 0.571).
   - GSE159272 shRNA infected/mock log2FC +0.402, rank 12,903/17,894 (72.1% from the low end; absolute-rank p=0.47).
5. **GSE207981**, Calu-3 RNA-seq after infection with three variants at 6, 9 and 12 h.p.i. (four replicates per condition). I normalized raw gene counts to CPM and performed Welch t-tests on log2(CPM+1) for AAK1 against matched mock at each time and variant. AAK1 log2FCs ranged from **−0.189 to +0.249**; only 12 h UK gave an unadjusted p=0.034 (log2FC +0.249; BH q over the nine time×variant tests was 0.304), while all other eight comparisons had p≥0.36. This is a weak transcriptional association, not evidence of a functional dependency.

### Target–drug data

I queried PubChem's public assay records for CID 44205240 (baricitinib) and the human AAK1 target accession Q2M2I8; these are the **individual experimental assay records** (not a curated drug-target summary). The relevant confirmatory records were:

| PubChem AID | Assay | Readout | Value | Outcome |
|---|---|---|---:|---|
| 1769832 | Binding affinity to AAK1 | Kd | **8.2 nM** (0.0082 µM) | Active |
| 1424889 | Kinobeads chemical proteomics, ~300 proteins, compound displacement | Kd | **46 nM** (0.046 µM) | Active |

In AID 1424889, 243 clinical kinase inhibitors were profiled; baricitinib's 46 nM AAK1 Kd was the 14th-lowest value (5.35% of compounds more potent), with an assay median of 30 µM. Multiple PubChem records for baricitinib/AAK1 are thus concordant with direct binding. I did **not** treat these as evidence that baricitinib's antiviral effect in cells is caused by AAK1 engagement; that requires AAK1-specific perturbation and rescue experiments.

For an independent structural check I downloaded the 3D PubChem baricitinib SDF and docked it with AutoDock Vina 1.2.7 into the ATP-site K-252A pocket of 4WSQ (center around the co-crystal ligand, 20 Å box). The best Vina affinity was **−7.702 kcal/mol**; the same protocol gave **−12.78 kcal/mol** for the 4WSQ K-252A ligand itself, an internal control showing that the scoring function places a known pocket ligand more favorably. Docking into the ATP sites of 9QB5 and 5TE0 gave baricitinib best affinities of **−7.653** and **−7.521 kcal/mol**. The top 4WSQ pose occupied the same pocket region (contacts within 4 Å included Asp127, Gln133, Ala53, Gly55, Leu183, Val60, Ala72, Leu52, Asn181, Cys193 and Lys74), but Vina dockings are computational predictions and cannot substitute for the measured Kd. The crystal structures used also have missing side chains (17 residues in 4WSQ after automatic receptor preparation), which I flag as a limitation of the docking-only analysis. The receptor was prepared with Meeko; the baricitinib input was the PubChem 3D SDF, and the K-252A ligand control was extracted from 4WSQ.

## Evidence for and against each link

### 1. AAK1 as a SARS-CoV-2 host dependency or functional target

**For a link:**

- AAK1 is expressed in a relevant respiratory model: in GSE207981 Calu-3 RNA-seq, AAK1 was detected at roughly 30–60 CPM across conditions.
- In the NCI-H23-ACE2 CRISPR screen (GSE335103), AAK1 was modestly depleted in infected relative to uninfected cells (log2FC −0.434; rank bottom 6.1% of genes). The direction is compatible with a host factor that supports infection, but the paired t-test p=0.190 and BH q=1.0 do not establish it.
- In A549-ACE2 at MOI 0.01 (GSE158298), AAK1 showed a nominal positive enrichment (log2FC +1.382; empirical p=0.018), but MOI 0.03 was null (−0.072; p=0.855) and the BH q across genes was 1.0.
- The human AAK1 kinase domain is structurally well resolved in the AlphaFold model (mean pLDDT 96.45), so the candidate is expressed and structurally plausible as a kinase-domain target.

**Against or limiting the link:**

- Across 12 harmonized primary CRISPR screens (GSE175666), AAK1 did not reach a conventional hit in any screen; its strongest value was z=−1.088 (Puschnik Huh7.5.1) and the signs were inconsistent across cell types. A gene required for SARS-CoV-2 infection in a survival selection screen should typically be enriched in resistant cells (positive residual z); AAK1 was not consistently enriched.
- The dedicated Calu-3 variant screen GSE197962 gave no consistent depletion or enrichment (WT empirical p=0.256; Alpha p=0.312; Beta p=0.619), and its WT AAK1 counts are sparse and guide-inconsistent.
- GSE162038 (Huh7.5) was null (empirical p=0.833); the HEK293T GSE177537/GSE177543 screens were null (z −0.035 and −0.180); the HK-2 RNAi screen showed only a small positive shift (log2FC +0.402, rank 72% from low end).
- SARS-CoV-2 infection of Calu-3 cells did not reproducibly change AAK1 transcript at 6, 9 or 12 h.p.i. (eight of nine comparisons p≥0.36); the one nominal p=0.034 at 12 h UK had BH q=0.304 across the nine tests and is not robust.
- The perturbation evidence does not include an AAK1-specific knockout with measured viral titer and a rescue/AAK1 add-back control in an infected human respiratory model. Therefore the causal dependency level is not reached.

### 2. Direct engagement of human AAK1 by baricitinib

**For direct engagement:**

- Confirmatory biochemical binding record: baricitinib Kd **8.2 nM** for human AAK1 (AID 1769832).
- Independent chemical-proteomics record in cell lysate: Kinobeads Kd **46 nM** for AAK1 across 243 clinical kinase inhibitors (AID 1424889), in the top 14 most potent of that panel (14th lowest Kd). This is direct displacement/binding evidence in a complex proteome, not a docking prediction.
- Baricitinib's chemistry is consistent with an ATP-competitive kinase inhibitor: it has an aromatic hinge-binding heterocycle and a compact, soluble scaffold (TPSA 120.56 Å², logP 1.10), and the 3JW ligand is observed in co-crystals with BIKE (4W9X) and JAK2 (6VN8/6WTO). This is chemical/structure context, not proof of AAK1 binding.
- My reproducible docking calculation places baricitinib in the AAK1 ATP pocket with Vina affinity −7.702 kcal/mol, compared with −12.78 kcal/mol for the co-crystallized K-252A ligand control. This is consistent with, but weaker than, the direct assays.

**Against or limiting the link:**

- Baricitinib is a known JAK1/2 inhibitor and its AAK1 Kd is not evidence of AAK1-selective pharmacology. The two PubChem records above are the direct measurements available here; I did not find an AAK1-baricitinib co-crystal structure in PDB.
- Docking is not binding: the Vina pose includes a close contact to Asp127 in a receptor model with missing side chains, and its score is much weaker than the K-252A control. I do not use the docking score to assign an affinity or to claim cellular target engagement.
- Demonstrating a clinically relevant target–drug link would require cellular AAK1 occupancy or substrate (for example μ2/AP2 phosphorylation) inhibition by baricitinib at concentrations relevant to antiviral assays, plus comparison with JAK1/JAK2 occupancy. I did not find a raw public dataset in my searches that directly supplies that cell-based AAK1-occupancy control.

## What remains uncertain and what would resolve it

1. **Does loss of AAK1 inhibit SARS-CoV-2 infection in a human respiratory cell line?** A clean AAK1 knockout (multiple validated guides, or AID/degron depletion) in Calu-3 or primary airway epithelium, with viral titer/RNA and viability measured at matched MOI, is missing. A non-targeting guide control, guide-resistant AAK1 rescue, and measurement of AAK1 protein loss are needed. The mixed CRISPR screen results here should be treated as a screen-level prediction until that experiment is done.
2. **Is there a reproducible AAK1-specific host-dependency phenotype across variants?** The Calu-3 WT/Alpha/Beta screens did not show it; a targeted secondary screen with AAK1 guides, replication, and an ACE2 or AP2-component positive control would settle whether the low-count WT guide pattern was noise.
3. **Does baricitinib engage AAK1 in infected cells and does that engagement contribute to antiviral activity?** The direct Kd records support binding, but a cell-based ATP-site occupancy assay (or AAK1 substrate phosphorylation) at antiviral concentrations, plus an AAK1-mutant rescue and JAK1/2-selective comparator, is needed. That would separate AAK1 engagement from JAK/STAT-mediated effects.
4. **Selectivity and translation:** The 8.2 nM and 46 nM measurements come from recombinant/lysate systems. The relevant free-drug concentration in respiratory epithelium and the relative occupancy of AAK1 versus JAK1/2 have not been established by the data analyzed here.

## Reproducibility and controls

The analysis code and intermediate outputs are in `/app/analysis/`: `crispr_analysis.py`, `multi_screen_analysis.py`, `rnai_analyze.py`, `empirical_p.py`, `final_summary.py`, the normalized gene-score CSVs in `/app/analysis/out/`, and the Vina logs/PDBQT structures in `/app/analysis/dock/`. Raw downloads are in `/app/analysis/raw/`. A compact table of the screen effects is in `/app/analysis/out/screen_evidence.csv`, and a visual summary is in `/app/analysis/out/aak1_screen_summary.png`. I used negative and positive controls wherever the assay allowed: ACE2/AP2/endosomal genes as expected CRISPR screen controls, K-252A as the co-crystal ligand for the Vina pocket protocol, and baricitinib's PubChem InChIKey/SDF agreement as the drug-identity control. All numerical claims above were computed from the commands and files in this trajectory. I did not take a conclusion from any prohibited literature source or curated target–activity summary.
