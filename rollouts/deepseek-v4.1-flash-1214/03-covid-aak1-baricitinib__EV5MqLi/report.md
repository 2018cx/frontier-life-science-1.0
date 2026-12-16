# AAK1 in SARS-CoV-2 infection and direct baricitinib engagement

## Result

The two links are not equally supported.

**Disease–target:** AAK1 appears in several genome-wide CRISPR experiments, but its guide-level behavior does not reproduce a protective loss-of-function phenotype for SARS-CoV-2. The strongest description is a weak, condition-dependent perturbation association. These data do not establish AAK1 as a SARS-CoV-2 host dependency.

**Target–drug:** Baricitinib is measured in complexes with JAK2 and BMP2K, and BMP2K is very close to AAK1 in sequence and ligand-contacting residues. This makes AAK1 engagement structurally plausible. There is no AAK1–baricitinib structure or direct binding measurement in the primary data I acquired. The target–drug link therefore remains a prediction.

Because the disease perturbation signal is not coherent and direct AAK1 engagement by baricitinib has not been measured, the complete disease–target–drug chain is not established. There is also no experiment connecting a baricitinib effect on infection to AAK1.

## Data acquired and processing

I used the following raw or near-raw records:

* GEO **GSE158298**: per-sgRNA counts for an A549-ACE2 GeCKOv2 screen at plasmid, pre-infection, MOI 0.01, and MOI 0.3. The GEO design states that cells were collected 6 days after infection. I compared each infection count with the paired pre-infection count. Missing guide rows were entered as zero.
* GEO **GSE177537**: 77,441 sgRNA rows for a genome-wide HEK293-hACE2 screen across single- and double-infection SARS-CoV-2 arms, matched OC43 arms, and four day-zero controls. The GEO design states that cells surviving infection were expanded, re-infected, and sequenced.
* GEO **GSE197962**: 77,441 sgRNA rows for a Calu-3 screen with WT, Alpha, and Beta SARS-CoV-2, uninfected cells, and input. I compared infected cells with both uninfected cells and input.
* GEO **GSE207981**: raw RNA-seq counts for Calu-3 cells at 6, 9, and 12 hours after mock, Wuhan, D614G, or Alpha infection, with four samples per group.
* PubChem CID **44205240** for the 3D baricitinib record. The returned record was C16H17N7O2S, molecular weight 371.4, InChIKey XUZMWHLSFXCVMG-UHFFFAOYSA-N.
* RCSB PDB **4WSQ** and other AAK1 co-crystals for the human AAK1 kinase domain; **6WTO** and **6VN8** for JAK2–baricitinib; **4W9X** for BMP2K–baricitinib. RCSB chemical-component code **3JW** is the baricitinib ligand in the coordinates. An exact RCSB query for nonpolymer component 3JW returned 4W9X, 6VN8, and 6WTO, with no AAK1 entry.

Scripts, downloads, and intermediate tables are under `/app/analysis/`. GEO accession pages were used to identify the experiment design and download counts; the quantitative results below were calculated from the count and coordinate files.

For each CRISPR comparison I normalized paired guide counts by the median count ratio and calculated

`log2[(treated + 0.5) / (reference × scale + 0.5)]`.

For genes with at least four active guides I reported a trimmed mean that removes the most extreme guide in each direction. I also retained the ordinary mean, median, and number of guides moving in each direction because a trimmed mean alone can hide disagreement among guides. Descriptive empirical probabilities came from repeatedly drawing non-targeting control guides, with the same number of guides as AAK1. These probabilities do not account for testing all genes and should not be read as genome-wide FDR. Several conditions have one bulk count rather than biological replication, so the guide is the unit of variation in these calculations.

## Disease–target evidence

| Screen and comparison | AAK1 trimmed log2 score | AAK1 guides falling | Control-based one-sided probability | ACE2 control |
|---|---:|---:|---:|---:|
| GSE158298, MOI 0.01 / pre-infection | -0.91 | 2 of 6 | 0.006 lower | +2.56, 6 of 6 higher, p=0.00005 |
| GSE158298, MOI 0.3 / pre-infection | -0.44 | 4 of 6 | 0.036 lower | +1.28, 5 of 6 higher, p=0.00005 |
| GSE177537, SARS single / day 0 | -0.21 | 3 of 4 | 0.006 lower | -0.48 lower |
| GSE177537, SARS double MOI 0.1 / day 0 | -0.44 | 3 of 4 | 0.005 lower | -0.74 lower |
| GSE177537, SARS double MOI 0.01 / day 0 | -0.41 | 4 of 4 | 0.005 lower | -0.81 lower |
| GSE197962, Alpha+Beta / uninfected | +0.43 | all 3 higher | 0.130 higher | +1.87, p=0.00003 |
| GSE197962, WT / uninfected | -1.65 | 2 of 3 lower | 0.117 lower | +3.42, p=0.00003 |

The signs and strength do not converge.

In GSE158298, ACE2 guides are strongly enriched in both infection arms, providing a within-experiment positive control for protective knockout under the survival/collection design. AAK1 has no concordant guide behavior in the low-MOI arm. Four of its six guides have positive log2 effects, one guide is essentially absent in the infection sample, and another falls from 151 to 2 counts. The median log2 effect is +0.50, while the trimmed mean is -0.91 because of those two extreme depletions. At MOI 0.3 most AAK1 guides are depleted. This is heterogeneous guide behavior, not a reproducible signature of reduced infection.

In GSE177537, positive enrichment is the direction expected for a knockout clone that resists reinfection and survives selection. AAK1 is negative in every SARS arm. Five SARS scores are -0.18 to -0.57, with nominal control-based lower-tail probabilities of 0.005 to 0.187 depending on the arm. AAK1 is also negative in the OC43 arms: -0.92 for single infection, -0.88 for double MOI 0.1, and -0.48 for double MOI 0.01. The general depletion across viruses is more compatible with guide fitness, editing efficiency, or cell-survival effects than a SARS-specific host dependency. ACE2 is also negative in these SARS arms, so this screen does not supply a clean positive directional control; its internal inconsistency further limits causal interpretation.

In GSE197962, ACE2 is strongly positive relative to uninfected cells for all three variants, which supports the expected direction for a protective perturbation in this screen. AAK1 changes sign: WT is negative, while Alpha and Beta are positive but small. The combined Alpha+Beta estimate is +0.43 and its control-based probability is 0.130. Relative to input, the estimates range from -2.50 for WT to +0.26 for Beta, again without a consistent positive effect. These comparisons do not exclude a small effect, but they do not replicate one.

The RNA-seq experiment supplies only association, not dependency. AAK1 is expressed in Calu-3 at 40–60 counts per million across the groups. Across nine infected-versus-mock contrasts, log2 CPM ratios range from -0.19 to +0.25. Eight have unadjusted Welch p-values above 0.36. The only nominal result is +0.25 at 12 hours for Alpha, p=0.034, which does not survive adjustment for the nine contrasts and is not replicated at 6 or 9 hours. Stable expression is compatible with a host factor, but it is not evidence that AAK1 is required.

A focused, multivial library deposited as GSE167334 was inspected and then excluded because it contains no AAK1 guides. Counting its absence as a negative result would have been misleading.

### Strength and missing observation

The individual CRISPR experiments are perturbations with matched non-targeting controls, so AAK1 has been tested as a causal intervention at the gene level. They do not converge on the direction or reproducibility needed to claim a SARS-CoV-2 dependency. The missing observation is a reproducible infection phenotype caused by independent AAK1 perturbations after accounting for cell growth and editing efficiency. A defensible test would use several non-overlapping perturbations in more than one respiratory cell model, measure infection and viability in the same experiment, include non-targeting and essential-gene controls, and restore the phenotype with an sgRNA-resistant AAK1 cDNA. Testing multiple MOIs and variants would distinguish entry from later replication.

This link is therefore **weak perturbation association**, below independent convergence and well below an established causal host dependency.

## Target–drug evidence

### Measured ligand complexes and structural convergence

Baricitinib is directly observed in two kinases in the acquired coordinates: JAK2 in 6WTO and BMP2K in 4W9X. Counting protein atoms within 4.5 Å of baricitinib gives 19 JAK2 contact residues and 21 BMP2K contact residues. Both experimental complexes have normal steric geometry, with minimum protein–ligand heavy-atom distances of 2.93 Å and 2.77 Å and no pairs below 2.5 Å.

AAK1 is much closer to BMP2K than to JAK2. Global alignment of the crystallized kinase domains gives 77.6% amino-acid identity between AAK1 and BMP2K and 31.5% between AAK1 and JAK2. After structural alignment, 288 C-alpha pairs superpose at 0.85 Å RMSD for AAK1–BMP2K, compared with 149 pairs at 1.67 Å RMSD for AAK1–JAK2. Mapping the measured ligand-contact positions through these superpositions gives the following result:

* **17 of 21** BMP2K residues contacting baricitinib have an identical residue at the corresponding AAK1 position.
* **10 of 19** JAK2 residues contacting baricitinib have an identical residue at the corresponding AAK1 position.

Some contact differences are substantial. For example, BMP2K Glu131, Tyr132, and Cys133 map to AAK1 Asp127, Phe128, and Cys129, while JAK2 Glu930, Tyr931, and Leu932 map to the same three AAK1 positions. Nonetheless, the high AAK1–BMP2K identity and preservation of most contact positions are meaningful structural convergence. They predict that AAK1 has the same ATP-site architecture and can plausibly recognize this ligand scaffold.

That observation stops short of direct engagement. When the measured BMP2K and JAK2 poses are transferred rigidly onto AAK1 using the same structural superpositions, the transferred ligands make four to six severe heavy-atom overlaps below 2.2 Å; closest distances are 1.01 Å from JAK2 and 1.27 Å from BMP2K. These clashes show that the exact measured pose does not fit the AAK1 crystal conformation without rearrangement. They do not exclude a different pose or induced fit.

### Docking was attempted and rejected as evidence

I also docked the PubChem baricitinib structure with AutoDock Vina into AAK1 (4WSQ), JAK2 (6WTO), and BMP2K (4W9X), using the measured ligand site to center a 22 Å box, exhaustiveness 16, ten returned poses, and a fixed seed. Several crystal side chains were unresolved. I patched missing heavy atoms from the corresponding AlphaFold model after aligning the predicted kinase domains to the experimental domains.

The positive controls did not recover the measured poses. With symmetry-equivalent atom mappings, the closest returned pose had 2.43 Å heavy-atom RMSD in JAK2 and 3.47 Å in BMP2K, above the commonly used 2 Å benchmark for a recovered pose. The nominal best Vina scores, which are empirical docking scores in kcal/mol rather than measured free energies, were -8.92 for JAK2, -8.60 for BMP2K, and -8.08 for AAK1. Because the method failed to reproduce two baricitinib poses that were experimentally measured, the AAK1 score cannot discriminate binding from nonbinding. I do not use it as support for engagement.

### Strength and missing observation

No coordinate file containing AAK1 and baricitinib was among the three PDB entries with the exact baricitinib component 3JW. More importantly, the acquired primary data contain no direct binding affinity, kinetic binding, competition, thermal stabilization, or target-engagement measurement for AAK1 and baricitinib. A missing structure by itself does not prove that binding is absent.

The target–drug link is therefore **a structural prediction supported by independent JAK2 and BMP2K complexes and by AAK1–BMP2K homology**. It does not reach direct measurement.

To establish engagement, the missing experiment is a pure human AAK1 kinase domain tested directly with baricitinib, ideally by two orthogonal methods such as isothermal titration calorimetry or surface plasmon resonance for binding and an ATP-competitive enzyme assay for function. Controls should include a well-bound comparator ligand, a catalytically important mutant, and competition by ATP or a known ATP-site ligand. A co-crystal or cryo-EM structure of AAK1 with baricitinib would identify its pose, but binding affinity remains a separate measurement. Cellular target engagement would require a direct intracellular assay and rescue by an inhibitor-resistant AAK1 allele.

## What the triplet can and cannot claim

The disease arm is supported only by nonconvergent perturbation signals, with no strong protective AAK1 phenotype across the three independent genome-wide screens. Baricitinib has plausible structural complementarity with AAK1 because it binds the close homolog BMP2K, but direct human AAK1 engagement is unmeasured. Docking does not close that gap, especially because its co-crystal controls failed.

The missing bridge is an AAK1-dependent SARS-CoV-2 phenotype together with measured baricitinib engagement at human AAK1 and evidence that the infection effect depends on that engagement. Rescue by an inhibitor-resistant AAK1 allele, alongside a baricitinib target-engagement assay, would test the whole chain. None of those observations is present in the data analyzed here.
