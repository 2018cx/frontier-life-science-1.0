# SLC5A2 in reduced-EF heart failure and direct engagement by dapagliflozin

**Dapagliflozin binds human SGLT2 directly. The evidence that SGLT2 mediates its benefit in HFrEF is appreciably weaker.** The most defensible route is inhibition of renal glucose–sodium transport with downstream effects on cardiac loading. Abundant functional SGLT2 in failing ventricular myocytes is unlikely on these data. A gene can be useful to inhibit without causing the disease or even being appreciably expressed in the diseased organ.

| Question | Highest evidence reached here | What that establishes |
|---|---|---|
| Does SLC5A2 cause or sustain human HFrEF? | Weak and inconsistent association; no convincing target-specific human genetic signal | No evidence here for a substantial common-variant effect at the gene or for a primary myocardial mechanism. Small effects and rare variants remain open. |
| Is renal SGLT2 a plausible therapeutic route? | Independent convergence for renal localization and glucose handling; mechanistic prediction for mediation | Human tissue, variant phenotypes and controlled drug perturbation point the same way. None isolates the effect of changing renal SLC5A2 on HFrEF outcomes. |
| Does dapagliflozin engage human SGLT2? | **Direct structural measurement** | The drug occupies the central sugar site and extends into the outward-facing vestibule. Its fitted pose is supported by both cryo-EM half-maps. |
| How selective is it over SGLT1? | Structural prediction only | Candidate determinants of differential recognition, but no defensible potency or affinity ratio from these measurements. |
| Does the drug improve HFrEF outcomes? | **Randomized, placebo-controlled drug effect** | Fewer participants with cardiovascular death or worsening HF. This does not identify the mediator. |

## 1. Disease–target evidence

### Where the transporter could act

I matched GTEx v10 RNA-SeQC tissue matrices by donor ID, taking a within-donor median for repeats. Of 68 tissue categories, kidney cortex had the highest SLC5A2 median (33.16 TPM), followed by testis (15.04); expression is not kidney-exclusive. Medians were 1.064 in kidney medulla, 0.038 in atrial appendage and 0.0189 in left ventricle (LV). The cortex:LV ratio of medians was about 1,754. At a descriptive 1 TPM threshold, 98/104 cortex versus 0/452 LV donors were positive; 297 LV donors nevertheless had nonzero estimates. All 75 paired donors had more in cortex (median paired difference 34.27 TPM, 95% donor bootstrap interval 23.88–44.96; two-sided sign P=5.29×10⁻²³). SLC5A1 was readily measured in LV (46.71 TPM) and terminal ileum (106.99). Coronary artery, liver and skeletal muscle SLC5A2 medians were 0.274, 0.094 and 0.024 TPM. These are reference tissues, not a comparison of HF treatments. [Donor data](../analysis/tables/gtex_donors.tsv) · [Tissue results](../analysis/logs/tissue.txt)

![Matched cortex versus LV, EF-defined ventricular RNA and regional association statistics](../analysis/figures/disease.png)

*Left: lines link donors. Middle: one point per sample, bars are medians. The expression axes are logarithmic above a linear region at zero; units differ between datasets. Right: regional P values, with the SLC5A2 span shaded. The two studies have different variant coverage.*

I joined Human Protein Atlas (HPA) single-cell cluster counts to tissue, cell annotations and cluster sizes. **Four proximal-tubule clusters** (13,123 cells) contained 7,761 of 9,146 kidney SLC5A2 reads, with 21.8–224.8 normalized counts per million (nCPM). They also expressed LRP2, SLC2A2 and PDZK1IP1, the latter encoding the partner present in the structural complex. **Seven cardiomyocyte clusters** (34,055 cells) contained just 25 SLC5A2 reads (0–0.2 nCPM), versus 42,571 SLC5A1 and 197,055 TNNT2 reads. None of 27 heart clusters exceeded 1.1 SLC5A2 nCPM. These are aggregate counts, not numbers of positive cells or independent donors. Ambient RNA, mapping ambiguities and dropout matter at this floor.

HPA tissue mass spectrometry reported SLC5A2 intensity in 3/3 kidney samples and no other tissue samples, including 0/3 heart. In the separate cell-resolved protein table, intensity was present in 5/5 proximal-tubule and 0/5 cardiomyocyte samples. It was also present in 4/4 glomerular and 5/5 distal-tubule samples; the glomerular median was substantial (3.25×10⁷ vs 4.73×10⁷ proximal). Mixed sampling or genuine additional expression cannot be distinguished. TNNT2 and ATP1A1 were detected in all five cardiomyocyte samples, but even SLC5A1 was missing there despite its RNA. I treated blanks as nondetections, not protein zeros. These data favor a renal site; they do not resolve membrane polarity or prove exclusive cell specificity. [Cluster measurements](../analysis/tables/rna_single_cell_cluster.tsv) · [Protein intensities](../analysis/tables/dvp.tsv)

### Does failure induce a cardiac target?

**EF-defined LV tissue — GSE135055.** I used the RNA-seq samples only, linked by GEO’s processed-file sample labels, and summed StringTie FPKM over transcripts sharing each gene symbol. I selected HF with LVEF ≤40% (19 cases, observed 15–35%, NYHA II–IV) and nine healthy donors; I excluded one HF sample at 60% and one with EF missing. Donor EF was not recorded. All three annotated SLC5A2 transcripts were zero throughout. Even restricting to the 15 adult cases leaves all zeros. The one-sided exact 95% upper bound on the probability of *detecting* signal in a similar case is 14.6% under independent sampling, not a bound on molecular abundance. TNNT2 and SLC5A1 were detected in every included LV. Median NPPB was 256.01 versus 1.28 FPKM (two-sided rank P=3.59×10⁻⁵), consistent with a clear HF phenotype. SLC5A1 was lower, 16.68 versus 30.11 FPKM (P=0.00048); a paralog signal cannot be attributed to SLC5A2. [Linked samples](../analysis/tables/heart135.tsv)

**Counterevidence — GSE116250.** In 37 dilated and 13 ischemic cardiomyopathy LVs versus 14 nonfailing LVs, SLC5A2 was measurable in 33/50 versus 4/14, median 0.0261 versus 0 RPKM (two-sided Mann–Whitney P=0.00493). The maxima were only 0.581 and 0.080. An age- and sex-adjusted linear model of log₂(1+RPKM) gave a case coefficient of +0.090 (HC3 95% CI 0.041–0.139), positive separately in both etiologies. Excluding NF11 and NF12, which have anomalous TNNT2 values of 999,999,999, gave +0.101 (CI 0.047–0.155). This is a real difference in the submitted estimates but not necessarily in functional transporter. EF was unavailable and bulk composition and processing could differ. GSE141910 provided another check: SLC5A2 was **absent from the supplied SVA/voom matrix**, not a measured zero. In 166 dilated versus 166 donor LVs the SLC5A1 and NPPB differences again had opposite signs (adjusted coefficients −0.925 and +2.059). These are supporting cardiomyopathy cohorts, not additional EF-defined replications. [Models and control genes](../analysis/logs/heart.txt)

**Splicing adjudicates the low signal.** In recount3’s independent processing of the *same* 64 GSE116250 libraries (SRP151309), I matched intron start, end, chromosome and strand exactly to Ensembl canonical transcripts ENST00000330498 and ENST00000266088. SLC5A2 had **two canonical junction counts in total**, one each in two failing samples (any support 2/50 vs 0/14, Fisher P=1); only 2/13 junctions were represented. SLC5A1 had 33,443 counts, 12/14 junctions and support in all 64 samples. Of the deduplicated, exactly matched SLC5A2 exon intervals available (exons 2–13), 96.6% of summed base coverage came from exon 13, which overlaps the opposite-strand RUSF1 locus; exons 2 and 3 had none. Coverage there cannot by itself assign transcript origin. In GTEx v10, all 13 SLC5A2 canonical junctions had nonzero median read counts in cortex (44–330); all had zero medians in LV and atrial appendage. Thus a small disease-associated RNA estimate does not give convincing evidence of full-length myocardial SGLT2. Rare cells or condition-specific protein would require direct validation in failing tissue, for example unique-peptide detection plus spatial localization. [Junction counts](../analysis/logs/splicing.txt) · [Exon coverage](../analysis/logs/exons.txt)

### Human genetics: renal phenotype versus HFrEF susceptibility

I queried ClinVar by gene and retained 358 unique single-gene SLC5A2 records. Of 231 carrying the submitted trait “Familial renal glucosuria,” 26 were both predicted disruptive (frameshift, nonsense or splice donor/acceptor) and classified pathogenic or likely pathogenic; seven of those had multiple submitters with criteria and no conflict. Examples include c.412del and p.Tyr256Ter. A separate missense record, p.Lys321Arg (VCV003580320), maps to a sugar contact below. This is convergence on renal glucose handling, not proof that this substitution changes dapagliflozin affinity. These are ascertained variant reports, not an unbiased carrier cohort or 231 independent patients. There were no HF trait labels in this subset; that cannot establish protection or safety. [Variant audit](../analysis/tables/clinvar.tsv)

I used the GWAS Catalog as a file locator and computed regional statistics from the **harmonised variant rows** (BGZF range extraction via the tabix linear index, checked for flanking coverage). Ensembl GRCh38 SLC5A2 spans chr16:31,483,002–31,490,860. The main HFrEF dataset, GCST90654628, combines European and East Asian samples (metadata: 23,749 cases and 456,520 controls; per-variant N here 473,279). These are disease associations, not treatment response. I used supplied effect-allele betas and SEs without assuming the betas are hazard ratios.

| Phenotype and file | Gene body: variants; minimum P | Body ±100 kb: variants; minimum P | Body ±500 kb: variants; minimum P |
|---|---:|---:|---:|
| HFrEF GCST90654628 | 4; 0.292 | 325; 0.139 | 879; 0.00574 |
| Japanese HFrEF GCST90668010 | 4; 0.194 | 456; 6.54×10⁻⁵ | 1,751; 4.16×10⁻⁵ |
| Preserved-EF HF GCST90654629 | 4; 0.287 | 325; 0.0853 | 885; 0.00493 |
| Quantitative LVEF GCST90797572 | 48; 0.00380 | 1,774; 0.000331 | 8,148; 9.59×10⁻⁵ |

In the primary scan none of the four gene-body variants was in a canonical exon. The strongest, rs9934336 A vs G, had β=−0.0126 (SE 0.0120; 95% CI −0.0361 to 0.0109). A normal approximation at two-sided 5×10⁻⁸ and 80% power would need |β|≈0.076 at this SE. The strongest wider hit failed even within-window Bonferroni (0.05/879≈5.7×10⁻⁵). The same pipeline readily recovered intragenic signals at cardiac comparators BAG3 (rs7095308, P=2.38×10⁻¹⁶) and TTN (rs17076, P=4.02×10⁻¹³); the SLC5A1 body minimum was 0.167. These controls check retrieval and phenotype sensitivity, not equal power across genes.

The Japanese scan deserves qualification: rs141687073, 88,116 bases beyond the gene (effect T, frequency 0.0147), passes correction for that 100-kb flank analysis alone (adjusted P=0.0298). The wider lead rs28767806 misses correction there (adjusted P=0.0729) and has renal SLC5A2 eQTL P=0.821. Neither variant appeared in the main regional file. Multiple windows and phenotypes were explored, and the Japanese sample overlaps the meta-analysis. This is a regional lead for follow-up, not replication or gene assignment. Preserved-EF HF and LVEF are different outcomes. The main common-variant analysis cannot test a burden of rare damaging alleles. [All region results](../analysis/tables/region.tsv)

**Can renal expression instrument inhibition?** I extracted all SLC5A2 kidney-cortex cis statistics in the ±500 kb window from eQTL Catalogue QTD000261 (GTEx, 73 samples), collapsing rsID aliases with identical alleles and statistics (1,818 rows → 1,752 variants). The lead, rs11863026 T vs C, β=−0.301, SE=0.0771, P=0.000251, missed the conservative 2.85×10⁻⁵ regional threshold; in HFrEF β=+0.0035, SE=0.0101, P=0.727. In GTEx v10 dynamic data (103 cortex samples), the corresponding normalized effect was −0.164, P=0.0567, t²=3.74. For rs9934336 my unadjusted regression on the returned genotypes and normalized expression gave P=0.00885; the GTEx dynamic eQTL model gave P=0.185, t²=1.78. None of the four gene-body variants had portal t² above 2. These GTEx analyses may reuse donors. The discrepancy cautions against selecting a proxy by unadjusted significance.

As a sensitivity analysis I matched build, reference and alternate alleles, retaining 676 shared nonpalindromic SNVs. I computed Wakefield approximate Bayes factors from β/SE and enumerated no, one, distinct or shared causal signals (at most one per trait). With per-variant single-trait priors 10⁻⁴ each, shared 10⁻⁵ and expression/disease prior SDs 0.15/0.20, posterior weights were 0.851 neither, 0.142 expression only, 0.0058 disease only, 0.0010 distinct and 0.0011 shared. Across the tested effect priors and shared priors 10⁻⁶–10⁻⁴, shared weight stayed below 0.031. **This is a low-information result**, not strong evidence for two different causal variants. Weak signals, incomplete overlap, different ancestry/LD and the single-signal assumption limit colocalization. There is no credible instrument here for a causal MR estimate; lowering expression over a lifetime also need not mimic blocking transport in established HF. [Aligned data](../analysis/tables/harmonized.tsv) · [Calculations](../analysis/logs/genetics.txt)

### Drug effects and the kidney-to-heart hypothesis

I used ClinicalTrials.gov structured arm measurements, not narrative conclusions or published effect estimates. For **[NCT03036124](https://clinicaltrials.gov/api/v2/studies/NCT03036124?fields=ResultsSection)**, randomized and masked, LVEF ≤40%, the primary composite was cardiovascular death, HF hospitalization or urgent HF visit. With dapagliflozin 10 mg daily, 386/2,373 (16.27%) versus 502/2,371 (21.17%) on placebo had an event. My crude risk ratio was **0.768** (log-scale 95% CI 0.681–0.866); risk difference **−4.91 percentage points** (independent-binomial 95% CI −7.12 to −2.69; Fisher P=1.55×10⁻⁵). Excluding urgent visits gave RR 0.771. These are aggregate proportions over reported follow-up up to 27.8 months, not censoring-adjusted hazards or common-time survival estimates. The renal composite (28 vs 39, RR 0.717, CI 0.443–1.162) neither demonstrates nor excludes renal mediation.

Three separate comparisons help distinguish a plausible route from a demonstrated one:

- **Kidney perturbation:** in randomized [NCT02582840](https://clinicaltrials.gov/api/v2/studies/NCT02582840?fields=ResultsSection), type 1 diabetes on insulin, day-7 change in urinary glucose was +101.28 vs −6.16 g/24 h on 10 mg vs placebo (14 per arm). Difference +107.44, Welch 95% CI 87.29–127.59 from group SDs. This matches the predicted direction of impaired glucose reclamation; it does not identify a transporter by itself or measure HFrEF physiology.
- **Circulatory perturbation:** in [NCT04730947](https://clinicaltrials.gov/api/v2/studies/NCT04730947?fields=ResultsSection), dapagliflozin vs placebo (21 vs 16 analyzed), 24-week mean change differences were −285 mL plasma volume (Welch CI −509 to −61) and −6.2 mmHg exercise wedge pressure (−11.56 to −0.84); total blood volume was less certain (−260 mL, −574 to +54). Exploratory, unadjusted for multiplicity, and **preserved EF**: relevant to unloading, not a demonstration in HFrEF.
- **Related compound:** I independently matched empagliflozin’s SDF to 7VSI ligand 7R3 (InChIKey `OBWASQILIWPZMG-QZMOQZSNSA-N`); its sugar site overlaps 8HEZ. In randomized LVEF ≤40% [NCT03057977](https://clinicaltrials.gov/api/v2/studies/NCT03057977?fields=ResultsSection), the first CV death or HF hospitalization rate was 15.77 vs 21.00 per 100 patient-years, a calculated rate ratio of 0.751. This is independent clinical convergence with another SGLT2 binder. The related chemical scaffolds could share other activities, so the comparison does not isolate SGLT2. [Trial calculations](../analysis/logs/trials.txt)

The mechanistic prediction is that reduced proximal Na⁺/glucose uptake leaves more glucose and initially more salt in tubular fluid. Osmotic water loss and altered distal salt delivery could lower congestion and ventricular filling pressures or change filtration through tubuloglomerular feedback. Compensatory distal reabsorption could blunt sustained sodium loss. Changes in renal oxygen demand, erythropoiesis, vascular load or systemic substrate supply from liver/adipose tissue could also affect the failing heart. These latter routes are hypotheses; neither renal flux, ketone use nor mediation was measured in the HFrEF event comparison. A direct myocardial effect through another protein, including possible SGLT1 activity, remains possible. High SLC5A1 RNA alone does not establish a functional cardiac transporter.

## 2. Target–drug evidence

### Identity and map support

I enumerated deposited human structures using PDBe sequence mappings for [P31639](https://www.ebi.ac.uk/pdbe/api/mappings/best_structures/P31639) and [P13866](https://www.ebi.ac.uk/pdbe/api/mappings/best_structures/P13866), then inspected atomic models and nonpolymer components. In **[8HEZ](https://files.rcsb.org/download/8HEZ.cif)** (cryo-EM, global 2.8 Å, FSC 0.143), all 582 resolved chain-A residues match human SGLT2 at author residue numbers. The 28 heavy atoms of **A:LE6 802** form C₂₁H₂₅ClO₆. I rebuilt the molecule from [CCD bonds](https://files.rcsb.org/ligands/download/LE6.cif) and assigned stereochemistry from the deposited coordinates with RDKit. Its isomeric SMILES and full InChIKey `JVHXJTBJCFBINQ-ADAARDCZSA-N` match [PubChem CID 9887712](https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/9887712/SDF). The similar 8HG7 ligand LFL instead gives C₂₁H₂₅ClO₅S and a different key. The nearest chain-B atom is 18.30 Å away. This is a ligand modeled directly in SGLT2, not placement by docking or an interface with the partner.

![Fitted LE6 projected onto each deposited experimental half-map](../analysis/figures/density.png)

*Independent particle splits of the same experiment. Blue: maximum density through a 5.4 Å slab in the ligand’s principal-axis frame, including surrounding protein; sugar to the left. Fitted atoms: carbon navy, oxygen orange, chlorine green. The three-dimensional test below avoids relying on projection.*

I read [EMD-34705](https://ftp.ebi.ac.uk/pub/databases/emdb/structures/EMD-34705/) with its map axes, origin and 1.10667 Å grid. For the 344 voxels within 2.5 Å of a ligand atom but ≥2.2 Å from protein, I correlated density with summed atomic-number-weighted Gaussian kernels at ligand atoms (σ=1 Å). The processed-map Pearson r was **0.843**, versus median 0.094 and maximum 0.637 for 2,000 random rigid rotations around the same centroid in a fixed mask. Native r was 0.799–0.852 over σ=0.8–1.2 Å. On the two deposited half-maps r was **0.896 and 0.907** (best rotations 0.751 and 0.730); both sugar and distal tail had r>0.93 in each half when partitioned by nearest ligand atom. All 24 transverse 1 Å translations reduced mean processed-map atom density. [Map calculations](../analysis/logs/density.txt) · [Half-map calculations](../analysis/logs/halves.txt)

These are pose checks, not independent binding experiments or P values. The mask favors the fitted location; many rotations clash, and the model has seen the reconstruction. The processed map is heavily masked, so global density SDs are not noise significance. Chlorine is the weakest sampled ligand atom and has the highest ligand B (99.64 Å²); its exact placement is less secure. The map supports the overall chemical pose, not unique chemical identification from density alone. Model occupancies of 1 do not quantify solution affinity, kinetics or target occupancy in patients.

### Pocket and conformation from geometry

I aligned structures by least-squares fitting corresponding transmembrane Cα atoms, using UniProt topology to label helices TM0–13 and orient the membrane normal from cytosol to outside. After aligning 7YNJ, its **methyl α-D-glucopyranoside** centroid lies 1.06 Å from the dapagliflozin sugar centroid and each of the 11 sugar heavy atoms lies within 1.5 Å of a ligand atom there. The corresponding centroid distance for fluorosugar A1EFW in 9KKQ is 0.78 Å. This supports an **orthosteric sugar pocket**, with chlorophenyl and benzyl/ethoxy group centroids respectively 3.59 and 7.92 Å farther toward extracellular solvent. The aglycone occupies the outward vestibule. Steric competition with substrate and obstruction of gate closure are plausible; transport kinetics are not measured by this overlay.

I removed nonprotein atoms and searched for the widest connected path on each side from within 2.5 Å of the sugar center to planes 16 Å away, within a 10 Å radius cylinder. I subtracted element-specific van der Waals radii, then binary-searched probe radius using face-connected voxels. This asks which way the **protein** opens, not whether a second solute can pass the bound drug.

| Human model | Extracellular / cytoplasmic bottleneck radius (Å), 0.4 Å grid | Interpretation |
|---|---:|---|
| 8HEZ, LE6 | **1.99 / 0.66** | Outward-open, inner gate shut |
| 7VSI, 7R3 | 2.12 / 0.85 | Similar outward geometry |
| 7YNJ, sugar | 1.02 / 0.74 | Constricted on both sides |
| 7YNK, apo | 0.88 / 1.59 | Reversed opening |
| 9KMN, fluorosugar | 0.49 / 1.50 | Inward-accessible |
| 7WMV, SGLT1 with 1YI | 2.07 / 0.87 | State-matched paralog comparator |

At 0.6 Å grid spacing 8HEZ remained asymmetric (1.85 / 0.55 Å). The absolute widths depend on axis, probe, missing atoms and side-chain rotamers; the direction and comparator reversal are more persuasive than exact radii. This is a captured state, not a measurement of how long it persists. [State comparisons](../analysis/logs/states.txt)

### Contact audit

The primary definition is any protein–ligand heavy-atom separation ≤4.0 Å in 8HEZ. There are **20 residues** (13 at 3.5 Å; 23 at 4.5 Å). Below I group each by its nearest ligand atom. Some touch more than one fragment. Distances are coordinate calculations in Å, not experimental precision estimates.

| Nearest part | SGLT2 residues and minimum distance |
|---|---|
| Glucosyl | N75 2.80, H80 2.87, F98 3.31, E99 3.05, A102 3.51, V286 3.43, S287 2.68, Y290 3.82, W291 3.24, K321 3.14, Q457 2.64 |
| Chlorophenyl | G79 3.29 and V157 3.50, both to Cl; the ring also approaches H80, E99, F453 and Q457 |
| Benzyl/ethoxy | G83 3.59, L84 3.67, T87 3.45, V95 3.91, F453 3.52, D454 3.43, Y526 3.66 |

This spans TM1, 2, 3, 6, 7, 10 and 12 and the T87 loop. N/O pairs ≤3.5 Å give the following **candidate** polar network, using LE6 atom names:

| Ligand O | Protein atom (distance, Å) |
|---|---|
| O5 | N75 ND2 (2.80), H80 NE2 (2.87), E99 OE2 (3.05), K321 NZ (3.14) |
| O3 | F98 backbone O (3.31), K321 NZ (3.30), W291 NE1 (3.36) |
| O4 | S287 OG (2.68), W291 NE1 (3.24) |
| O6; O2 | Q457 OE1 (2.64); Q457 NE2 (3.36) |
| O1, distal ether | T87 OG1 (3.45) |

Hydrogens, protonation and alternative geometries are unresolved; not every close pair can necessarily hydrogen-bond simultaneously. D454 approaches a carbon (C14), not a direct polar pair by this rule. Modeled HOH902 could bridge O6 (2.49 Å) to S460 OG (2.65 Å). Na803 is 9.95 Å from the closest ligand atom; it sits near backbone O of A73, I76 and A389 and side-chain O of S392/S393 (2.14–2.46 Å), not directly coordinated by the drug. [All atom pairs through 6 Å](../analysis/tables/contacts.tsv) · [Identity, distances and controls](../analysis/logs/structure.txt)

### Selectivity against human SGLT1

A global P31639–P13866 alignment (BLOSUM62, gap open 10, extension 0.5) gives 402 identities over 653 residue pairs, but **16/20 immediate contacts are identical**. I verified all 602 resolved chain-A residues in 7WMV against P13866. Its actual ligand is **1YI, not dapagliflozin**. After fitting the 44 corresponding Cα atoms within 8 Å of LE6 in 8HEZ (RMSD 0.922 Å), I transferred the experimental LE6 pose into ligand-stripped 7WMV. The following SGLT1 distances are **predictions**, compared with observed SGLT2 model distances to the same fragment.

| SGLT2 → SGLT1 | Å, SGLT2 → transferred SGLT1 | Interpretation to test |
|---|---:|---|
| V95 → I98 | 3.91 → 2.80 | Bulkier Ile crowds the terminal ethoxy carbon. |
| V157 → A160 | 3.50 → 4.62 | Smaller Ala leaves less packing against the chlorophenyl group; Cl uncertainty matters. |
| V286 → L286 | 3.43 → 3.73 | Different shape by the sugar hydroxymethyl group, no obligatory clash. |
| S287 → T287 | 2.68 → 3.00 | Added methyl near the sugar, but a polar contact remains feasible. |

At 4.5 Å L283→M283 and S460→T460 enter, near the sugar and possible water network; G288→L288 is farther away (5.67 Å to the nearest SGLT2 atom). The I98 and A160 trends persist using all TM or only conserved pocket Cα atoms. The strongest steric differences suggest ways SGLT2 could be favored, but do **not** establish the sign or size of a net free-energy difference.

As a falsification check, 11/11 sugar and 9/10 benzyl/ethoxy atoms in the transferred pose lie within 1.5 Å of some native 1YI atom. Only two atom pairs fall below 2.5 Å, both at conserved N78/H83; a restrained rigid displacement of 0.21 Å RMS removes both. The same procedure also finds a short contact in another SGLT2 structure (7VSI). In contrast, using the sugar-bound states 7YNI and 7YNJ gives 39 and 43 short pairs respectively: an apparent clash can reflect conformation rather than paralog specificity. [Alignment](../analysis/tables/alignment.txt) · [Pose-transfer sensitivity](../analysis/tables/transfers.tsv)

I found no usable primary paired concentration–response measurements in the [assay provenance screen](../analysis/logs/assay_sources.txt); I excluded curated activity imports. **No measured SGLT1 exclusion, fold selectivity, IC₅₀, Kᵢ or Kd follows from this analysis.** The missing experiment is matched human SGLT2 and SGLT1 uptake or current curves versus free dapagliflozin concentration, with surface-expression and partner controls, matched sodium/voltage, glucose relative to each transporter’s Km, vehicle and vector-only backgrounds, and replicate uncertainty. Reciprocal pocket substitutions with basal transport retained could test the proposed determinants. Direct equilibrium binding or competition under matched states would address affinity separately from functional selectivity.

## What would close the chain?

A strong discriminating result would be loss of drug-induced renal flux changes **and** cardiac benefit in established reduced-EF disease with a kidney-specific, drug-resistant but transport-competent SGLT2, with preserved drug exposure and restoration by wild-type rescue. A complementary human test would link validated functional alleles or target engagement to renal physiology and prospectively measured HFrEF events, with adequate carrier numbers and controls for neighboring genes and pleiotropy. Without such evidence, renal SGLT2 inhibition is a well-supported candidate explanation, not a proven necessary or exclusive mediator. The direct molecular observation and randomized drug effect stand independently.

## Reproduction and data trail

The [download log](../analysis/logs/urls.tsv) includes exploratory requests as well as direct data URLs, sizes and byte ranges. See [SHA-256 hashes](../analysis/logs/input_sha256.txt) for the retained source set. Primary inputs are under `/app/data/raw/`; extracted tables, logs and figures are under `/app/analysis/`. With the [recorded Python packages](../analysis/requirements.txt), run `python /app/analysis/replay.py` on the local files, or use `--fetch` to retrieve missing inputs. Releases behind rolling URLs may change. The scripts use deposited experimental coordinates, not paper interpretations, and trial arm measurements, not registry analysis estimates. The reported intervals are 95%; nominal tests are exploratory except where a correction is stated.

- Expression: [GTEx and HPA](../analysis/tissue.py), [GEO sample matching and models](../analysis/heart.py), [recount3 junctions and exons](../analysis/splicing.py).
- Genetics: [GWAS range extraction](../analysis/region.py), [kidney eQTL extraction](../analysis/kidney.py), [regional statistics, colocalization and ClinVar](../analysis/genetics.py). Trial calculations: [arm contrasts](../analysis/trials.py).
- Molecular: [identity and contacts](../analysis/structure.py), [map](../analysis/mapfit.py), [half-maps](../analysis/halves.py), [accessibility](../analysis/state.py), [paralog comparison](../analysis/paralog.py), [figures](../analysis/plots.py).
