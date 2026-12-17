# Plasma kallikrein in hereditary angioedema and its engagement by lanadelumab

**Disease–target.** In C1 inhibitor (C1-INH) hereditary angioedema, types I and II, the evidence strongly supports KLKB1 as a causal contributor to attacks and a target for prevention. The strongest evidence is **independent convergence of controlled human perturbations**. An oligonucleotide complementary to KLKB1 lowered the measured precursor, kininogen cleavage and attack frequency. A sequence-verified antibody that physically occupies the protease cleft also reduced attacks. The genetics implicate regulation of this system but do **not** establish KLKB1 as the inherited cause. The data do not support extending this conclusion to every form of angioedema.

**Target–drug.** There is **direct structural measurement** of lanadelumab Fab bound to the human plasma kallikrein catalytic domain. The binding surface, pocket occupancy and overlap with a bound peptide strongly support steric blockade. **Selectivity remains a prediction.** Some homologues lose specific polar contacts, but the central pocket is widely conserved. I cannot assign a fold selectivity, affinity or kinetic inhibition constant from these data.

## 1. Which part of the disease mechanism is specific to KLKB1?

### Human genetic evidence points to the pathway

I retrieved variation records from NCBI ClinVar using gene queries for hereditary angioedema (HAE), expanded the search to angioedema and C1 inhibitor deficiency terms across the principal cases and comparators, and added a separate KLKB1 deficiency search. I parsed the archived XML for 713 variation identifiers (VCVs) and 1,168 germline condition records (RCVs). I required a single gene and a single condition explicitly naming hereditary angioedema in either word order or hereditary C1 esterase inhibitor deficiency. I excluded 147 matching RCVs with more than one condition, including records combining HAE and plasminogen deficiency. A variant counted once per gene if **any qualifying RCV** met the specified threshold. The preliminary variation-wide search counts in the archive are unsuitable for this purpose.

| Gene and phenotype | Distinct variants | Pathogenic or likely pathogenic (P/LP) | P/LP with criteria | P/LP with agreeing multiple submitters or higher review |
|---|---:|---:|---:|---:|
| SERPING1, HAE | 365 | 280 | 231 | 11 |
| F12, HAE | 53 | 5 | 3 | 1 |
| KNG1, HAE | 5 | 2 | 0 | 0 |
| PLG, HAE | 11 | 3 | 2 | 0 |
| KLKB1, HAE | 0 | 0 | 0 | 0 |
| F11, F2, F7, F9, F10, HAE (each) | 0 | 0 | 0 | 0 |
| KLKB1, prekallikrein deficiency | 21 | 13 | 10 | 3 |

These are submissions about variants, with ascertainment and review biases. They give no denominator of people tested. The zeros cannot exclude risk modifiers. As a check independent of the P/LP label, I filtered individual submissions for an explicit HAE name, germline or inherited origin and an affected sample. Examples include SERPING1 Asn272fs and Arg466His and F12 Thr328Lys (SCV007670430, SCV007664770, SCV007664773). All three came from the same submitting organization. The F12 submission even uses a types I/II label, so I would not infer genotype-specific penetrance or subtype from those observations.

I mapped the variants onto human precursor sequences and structural data.

* **SERPING1.** Of the 280 P/LP variants, 132 explicitly name a frameshift or termination in the protein title. Arg466His/Cys/Ser/Gly replace the arginine at the annotated reactive bond `ISVAR|TLLVF` (P05155). In 8W18, Arg466 alone makes 58 heavy-atom pairs within 4 Å of the C1s chain, which has Ala in place of Ser632. This demonstrates why a reactive-loop defect can implicate protease control while leaving the effector ambiguous. C1s is a concrete alternative partner.
* **F12.** Thr328Lys (RCV000001228) and Thr328Arg (RCV000001229) replace an annotated O-glycosylation site in `KPQPT|TRTPP` with a basic residue. This could change susceptibility to cleavage. The substitutions are upstream of the `R372|V373` chain boundary. Neither their activation rate nor gain of function follows from this mapping. The Lys record has concordant criteria-based submissions, the Arg record lacks criteria.
* **KNG1 and PLG.** KNG1 Met379Lys falls immediately before Lys380, next to the encoded kinin. Its HAE assertion and Pro574Ala both lack criteria. PLG Lys330Glu has a single criteria-based HAE submission. This heterogeneity leaves alternative routes to edema open. The genetic evidence is strongest for SERPING1.
* **KLKB1.** Trp402fs (RCV002467395) and Gln536Ter (RCV005365694) disrupt the coding region before catalytic Ser578 and are linked to prekallikrein deficiency. These records show that disruptive alleles are captured. They do not tell us whether carriers with a pathogenic SERPING1 allele have fewer attacks. That requires joint genotypes and longitudinal phenotypes or informative segregation.

### What the protease and substrate data establish

The proposed sequence is loss of C1-INH restraint, activation of the FXII–prekallikrein system, cleavage of high-molecular-weight kininogen (HMWK), release of bradykinin and B2 receptor signaling leading to swelling. The individual arrows have different support.

1. The processed chain boundaries in UniProt give `KTSTR|IVGGT` for KLKB1 (P03952, Arg390), `KIKPR|IVGGT` for FXI and `NNLTR|IVGGQ` for FX. A basic activation site and a trypsin-like domain do little to discriminate the effector. The observed KLKB1–Fab construct starts at Ile391.
2. In PDB 7QOX, the KLKB1 apple domains contact a KNG1 fragment. Chains B/D give 138 heavy-atom pairs within 4 Å, including contacts at KNG1 586 and 609. In the matched FXI control 7QOT, A/C give 108 pairs, including KNG1 590 and 608. Other copies also contact the peptide. These are **measured recruitment surfaces** far from the kinin segment. Different amounts of resolved peptide preclude ranking affinities by contact count. Recruitment alone cannot identify the enzyme releasing the kinin.
3. From P01042, cutting at `K380|R381` and `R389|S390` gives exactly `RPPGFSPFR`. Cutting one position earlier at `M379|K380` would retain the extra Lys of lysyl-bradykinin. This distinction matters because a generic kallikrein site annotation includes 379–380. In 7F2O the chain D sequence exactly equals the nine-residue product and all its residues contact human B2 receptor chain R within 4 Å (137 atom pairs, 24 receptor residues). This verifies product identity and receptor binding geometry. It does not measure peptide generation or vascular permeability in HAE.

I also tested the FXII branch with an independent intervention. The registered garadacimab sequences (GSRS 32W6AJL0DY) match the 234 heavy and 215 light residues of the 8R8D Fab construct. The antigen matches 242 residues of the human F12 segment beginning at 373, with C486S in the aligned region. A/H/L gives 199 contacting atom pairs within 4 Å. In randomized, masked C1-INH HAE trial [NCT04656418](https://clinicaltrials.gov/study/NCT04656418), monthly means were 0.27 on garadacimab (39 people) and 2.01 on placebo (24). My difference was −1.74 attacks/month, approximate 95% CI −2.34 to −1.14. FXII is therefore a plausible additional point of intervention. These data cannot order FXII and KLKB1 by themselves or demonstrate reciprocal activation.

### A controlled human test that distinguishes KLKB1 from FXI

I reverse-complemented the 20 bases of registered donidalorsen (GSRS ZD4D8M32TL) and searched every ungapped 20-base window in the selected human RefSeq mRNAs. There was one perfect KLKB1 hit, NM_000892.5 bases 1030–1049 (one-based). The closest alternative was F11 with six mismatches. F2, F7, F9, F10, F12, PLG, KNG1, SERPING1, PRSS1, PLAT and PROC each had at least seven. This supports the intended molecular perturbation independently of the antibody. The screen covers selected transcripts and ignores nucleotide chemistry, secondary structure and unintended partial matches elsewhere.

I used only randomized Part A of [NCT04030598](https://clinicaltrials.gov/study/NCT04030598), which enrolled HAE I/II. I took arm sizes, means and SDs from the registry outcome tables for attacks, prekallikrein and cleaved HMWK (cHMWK). I computed differences and approximate two-sided 95% Welch intervals with variance `SD₁²/n₁ + SD₀²/n₀` and Satterthwaite degrees of freedom, using each visit’s denominators.

| Measure | Placebo mean (n) | Donidalorsen 80 mg mean (n) | Active minus placebo (95% CI) |
|---|---:|---:|---:|
| Prekallikrein, week 9, mg/L | 95.467 (6) | 37.676 (14) | −57.79 (−82.71, −32.87) |
| Prekallikrein, week 17, mg/L | 98.600 (6) | 37.795 (13) | −60.81 (−99.87, −21.74) |
| cHMWK, week 9, % | 5.62 (6) | 2.07 (14) | −3.55 pp (−6.95, −0.15) |
| cHMWK, week 17, % | 7.00 (6) | 2.35 (13) | −4.65 pp (−9.19, −0.11) |
| Attacks per 28 days, weeks 1–17 | 2.21 (6) | 0.23 (14) | −1.98 (−3.61, −0.35) |

The precursor endpoint is called activity in the register but reported in mg/L. It cannot be interpreted as an enzymatic rate. The cHMWK differences are percentage points. Small samples, skewed counts, missing visits and multiple correlated endpoints make these intervals exploratory. Repeated visits are not independent replications. The coordinated changes support a KLKB1-dependent contribution to kininogen cleavage in patients. The means cannot establish individual mediation, identify the cut sites or quantify free bradykinin.

There were two further tests in HAE I/II.

* **Replication with the oligonucleotide.** In randomized [NCT05139810](https://clinicaltrials.gov/study/NCT05139810), adjusted monthly attack means over weeks 1–25 were 2.26 with pooled placebo and 0.44 and 1.02 with 80 mg every four or eight weeks, respectively. My ratios were 0.195 and 0.451. For an inference independent of the fitted rate model, I enumerated all integer counts consistent with the one-decimal attack-free percentages at weeks 5–25. The only solutions were 2/22, 24/45 and 8/23. Two-sided Fisher tests against placebo, Bonferroni corrected for the two schedules, gave **p = 0.000893** and **p = 0.141**. The less frequent schedule is inconclusive on this binary endpoint.
* **Different molecule and mechanism.** In randomized, masked [NCT02586805](https://clinicaltrials.gov/study/NCT02586805), the outcome arms explicitly identify lanadelumab as DX-2930. I divided each arm's adjusted mean by the placebo mean. The rate estimates below come from the registry's fitted model. I did not refit person-level counts or use registered comparisons. Shared placebo and unavailable model covariance preclude treating these contrasts as independent.

| Regimen | n | Investigator-confirmed attacks per four weeks, days 0–182 (arm 95% CI) | Ratio to placebo | Moderate/severe ratio |
|---|---:|---:|---:|---:|
| Placebo | 41 | 1.967 (1.640–2.358) | 1 | 1 |
| 150 mg every four weeks | 28 | 0.480 (0.313–0.735) | 0.244 | 0.295 |
| 300 mg every four weeks | 29 | 0.526 (0.358–0.771) | 0.267 | 0.267 |
| 300 mg every two weeks | 27 | 0.257 (0.145–0.458) | 0.131 | 0.166 |

The two monthly regimens do not give a monotonic dose response. An additional uncontrolled HAE I/II cohort, [NCT04070326](https://clinicaltrials.gov/study/NCT04070326), offers weaker pharmacodynamic support. Mean cHMWK in the older pediatric group was 45.64% at baseline (n = 16) and 19.43% at day 392 (n = 14). This is an unpaired comparison with attrition and no placebo.

**Boundary of inference.** In [NCT04206605](https://clinicaltrials.gov/study/NCT04206605), a broader randomized population with nonhistaminergic angioedema and normal C1-INH, mean attacks/month were 2.17 with lanadelumab (50) and 1.63 with placebo (27). My unadjusted difference was +0.54 (Welch 95% CI −0.24 to +1.32). Day 182 cHMWK differed by −2.69 points (−11.73 to +6.35). There is no clear benefit in these summaries. This cohort cannot resolve a particular genetically defined normal-C1-INH subtype.

**Causal reading.** Randomization supports an effect of each assigned intervention on attacks. Their molecular specificity, independent modes of intervention and concordant substrate readout make KLKB1 a much stronger explanation than a shared coagulation motif. They do not establish exclusive dependence on KLKB1. I lack matched human plasma depletion and add-back data measuring site-resolved kininogen products and bradykinin when KLKB1, FXI or another protease is selectively removed, as well as direct flux measurements for the C1-INH and FXII steps.

## 2. Does lanadelumab physically engage and block human KLKB1?

### Identity and measured interface

I compared the [GSRS lanadelumab](https://gsrs.ncats.nih.gov/api/v1/substances/search?q=LANADELUMAB) protein subunits (UNII 2372V1TKXK) with PDB SEQRES. Every heavy chain in [4OGY](https://files.rcsb.org/download/4OGY.pdb), [4OGX](https://files.rcsb.org/download/4OGX.pdb) and unbound 4PUB matches the first 225 of the registered 451 residues exactly. Every light chain matches all 213 residues. This identifies the paratope independently of the development code. The antigen matches 237/241 residues of human P03952 positions 391–631. Engineered N396E, N453E, N494E and C503S are each more than 16 Å from the Fab in all copies. The experimental claim covers a processed catalytic-domain construct with a Fab. Full-length native enzyme, intact IgG, glycans and the precursor state could affect binding.

I used author chain IDs, KLKB1 precursor numbering and sequential Fab numbering throughout. I extracted model 1 standard protein residues, excluded water, heteroatoms, H/D and zero occupancy atoms, and used Bio.PDB's selected alternate conformer. Contacts are distinct atom or residue pairs with any heavy atoms ≤4.0 Å apart. I checked the pairing within 4OGY. A–HL and B–MN give 182 and 137 pairs versus 2 and 0 for the exchanged Fabs. 4OGX and 4OGY have different crystal lattices. I treated the crystal forms as repeat views of one molecular system.

| X-ray complex | Resolution, R-free | Atom pairs / residue pairs | KLKB1 / heavy / light contacting residues | Buried area, Å² |
|---|---|---:|---:|---:|
| 4OGY A–HL | 2.10 Å, 0.221 | 182 / 53 | 34 / 14 / 7 | 1,213 |
| 4OGY B–MN | 2.10 Å, 0.221 | 137 / 40 | 23 / 7 / 8 | 833 |
| 4OGX A–HL | 2.40 Å, 0.236 | 169 / 55 | 32 / 12 / 7 | 1,178 |

Area is half the sum of solvent-accessible area lost by the separated antigen and Fab on complex formation, keeping their conformations fixed (Shrake–Rupley, 1.4 Å probe, 600 points/atom). Doubling the sampling gave 1,210 Å² for 4OGY A–HL. Its footprint expands from 19 to 34 to 41 antigen residues at 3.5, 4 and 5 Å. The two A–HL epitopes have Jaccard similarity 0.886 at 4 Å. B–MN has less peripheral contact, particularly around the first heavy loop.

**The recurring epitope** comprises the following 22 KLKB1 residues within 4 Å in every copy.

`H434 Y475 S478 E479 G480 D483 E527 K528 D554 Y555 D572 A573 C574 K575 S597 W598 G599 E600 G601 C602 R604 G609`

**The recurring paratope** comprises heavy `I101 G102 V103 P104 R105 R106 E108` and light `Y49 K50 T53 L54 E55 S56 G57`. The full 4OGY A–HL interface also includes heavy `E1 G26 F27 T28 F29 H31 D107`. The heavy CDR3 loop, operationally the segment between Cys96 and Trp112, makes 99/182 atom contacts in that copy and buries about 625 Å² on the antibody. Light-chain interactions include KLKB1 Glu527 OE1 to light Gly57 N (2.82 Å) and Arg604 NH1 to light Leu54 O (2.89 Å). The [complete atom table](../analysis/results/interface.tsv) includes distances through 5 Å. These are proximity measurements. Energetic hot spots would require perturbation.

### Why the pose predicts inhibition

The human active-site annotations and the independent KLKB1 structure 5F8T map His434, Asp483 and Ser578 to protease positions His57, Asp102 and Ser195, and Asp572 to the S1 specificity-pocket Asp189. Three observations distinguish a cleft blocker from a remote surface binder.

1. **The antibody inserts a basic side chain into S1.** In 4OGY A–HL, heavy Arg106 NH1/NH2 are 2.74/2.81 Å from Asp572 OD2/OD1, consistent with a bidentate ion pair. The nearest corresponding distances in B–MN and 4OGX are 2.88 and 2.77 Å. Heavy Arg105 approaches catalytic Asp483 at 2.93, 2.91 and 3.33 Å in the same order. The wwPDB validation files give local real-space density correlations of 0.966, 0.892 and 0.957 for Arg106. The nearest Fab atom to Ser578 is 3.90, 6.16 and 3.68 Å away. Direct contact with the nucleophile is variable and unnecessary for occupancy of its access path.
2. **An independently observed peptide cannot occupy the same space.** I paired catalytic domains by sequence, least-squares fitted Cα atoms, iteratively excluded distances ≥2 Å and transformed the bound ligand with its protein. For 5F8T into 4OGY A, 228 retained Cα atoms fit at 0.512 Å RMSD. Of 79 standard peptide heavy atoms, 52 fall within 2 Å of a Fab atom, an impossible simultaneous overlap. The corresponding counts are 29 and 54 for B–MN and 4OGX. Separately, the experimentally positioned benzamidine in 2ANW contacts Asp189 and six of its nine heavy atoms overlap the Fab within 2 Å in every overlay. This is a geometric control using crystallized ligands. No docking scores enter the analysis. Neither probe is native HMWK.
3. **Pocket mimicry need not put a peptide bond into a cleavage pose.** I used the FXIa–ecotin complex 1XX9 as a homologous protein control. In that crystal, ecotin Arg84 contacts Asp189 at 2.97 Å and its carbonyl carbon lies 2.72 Å from Ser195 Oγ. After fitting FXIa onto 4OGY A (221 Cα, 0.663 Å RMSD), the two Arg guanidinium centers (CZ atoms) are just 0.60 Å apart. The transferred ecotin carbonyl is 2.89 Å from KLKB1 Ser578 Oγ, whereas the antibody Arg106 carbonyl is 8.59 Å away. The nearest Fab backbone carbonyl carbon is 6.65 Å from that oxygen in this copy. This supports a nonproductive, substrate-excluding pose. The free Fab 4PUB lacks coordinates for heavy residues 102–105, so an exact induced-fit trajectory cannot be reconstructed.

The geometry strongly favors active-site occlusion. It cannot tell whether inhibition follows a purely competitive kinetic model, whether the antibody is ever cleaved, or how much activity is lost in solution. Those observations would require substrate-dependent initial rates with and without antibody, alongside binding and cleavage measurements.

### How discriminating is this interface?

I globally aligned each human UniProt peptidase S1 domain to KLKB1 391–626 with BLOSUM62, gap open −10 and extension −0.5. I counted a gap as a nonmatch. The table counts identical residues at the 34 positions in 4OGY A–HL, and at the 22-position shared core. The weighted percentage is the fraction of the 34 positions' total KLKB1 surface burial contributed by identical sites. I also superposed each experimental protease domain onto KLKB1, holding the observed Fab still. The last column counts protease residues with **any heavy atom** closer than 2 Å to the Fab. Ligands were removed. These rigid substitutions test compatibility of one pose without predicting a relaxed complex or free energy.

| Human comparator | Same of 34 | Same of 22 | Burial-weighted identity | Projected clash residues (PDB) |
|---|---:|---:|---:|---|
| KLKB1 | 34 | 22 | 100% | 0 in the three Fab copies, 1–4 in 2ANW, 2ANY, 5F8T, 6T7P and 6O1G |
| FXIa | 22 | 15 | 56% | 6–7 (1ZHM, 1ZHR, 1XX9 A/B) |
| FXIIa | 15 | 12 | 28% | 2 (6B74, 6B77) |
| Thrombin | 22 | 17 | 52% | 14 (1PPB) |
| FVIIa | 20 | 12 | 42% | 2 (1DAN) |
| FIXa | 17 | 12 | 39% | 6 (1RFN) |
| FXa | 18 | 15 | 47% | 4 (1HCG, 1FJS) |
| Tissue kallikrein KLK1 | 14 | 10 | 31% | 9–12 (1SPJ, 8YGY) |
| Plasmin domain | 14 | 11 | 29% | 3 (1BML, catalytic Ser replaced by Ala) |
| Trypsin PRSS1 | 15 | 11 | 25% | 1 (1TRN) |

![Contact recurrence and sequence conservation across human proteases](footprint.png)

The figure shows the union of all 36 contacting positions. The catalytic triad and the pocket Asp are identical across all 13 comparator sequences. Even the epitope as a whole is not exceptionally divergent from FXI. FXI matches 161/236 positions in the domain and 22/34 in the footprint. **Specificity is more plausible at particular peripheral side chains.** KLKB1 Glu527 and Arg604 contact light-chain backbone atoms in all copies. Their FXI equivalents Leu524 and Gln601 lack the corresponding charges. KLKB1 Asp554 contacts light Lys50 in B–MN and maps to Gly551 in FXI. These are testable candidates for differential recognition. The salt bridge to S1 alone cannot explain discrimination.

Using just the backbone of the triad and pocket Asp for the fit still gives 6–7 clashes for FXIa and 13 for thrombin. However, in one 1XX9 copy none of the FXIa clashes involve a protease backbone atom. Side-chain rearrangement could relieve them. FXIIa, FXa and PRSS1 fall within the alternate KLKB1 range. The data therefore support a structural hypothesis of preference, especially against some homologues, with **no demonstrated exclusion of cross-reactivity**. Needed measurements are matched binding and initial-rate inhibition curves for lanadelumab against native active KLKB1, prekallikrein for binding, and active human comparator enzymes, with activity controls, an irrelevant IgG and stated detection limits. I cannot infer selectivity for active enzyme over zymogen from the processed construct alone.

## Data and verification

The [replay script](../analysis/replay.py) verifies the [input hashes](../analysis/inputs.sha256) and regenerates the analyses from the saved files using `python /app/analysis/replay.py`. Data are frozen in `analysis/raw`. The source scripts contain the retrieval URLs, queries and accessions. Inputs include NCBI E-utilities ClinVar XML and RefSeq FASTA, UniProt sequences and positional features, NCATS GSRS molecular subunits, ClinicalTrials.gov API v2 arm data, RCSB coordinate files and wwPDB validation XML. Registry arm summaries are aggregate data. The adjusted means are already fitted estimates. They receive less evidentiary weight than measured arm counts, SDs and sequence or coordinate comparisons.

| What to audit | Outputs under `analysis/results` |
|---|---|
| Phenotype filters, variants and affected submissions | [genetics](../analysis/results/genetics.txt), [condition records](../analysis/results/conditions.tsv), [affected submissions](../analysis/results/affected.tsv) |
| Transcript controls, trial inputs and recalculations | [clinical](../analysis/results/clinical.txt), [additional controls](../analysis/results/checkpoints.txt) |
| Identity, cascade structures, distances, surface area and peptide fit | [structure log](../analysis/results/structure.txt), [protein inhibitor and polar contacts](../analysis/results/crosscheck.txt) |
| Alignment maps and sensitivity of rigid projections | [selectivity log](../analysis/results/selectivity.txt), [buried areas](../analysis/results/buried.json) |

**Source handling.** I requested the primary citation title as part of an RCSB metadata query. That exposed a proposed mechanism before the coordinate analysis. A broad dataset search also returned bibliographic titles. I did not open the papers or use their conclusions as evidence. The contact tables, steric tests, sequence checks and analysis of trial arms above are independently calculated. In particular, the structural data do not substantiate a claim of measured biochemical specificity.
