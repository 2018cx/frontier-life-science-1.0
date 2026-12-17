# EGFR dependence in lung adenocarcinoma and engagement by osimertinib

**EGFR mutations identify a group enriched for EGFR dependence. The distinction is not absolute.** In the strongest examples, an exon 19 deletion line and an L858R/T790M line lost fitness with multiple EGFR guides in two libraries, including after accounting for local copy number. A line without a called EGFR mutation also showed substantial dependence. The genetic screens perturb EGFR in established cancers. They do not establish that introducing either mutation alone creates this dependence.

**Osimertinib directly engages EGFR.** Diffraction data support binding to both L858R and wild-type kinase domains, with particularly strong evidence for a Cys797 adduct in L858R. Independent chemical proteomics supports competition for EGFR capture. Two drug screens show preferential activity in mutant lung adenocarcinoma cells. **The intrinsic biochemical preference for the mutants over wild type remains unquantified.** The cellular difference could arise even at equal occupancy if the mutant cells depend more on the receptor.

| Question | Strongest evidence here | Limit |
|---|---|---|
| Are the alleles relevant to human disease? | Recurrent somatic variants enriched in lung adenocarcinoma relative to squamous lung cancer | Association with histology |
| Does EGFR sustain fitness? | Controlled loss of function, with convergence across guide libraries and weaker RNA interference support | Few independent carriers, amplification and genetic background matter |
| Does an activating allele cause dependency? | L858R increases a signaling reporter in an allele perturbation assay. Genotype predicts dropout across lines | No matched allele replacement and rescue experiment measuring fitness |
| Does the drug physically engage EGFR? | Direct crystallography plus ligand-omission maps and lysate competition | Strongest for L858R and binding to wild type. No direct deletion-specific structure in the set examined |
| Is there selectivity? | Replicated cellular response difference and acute suppression of EGFR phosphorylation in a double-mutant line | No matched mutant versus wild-type occupancy or kinetic measurement |

## Human tumors and allele definitions

I downloaded individual EGFR variant records and sequenced sample IDs from the [cBioPortal data API](https://www.cbioportal.org/api) for `luad_tcga_pan_can_atlas_2018` and `lusc_tcga_pan_can_atlas_2018`. I counted each patient once, using the sequenced lists as denominators. The exon 19 hotspot definition was an in-frame deletion or deletion-insertion beginning at E746 or L747. I excluded more distal deletions from this definition. This comparison measures enrichment across lung cancer histologies. It cannot estimate risk in healthy people.

| Tumor cohort | Sequenced patients | L858R | Exon 19 hotspot | Either |
|---|---:|---:|---:|---:|
| Adenocarcinoma | 566 | 23 | 21 | 44 (7.77%) |
| Squamous | 484 | 0 | 1 | 1 (0.21%) |

The sample odds ratio for either was 40.7 (conditional exact 95% interval 6.87–1,647, two-sided Fisher P = 2.27 × 10⁻¹¹). The interval is wide because there was just one positive squamous tumor. All 44 adenocarcinoma calls had at least 9 alternate reads in tumor, zero in matched normal and at least 55 normal reference reads. Restricting the analysis to L858R and E746_A750del left 39 versus 1 (P = 6.64 × 10⁻¹⁰). These are filtered variant calls with read support. I did not re-call exomes or establish equal coverage of negative samples. [Patient calls](../analysis/tables/luad_sites.csv) · [Tests](../analysis/logs/tumor.txt)

I translated [ENST00000275493](https://rest.ensembl.org/sequence/id/ENST00000275493?type=cds&content-type=text/plain) and matched all 1,210 amino acids to [P00533](https://rest.uniprot.org/uniprotkb/P00533.fasta). Applying the two recurrent 15-base deletions, c.2235_2249del and c.2236_2250del, removed the same ELREA sequence starting at 746. c.2573T>G gave L858R and c.2369C>T gave T790M. [Translation checks](../analysis/logs/verify_calls.txt)

For the cell analyses, I joined [DepMap 24Q4](https://api.figshare.com/v2/articles/27993248) `Model.csv` to `OmicsSomaticMutations.csv` by ModelID. I required OncotreeCode LUAD, no engineered model flag and some somatic calls. I grouped exon 19 in-frame deletions and L858R, excluded other EGFR calls from the comparison, and used **WT** to mean no reported EGFR somatic call. This cannot rule out missed variants, copy gains or other mechanisms of receptor activation. Of 91 LUAD records, 6 eligible lines carried these alleles and 67 were comparators. The 6 carriers represent 5 patient IDs. PC-9 and PC-14 share one ID and PC-9 contributed no primary screen endpoint. Tests use a single observation per patient within assay. [Cohort](../analysis/tables/cohort.csv) · [Alleles and read counts](../analysis/tables/alleles.csv)

## Link 1 — Genetic dependence

I computed guide dropout from `AvanaRawReadcounts.csv` and `KYRawReadcounts.csv`. I used passing, includable, untreated 2D screens, passing sequences, uniquely aligned guides retained by the guide map, and a reference count of at least 30 in the matched plasmid batch. For each replicate I calculated log₂[(endpoint + 1)/(plasmid + 1)] and subtracted the median across nonessential control guides. I took the median over replicates for each guide, then across guides per gene. Missing counts stayed missing. There were no missing EGFR measurements in these subsets. The closest aligned EGFR guide start was over 23 kb from a qualifying carrier's called EGFR variants. These guides interrogate the gene, without distinguishing mutant and wild-type alleles.

Throughout, more negative guide scores mean less relative growth or survival. Comparisons use exact two-sided Mann–Whitney tests on lines unless specified. Shift estimates are the median of all mutant minus WT pairwise differences, with at least 95% intervals from inverting the exact rank test under a common shift model. That model is approximate given heterogeneous effects. Tests are nominal for a specified gene and drug. Subgroups, controls and genome ranks are exploratory, and overlapping screens share biological samples.

| Genetic readout | Mutant / WT lines | Mutant median | WT median | Shift [interval] | P |
|---|---:|---:|---:|---:|---:|
| Avana, day 21, 4 guides | 3 / 38 | −2.344 | −0.073 | −2.30 [−7.48, −1.61] | 0.0030 |
| Avana minus neighboring genes | 3 / 38 | −2.066 | 0.009 | −2.05 [−5.57, −0.24] | 0.0099 |
| KY, day 14, 5 guides | 2 / 13 | −3.633 | 0.014 | −3.69 [−4.34, −2.92] | 0.0190 |
| DepMap Chronos gene effect, separate scale | 3 / 42 | −1.480 | −0.186 | −1.29 [−2.67, 0.07] | 0.122 |

All four Avana guides in all eight mutant replicates, and all five KY guides in all six mutant replicates, gave negative centered values. Omitting any one guide preserved the direction. By mean mutant minus WT dropout, EGFR ranked first among 16,785 Avana and 16,694 KY genes with at least three mapped guides and complete gene scores. KY repeats the same PC-14 and NCI-H1975 backgrounds. The ranks describe specificity within these screens. They do not confer genome-wide significance. [Avana](../analysis/logs/Avana.txt) · [KY](../analysis/logs/KY.txt) · [Intervals and sensitivity checks](../analysis/logs/robustness.txt)

| Model | EGFR calls | Absolute copies | Avana | KY | Chronos | PRISM area | GDSC area |
|---|---|---:|---:|---:|---:|---:|---:|
| PC-14 | E746_A750del | 8 | −2.344 | −4.072 | −1.480 | 0.622 | 0.539 |
| HCC-827 | E746_A750del | 74.96 | −1.901 | — | −0.131 | 0.346 | 0.499 |
| HCC4006 | L747_E749del and A750P | 4 | — | — | — | 0.292 | — |
| NCI-H3255 | L858R | 53.68 | — | — | — | — | 0.579 |
| NCI-H1975 | L858R and T790M | 4 | −7.540 | −3.194 | −2.848 | 0.671 | 0.541 |
| NCI-H1666 | WT | 3 | −3.850 | — | −1.563 | — | 0.858 |

Dashes denote missing measurements. Co-calls are unphased. Drug areas are defined below. [All linked models](../analysis/tables/linked.csv)

![Individual guide and modeled gene effects alongside the two drug screens](../analysis/figures/lines.png)

**Controls change the interpretation.** Avana essential guides were more depleted in carriers (median −1.495 versus −0.924). Dividing each line's score by the magnitude of its essential control median still gave −1.567 versus −0.047 (P = 0.0021). Restriction to the same plasmid lot gave P = 0.0028. Excluding KRAS codon 12, 13, 61 or 146 mutants left 3 versus 19 and P = 0.0208. Among EGFR WT cells those KRAS mutants showed stronger dropout on targeting KRAS itself (−1.304 versus −0.303, P = 4.95 × 10⁻⁵). In the top quartile of EGFR expression, the Avana difference was less certain (2 versus 9, −2.123 versus −0.330, P = 0.145). Expression and genotype are difficult to separate in this small panel.

Multiple cuts in amplified DNA can reduce fitness independently of the gene product. I subtracted the within-line median gene effect for other genes targeted on chromosome 7 between 54.1 and 56.1 Mb. I also compared each gene to other loci within 0.51 copies of EGFR using `OmicsAbsoluteCNGene.csv`. In Avana only 2 of 203 matched genes in PC-14 and 26 of 6,182 in NCI-H1975 had stronger depletion. In HCC-827, **3 of just 4** matched genes were more depleted and no nonessential control matched. Its local residual was only −0.356. The released `CRISPRGeneEffect.csv` serves as a sensitivity check on the same underlying screens. It gives little support in HCC-827 and the overall comparison includes zero in its interval. Restricting to measured copy number ≤10 leaves a Chronos median of −2.164 versus −0.194 (2 versus 28, P = 0.0092). Copy number was missing in some lines. These restrictions cannot fully remove confounding. [Matched loci](../analysis/tables/matchedCN.csv) · [Subgroup analyses](../analysis/logs/integrate.txt)

**Allele-specific limits.** The two Avana deletion models alone differed from WT (−2.123 versus −0.073, P = 0.0308), but the HCC-827 ambiguity leaves PC-14 as the clearest genetic example. NCI-H1650, classified only as NSCLC and kept outside the primary analysis, also carries E746_A750del yet had weak Avana and KY effects (−0.494 and −0.197). NCI-H1666 shows why a categorical claim about WT fails. It had three copies, a local residual of −3.919 and strong Chronos depletion. The sole L858R CRISPR example also has T790M. Its Avana comparison alone gives P = 0.0513.

**Independent perturbations help separate the questions.** I used replicate-collapsed hairpin log fold changes from the [Achilles RNAi data](https://api.figshare.com/v2/articles/6025238), matched by CCLE name. Within each line I ranked uniquely mapped hairpins by depletion and took the median EGFR percentile. In the 98k library, L858R-only NCI-H3255 ranked third most depleted against 29 WT lines, with 13 of 19 hairpins below their respective WT medians. PC-14 ranked ninth against those comparators. In 55k batch 2, HCC-827 and NCI-H1975 ranked second and third respectively against 7 WT lines. The within-library rank tests were individually weak (P = 0.155 and 0.333). Enumerating 16,740 assignments preserving the number of carriers per library gave a doubled lower-tail P = 0.0315 for the sum of carrier percentiles. This modest support is independent of DNA cutting but still subject to variable knockdown and off-target effects. H3255 has very high EGFR copy number. [Hairpin results](../analysis/logs/rnai.txt)

For an allele perturbation I used only the individual WT-relative replicate measurements in MaveDB LABEL-seq sets `urn:mavedb:00001308-c-1`, `-d-1` and `-a-1` (baseline signaling, serum starvation and vehicle abundance). These are deposited barcode ratios. Raw counts were unavailable in the count tables. I averaged the three replicate ratios and compared them with synonymous EGFR variants. L858R gave 1.252 times WT for the phospho-ERK2 reporter at baseline and 3.213 under starvation (replicates 2.573, 3.989, 3.079). None of 426 synonymous variants reached the latter mean. The vehicle abundance readout was only 0.342 times WT. K745M gave 0.172 at baseline. This supports a signaling effect of L858R in the reporter system. It cannot establish lung cancer fitness dependence, and I found no E746_A750del measurement there. [Assay methods](../analysis/logs/label_expt_d.txt) · [Variant comparisons](../analysis/logs/tumor.txt)

To establish **creation of dependency by the allele**, the missing observation is a change in sensitivity to EGFR loss upon installing or reverting each allele in otherwise matched LUAD backgrounds. A convincing test would control EGFR dosage and expression, separate L858R from T790M, demonstrate equivalent target suppression and compare rescue by perturbation-resistant WT, mutant and kinase-inactive EGFR. Current evidence is strongest for maintenance of fitness in particular established models.

## Link 2 — Physical engagement and pharmacology

### Chemical identity, structures and diffraction evidence

I read the [PubChem osimertinib SDF](https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/osimertinib/SDF) (CID 71496458), rebuilt the [YY3 component](https://files.rcsb.org/ligands/download/YY3.cif) from element and bond tables, and obtained identical canonical graphs in RDKit. Both yielded C28H33N7O2 and `DUYJMQONPNNFPI-UHFFFAOYSA-N`, also the key derived from the PRISM treatment SMILES. The acrylamide maps to C9=C8–C7(=O)–N, with C9 the terminal carbon. I also checked the saturated graph Q6K. Restoring just the C32–C31 double bond recovers the parent graph. Q6K alone is chemically ambiguous, so I treat its linked forms as supporting adduct models and do not assign unlinked Q6K to the drug.

I examined the PDBe [YY3](https://www.ebi.ac.uk/pdbe/api/pdb/compound/in_pdb/yy3) and [Q6K](https://www.ebi.ac.uk/pdbe/api/pdb/compound/in_pdb/q6k) inventories, 10 and 7 entries respectively. I compared the aligned construct sequences to P00533, measured atom distances from RCSB mmCIF coordinates and independently checked the deposited connectivity. For example, [6JWL coordinates](https://files.rcsb.org/download/6JWL.cif) contain Arg858 and Cys797, with L858R the only substitution in residues 696–1022. The [4ZAU construct](https://files.rcsb.org/download/4ZAU.cif) matches that WT segment. No construct in either inventory provided a direct exon 19 deletion comparison.

I calculated a ligand-omission difference map from each [PDBe MTZ](https://www.ebi.ac.uk/pdbe/coordinates/files/6jwl_map.mtz). I deleted all copies of the tested component, calculated structure factors from the remaining model with Gemmi, retained positive observed FP at spacings ≤6 Å, and least-squares scaled calculated amplitudes to observed amplitudes in 20 equal-count resolution shells. I Fourier transformed the observed minus calculated amplitudes with omit-model phases and standardized the map by its grid standard deviation. I also sampled the supplied FWT/PHWT map. The omission check tests for unexplained density where the ligand was modeled. It retains possible model bias from the refined surroundings. Its σ values are descriptive, and neighboring atoms are correlated.

| PDB, chain A | Substitutions relative to reference | Resolution Å | 797 Sγ to C9 Å | Covalent record | Omit σ at C9 | Ligand atoms ≥3σ / 37 | Met793 backbone N to N4 Å |
|---|---|---:|---:|---|---:|---:|---:|
| 6JWL | L858R | 2.551 | 1.801 | yes | 4.02 | 24 | 3.09 |
| 4ZAU | WT | 2.800 | 3.350 | no | 0.33 | 24 | 3.04 |
| 6JXT | E865A, E866A, K867A | 2.307 | 1.801 | yes | 4.54 | 33 | 3.21 |
| 6JX0, ligand 1101 | T790M | 2.530 | 1.795 | yes | 6.05 | 30 | 2.88 |
| 6LUD | T790M, C797S, L858R, E865A, E866A, K867A | 2.050 | 4.164 **Oγ** | no | 1.50 | 27 | 2.93 |

![Omit maps in the plane of the reactive atoms](../analysis/figures/omit.png)

Contours start at +3σ in the plane through the modeled sulfur, C9 and C8. The dotted segment shows the measured separation. The sulfur was retained in the calculation. [All YY3 sites](../analysis/tables/structures.csv) · [Atomic density values](../analysis/tables/density.csv) · [Q6K checks](../analysis/tables/saturated.csv)

The L858R pose has a hinge contact, concentrated omit density over the ligand and a sulfur–carbon distance compatible with a thioether. The next closest same-chain cysteine sulfur to C9 is 11.37 Å away. The WT ligand core is also well supported, although its terminal carbon is poorly resolved. The essentially identical short distances in 6JWL and 6JXT may reflect refinement restraints. The data support covalent engagement in L858R without independently determining bond order or reaction rate. In 6JXT the activating mutations are absent yet the adduct geometry is present. The C797S-containing construct retains ligand density despite loss of the cysteine sulfur, but has multiple other substitutions. In 6JX0 two more ligand copies lie 31.31 and 41.50 Å from Cys797. Counting ligands or comparing crystal occupancy would give a misleading estimate of potency.

### Orthogonal engagement and early signaling

I extracted `combined/txt/peptides.txt` and run labels from the two osimertinib MaxQuant archives in [PRIDE PXD005336](https://www.ebi.ac.uk/pride/ws/archive/v2/projects/PXD005336/files). The assay preincubated lysates with compound for 45 minutes at 4 °C before kinase bead capture. I removed reverse hits, contaminants and peptides mapping to multiple proteins. I fixed the peptide set to those detected in vehicle and verified the P00533 peptide sequences against the reference. I summed recorded intensities by dose and divided by the vehicle sum. Non-detection contributes no recorded intensity and cannot establish zero binding.

| Lysate series | EGFR peptides in vehicle | 30 nM | 100 nM | 300 nM | 1,000 nM | Other proteins, median at 300 nM |
|---|---:|---:|---:|---:|---:|---:|
| `Osimertinib_txt` | 12 | 0.839 | 0.590 | 0.299 | 0.036 | 0.548 |
| `Osimertinib_inBT474_txt` | 28 | 0.836 | 0.244 | 0.045 | 0.005 | 0.799 |

At 300 nM all 8 and 9 still-detected EGFR peptides, respectively, decreased. Their median paired ratios were 0.390 and 0.094. In BT474, EGFR showed the largest reduction among 865 proteins with at least five vehicle peptides. MAPK1, CDK2 and SRC gave 0.899, 0.985 and 0.809. In the first series many proteins also fell, and the EGFR rank at 300 nM was only 217 of 738. This is dose-dependent competition evidence with substantial run variation, potential co-capture and few measurements per dose. It does not give an equilibrium dissociation constant. The lysates do not constitute matched EGFR genotypes. [Competition data](../analysis/tables/competition.csv) · [Protein controls](../analysis/logs/kino.txt)

I then analyzed [PXD020108](https://www.ebi.ac.uk/pride/ws/archive/v2/projects/PXD020108/files), using the parental H1975 light SILAC channel, DMSO versus 50 nM osimertinib for one hour. I matched the dated D1–D3 and A1–A3 phosphotyrosine experiments by design, excluding extra drug-only runs. I removed reverse and contaminant hits, required localization ≥0.75, posterior error probability <0.01, unambiguous row keys and positive intensity in all six runs. Two EGFR tyrosines passed. I scaled each run by the median of the 91 other complete sites and compared condition medians.

| P00533 site | Unscaled drug / vehicle | Scaled drug / vehicle | Rank by lowest scaled ratio among 93 sites |
|---|---:|---:|---:|
| Y1172 | 0.061 | 0.041 | 1 |
| Y1197 | 0.140 | 0.124 | 5 |

The other sites had a median ratio of 1.015. The parallel dated total-proteome triplicates gave 0.891 for the EGFR-led protein group after scaling to 4,405 other complete groups. The unscaled ratio was 1.527. Loss of receptor abundance alone is therefore an unlikely explanation for the phosphosite changes. The total protein groups include shared assignments, and treatment comparisons use separate runs. This measures acute signaling suppression in a double-mutant background. It cannot measure fractional occupancy or distinguish the two alleles. [Intensities and controls](../analysis/logs/phospho.txt)

### Mutant versus WT cellular response

I integrated relative signal by the trapezoid rule on log₁₀ dose and divided by the log-dose span. A smaller area means more growth inhibition or loss of viable-cell signal. I did not clip ratios above one, infer cell death or extrapolate half-maximal concentrations. Each comparison is within a screen because assays and dose ranges differ.

* **[PRISM 19Q4](https://api.figshare.com/v2/articles/9393293).** I used secondary raw median fluorescence, treatment IDs and STR-passing lines. Each well was divided by its median of ten control barcodes. I subtracted each line's plate-specific median vehicle log₂ signal from normalized log₂ signals. I required at least ten positive and ten vehicle wells, and a positive-minus-vehicle difference in means divided by the square root of summed variances ≤−2. I exponentiated the median log ratio at each of eight doses from approximately 0.00061 to 10 µM. I required at least two passing replicates per dose. All 42 primary lines had three in both runs. I used MTS010 as the primary screen following the data readme, with HTS002 as a technical comparison. The dose-level signal can drift, particularly in HTS002.
* **[GDSC2 release 8.5](https://cog.sanger.ac.uk/cancerrxgene/GDSC_release8.5/GDSC2_public_raw_data_27Oct23.csv).** I selected drug 1919 by [compound name](https://cog.sanger.ac.uk/cancerrxgene/GDSC_release8.5/screened_compounds_rel_8.5.csv) and joined by SangerModelID. For each model, barcode and scan I subtracted median blank `B` from each Glo measurement and divided by the corresponding blank-corrected median `NC-1`. I required seven concentrations (approximately 0.001 to 1 in the raw `CONC` field), at least ten negative controls, positive dynamic range and scaled negative-control median absolute deviation below 30% of that range. I took the median plate area per line. PC-14 contributed 34 plates but just one observation. Requiring the strongest-dose positive-control median below half of vehicle retained all four mutant lines and 49 WT lines, with the same complete separation.

| Screen | Mutant / WT | Median area, mutant / WT | Pairwise shift [interval] | P |
|---|---:|---:|---:|---:|
| PRISM MTS010 | 4 / 38 | 0.484 / 0.839 | −0.418 [−0.550, −0.186] | 3.57 × 10⁻⁵ |
| PRISM HTS002 | 4 / 38 | 0.572 / 1.122 | Technical comparison | 1.79 × 10⁻⁵ |
| GDSC2 | 4 / 50 | 0.540 / 0.957 | −0.415 [−0.479, −0.339] | 6.32 × 10⁻⁶ |

At 0.15625 µM PRISM MTS010 median relative signals were 0.292 versus 0.921. The largest mutant value was 0.510 and the smallest WT value 0.519, a narrow boundary. At 10 µM both groups had little remaining signal (0.014 versus 0.029). For the deletion lines alone the MTS010 median area was 0.346 (3 versus 38, P = 0.000188). NCI-H1975 was the least sensitive mutant by area at 0.671, slightly above WT NCI-H322 at 0.668. In GDSC both deletion lines and both L858R lines, including H3255 without a T790M call, fell below all WT lines. Each pair versus WT gave P = 0.00151. Among GDSC models with ≤10 measured copies, the difference remained (2 versus 39, P = 0.00244). In the highest expression quartile, 3 versus 10 gave P = 0.00699. The two platforms share three carrier models and collectively cover cell lines from five distinct patients with mutant tumors.

The difference did not extend to all drugs. MTS010 paclitaxel areas were 0.552 versus 0.524 (P = 0.664). Comparing within-line osimertinib minus paclitaxel areas yielded medians −0.087 versus 0.320 (P = 0.00216). HTS002 cisplatin and etoposide comparisons gave P = 0.788 and 0.307. These controls cannot exclude every difference in growth rate or drug exposure. [PRISM statistics](../analysis/tables/prism_stats.csv) · [Per-dose measurements](../analysis/tables/prism_doses.csv) · [GDSC results](../analysis/logs/gdsc.txt)

**Does the drug response track the genetic phenotype?** Across overlapping LUAD lines, more negative Avana EGFR scores accompanied smaller osimertinib areas (Spearman ρ = 0.646, n = 29 for PRISM and 0.526, n = 31 for GDSC). EGFR ranked second of 17,635 and 23rd of 17,636 complete gene profiles by positive correlation. In the WT subsets ρ was 0.528 and 0.370. This is cross-assay convergence, with exceptions. HCC-827 was drug-sensitive despite its weak corrected gene effect. NCI-H1666 showed strong genetic depletion but a GDSC area of 0.858. Correlation cannot establish that every drug effect is mediated by EGFR.

### What remains unresolved

The cellular preference is strong in the lines tested. The structural comparison does not give a mutant-to-WT potency ratio. Different crystal environments, protein substitutions, exposure times and refinement restraints preclude using distances or occupancy fields for that purpose. The missing measurement is a common concentration and time series on equivalently prepared WT, E746_A750del and L858R proteins, with L858R/T790M analyzed separately. Direct site occupancy by adduct mass spectrometry and matched inhibition progress curves at controlled ATP would allow comparison of reversible recognition and covalent inactivation efficiency (`k_inact/K_I`). A C797S control would test the covalent component. Matched intracellular occupancy, EGFR phosphorylation and fitness, together with rescue by a functional drug-insensitive allele, would separate preferential binding from unequal cellular dependence. The present data establish neither a clinical therapeutic window nor universal sparing of WT EGFR.

## Reproducibility

[Analysis instructions](../analysis/README.md) give the execution order. The [source manifest](../analysis/tables/files.csv) records direct URLs and verified MD5 hashes for the Figshare inputs. [Code](../analysis/) and [intermediate tables](../analysis/tables/) include guide and replicate effects, individual response curves, site-level intensities, and all analyzed ligand sites. The evidence comes from measurements and sequence or coordinate records. Published mechanistic annotations and fitted drug-response tables were not used to assign the result.
