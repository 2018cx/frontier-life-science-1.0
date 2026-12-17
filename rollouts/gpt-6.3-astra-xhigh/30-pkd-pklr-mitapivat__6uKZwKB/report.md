# PKLR, inherited red-cell pyruvate kinase deficiency and mitapivat

**Disease → target: strong causal evidence.** Red cells contain the long PKLR product. Affected people have multiple distinct homozygous germline lesions, including premature stops and disruption of a substrate-contact residue. This fits predominantly recessive loss of functional enzyme. A variant mentioned in a deficiency submission is not necessarily causal.

**Drug → target: strong direct binding evidence; activation is a more qualified inference.** Mitapivat's chemical graph matches a ligand resolved at an interface between subunits of the long PKLR construct. Its site is separate from the phosphoenolpyruvate (PEP) site. Exposed red cells accumulate ATP and randomized blood measurements generally shift in the direction expected for increased glycolytic PK function. The data analyzed here do **not** directly measure isolated PK-R turnover with and without drug. They favor a positive allosteric effect but cannot, alone, establish its kinetic mechanism.

## 1. Which enzyme is in the cells?

I reconstructed the minus-strand coding sequences from [UCSC hg38](https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chr1;start=155289000;end=155302000) and [Ensembl PKLR exons](https://rest.ensembl.org/lookup/symbol/homo_sapiens/PKLR?expand=1;content-type=application/json). ENST00000342741 and ENST00000392414 translate exactly to [UniProt P30613 and P30613-2](https://rest.uniprot.org/uniprotkb/search?query=accession:P30613&format=fasta&includeIsoform=true), respectively. The proteins have 574 and 543 residues with a common 541-residue tail. They use different first exons. I use **R numbering** for the longer protein throughout. A peptide from the shared core alone cannot assign the isoform.

I therefore remapped measured peptide sequences in PRIDE **PXD062723**, `txt.zip → txt/peptides.txt` ([file inventory](https://www.ebi.ac.uk/pride/ws/archive/v2/projects/PXD062723/files?pageSize=100)). I removed reverse hits and flagged contaminants, required posterior error probability ≤0.01 and at least one tandem spectrum, and treated Leu and Ile as indistinguishable. I compared both PKLR sequences against all three retrieved [P14618 PKM sequences](https://rest.uniprot.org/uniprotkb/search?query=accession:P14618&format=fasta&includeIsoform=true). Of 23,017 peptide rows, 15,672 passed. Two discriminated R from L and all tested M forms: `SIQENISSLQLR` (2–13, 30 MS/MS counts) and `SILIGAPGGPAGYLR` (26–40, 13). These are peptide identifications, not a new search of the raw spectra.

| Sample labels | Direct MS/MS for ≥1 R-specific peptide | Both peptides | Other PKLR peptides shared by R and L, excluding M, per sample |
|---|---:|---:|---:|
| Bone marrow reticulocytes | 4/4 | 3/4 | 22–24 |
| Circulating reticulocytes | 6/6 | 6/6 | 18–20 |
| Circulating erythrocytes | 3/4 | 1/4 | 13–15 |

I excluded identifications transferred by matching between runs from these counts. One erythrocyte sample lacked direct R-specific spectra; another had two M-specific peptides. No L-specific peptide passed, but the very short distinctive L sequence makes absence weak evidence. The experiment supports R in erythroid cells, not absolute purity or exclusivity. As a cross-check, GTEx v8 median transcript TPM for R/L was 0/19.245 in liver and only 0.01/0.03 in whole blood. Bulk blood RNA alone would be a poor basis for this assignment. See [peptide counts](../analysis/tables/peptide_counts.tsv) and [peptide-level data](../analysis/tables/pk_peptides.tsv).

## 2. What links PKLR disruption to inherited deficiency?

I searched ClinVar separately by phenotype (`C0340968`, deficiency of pyruvate kinase, including the red-cell synonym) and by `PKLR[gene]`, then parsed the union of the VCV XML records. I linked the disease mapping **by clinical assertion ID** to that submission's sample status, origin, explicit zygosity counts, present findings and family fields. I did not infer disease from a pathogenicity label, use literature-only cases as affected observations, or propagate one laboratory's phenotype to every submission for an allele. I applied GRCh38 reference/alternate alleles to the spliced sequence, checked reference bases and translated the result; “splice” means within the two intronic bases at an exon edge, not experimentally verified mis-splicing.

Of 155 phenotype-search variation IDs, 144 mapped to PKLR alone, 10 included HCN3 and PKLR, and one mapped to NTRK1 (1518878). The last and all the dual-gene hits had unknown affected status in the relevant submissions. This concentration is informative about the records but **not an unbiased genome-wide test**: referral, panel design and diagnostic coding may already depend on PKLR. The stronger evidence is in the actual genotypes and findings.

There were 71 affected PKLR submissions from 26 submitters covering 61 distinct variants: 45 missense, 7 stop, 2 frameshift, 4 splice-edge, 1 in-frame and 2 other noncoding/boundary variants. Explicit zygosity was homozygous in 9, compound heterozygous in 3, single heterozygous in 6 and unspecified in 53. Counts are submissions or distinct alleles, **not** independent patients or families. I did not equate an allele count of two with a homozygous patient or assume that two SCVs from the same laboratory were phased partners.

All nine homozygous records reported germline origin and anemia; seven specifically reported hemolytic anemia. Seven were from one submitter. The following are the complete affected homozygous set, with independent gnomAD v4.1 exome PASS allele counts matched by position, REF and ALT. A dash means no exact PASS match, not established absence.

| R change reconstructed | ClinVar submission | gnomAD alternate / called alleles |
|---|---|---:|
| L76P | SCV002572727 | 1 / 1,461,676 |
| V151M | SCV002572800 | — |
| R270* | SCV002572687 | 2 / 1,461,828 |
| S286F | SCV006333330 | — |
| D339 frameshift, stop at 340 | SCV002521465 | — |
| D339N | SCV002521600 | 5 / 1,461,792 |
| M377V | SCV007539361 | 2 / 1,461,874 |
| N393S | SCV002521021 | 8 / 1,461,892 |
| W525* | SCV002521741 | — |

None of the five matched variants had a gnomAD homozygote. This is compatible with rarity, not by itself evidence for selection against homozygotes. The two distinct lesions at Asp339 are particularly informative. Both submissions report chronic hemolytic anemia and reticulocytosis. In the PEP-bound structure 6NN4, the homologous wild-type Asp lies **2.32 Å** from PEP at closest approach. D339N removes a carboxylate; the frameshift changes that codon and stops at the next one. R270* would remove 7 of 10 positions within 4 Å of PEP and all 17 observed fructose bisphosphate (FBP) contact positions. W525* would retain the PEP contacts but remove 11 of the 17 FBP contacts. These are sequence/geometry predictions conditional on translation, not direct measurements of mutant activity, abundance or RNA decay. The reference structure is an L construct with D499N, so I do not use its substituted position (R532 equivalent) to infer a native side-chain interaction.

**Phenotype and segregation check.** Five affected submissions specifically recorded reduced red-cell PK level. For example, [VCV 3068716](https://www.ncbi.nlm.nih.gov/clinvar/variation/3068716/) SCV004812913 has inherited V473M, one family with segregation recorded, congenital hemolytic anemia, reticulocytosis, jaundice, reduced red-cell PK and an autosomal recessive finding. It lacks explicit zygosity and a quantitative assay. Two other low-PK submissions (R486W and T384M) have very similar findings and may represent the same case. The low-PK findings and homozygote series are complementary, not paired enzyme measurements on those nine people. S2L is in the R-specific first exon and was reported affected, but has no explicit zygosity or detailed findings; the first-exon stop L23* has unknown status. The isoform assignment rests primarily on the peptide data.

**Controls and contrary observations.** I read the local interval of the [gnomAD exome VCF](https://gnomad-public-us-east-1.s3.amazonaws.com/release/4.1/vcf/exomes/gnomad.exomes.v4.1.sites.chr1.vcf.bgz) using its tabix index. Comparing distinct coding SNVs within the same gene, affected submissions had 52 protein-changing and 0 synonymous variants versus 687 and 341 among PASS population SNVs excluding exact case variants (two-sided Fisher P = 1.85 × 10⁻⁹). Restricting population variants to AC/AN < 0.0001 gave 680 and 329 (P = 3.48 × 10⁻⁹). Expanding to all phenotype-tagged coding SNVs, including unknown status, gave 90 and 12 versus 654 and 329 (odds ratio 3.77). These tests measure **variant reporting patterns**, not person-level risk: selective reporting of nonsynonymous findings can produce enrichment, and gnomAD is neither ancestry matched nor disease free.

There is real counterevidence to attributing every report to the listed allele. Intronic c.375+10G>T occurred in an affected submission yet had frequency 0.01827 and 283 population homozygotes. R486W had 7 population homozygotes, 6 affected and 4 explicitly unaffected SCVs; R510Q had 2 affected and 2 unaffected SCVs. With incomplete second-allele and phenotype data these do not by themselves refute recessive disease. Single-heterozygote observations, including c.694+43C>T with reduced PK, do not demonstrate dominance. The combination of unrelated molecular lesions, homozygosity, affected erythroid phenotypes, segregation information and structural disruption supports causal loss of function much more than a gene tag does. Penetrance, exact phase and individual missense effects remain unresolved. [SCV evidence](../analysis/tables/observations.tsv) · [variant calls](../analysis/tables/variants.tsv) · [population controls](../analysis/tables/pop_coding.tsv)

## 3. Does mitapivat physically bind the right protein?

**Identity check.** I obtained the [PubChem name-to-structure record](https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/mitapivat/property/CanonicalSMILES,IsomericSMILES,InChIKey,MolecularFormula/JSON) (CID 59634741), enumerated 79 [PDBe P30613-mapped structures](https://www.ebi.ac.uk/pdbe/api/mappings/best_structures/P30613) and screened mmCIF chemical formulas. Six entries contained `WV2` with C24H26N4O3S. I built a molecule from the [CCD atom, charge and bond tables](https://files.rcsb.org/ligands/download/WV2.cif) with RDKit. Its canonical molecular graph and calculated InChIKey `XAYGBKHKBBXDAK-UHFFFAOYSA-N` match the PubChem parent exactly. Three other ligands from long-PKLR models, A1EVK, A1EVM and A1EU3, all failed the graph match. This verifies the ligand assignment at the chemical-record level independently of a structure title. The registry intervention fields also explicitly pair AG-348 with mitapivat.

**Protein check.** The deposited polymer sequences of [9WDO](https://files.rcsb.org/download/9WDO.cif.gz), 9WDQ, 9WDR and 9WDT match the 574-residue R sequence exactly. 9WDO is a human 2.57 Å cryo-EM model with four chains, each with 420 modeled residues; the observed identities agree with R, but residues 1–65 and 162–250 are absent in chain A. Thus the isoform-specific N terminus is in the construct sequence, **not resolved in the map**. 8XFD matches the 543-residue L sequence and 14CK is engineered (447 residues). Calling every PKLR-mapped structure an R experiment would be incorrect.

**Physical contacts and density.** In 9WDO I checked the names and elements of all 32 ligand heavy atoms per copy against the graph, measured Euclidean heavy-atom distances, and trilinearly sampled [EMD-65893](https://files.wwpdb.org/pub/emdb/structures/EMD-65893/map/emd_65893.map.gz) after subtracting the grid mean and dividing by its SD. The two ligand pairs span the A/C and B/D interfaces. Contacts persist at 3.5 Å on both chains of every copy. F69, L73, K354, I357, G358, D397, A431, V432, Y433, Q436, L437 and E440 occur within 4 Å for every copy. Nearest ligand–ligand separations within pairs are 3.62 and 3.55 Å.

| WV2 copy | Contact residues by chain, ≤4 Å | Nearest protein atom (Å) | Mean map z | Atoms >2 SD | Rotated-pose 95th percentile of mean z |
|---|---|---:|---:|---:|---:|
| A601 | A 10, C 6 | 3.06 | 3.69 | 23/32 | 2.02 |
| C601 | A 5, C 8 | 3.09 | 3.54 | 24/32 | 2.11 |
| D601 | B 9, D 4 | 3.00 | 3.76 | 23/32 | 2.04 |
| D602 | B 5, D 8 | 3.13 | 3.63 | 24/32 | 1.99 |

For each pose I drew 3,000 random rigid rotations around its centroid (seed 124), ignored points closer than 2.5 Å to protein to limit contamination and required ≥16 retained atoms. None of the retained rotations reached the fitted mean in 9WDO. As a site control, fitting shared pocket Cα atoms onto 9WEZ (another R construct with fructose bisphosphate but no modeled WV2) gave mean z about −0.07 at the transplanted A/C poses, while its own AFP ligand means were 14.15–14.61. Maps differ in scaling, masking and local order; z is a within-map diagnostic, **not a significance test**. Rotations are imperfect decoys and the models were fitted to the maps. Some atoms have weak support, so neither exact orientation of every group nor specific hydrogen bonds follow from these results.

The related maps EMD-65896/65900/65905 for 9WDQ/R/T also support interfacial WV2, with one, one and two modeled ligands per A/C pair, respectively. Their metadata link them to EMD-65893; 9WDO has C2 symmetry. I do not count these as independent replications or infer solution stoichiometry from refined occupancies. The 2.10 Å L crystal model 8XFD shows two WV2 copies contacting corresponding residues on adjacent chains. It corroborates a shared pocket and argues **against R-exclusive binding**. No selectivity over PKM or other proteins, affinity or residence time can be inferred. [Structure inventory](../analysis/tables/pdb_survey.tsv) · [contacts](../analysis/tables/contacts.tsv) · [map controls](../analysis/tables/maps.tsv)

**Site control.** I aligned each 6NN4 chain to each 9WDO subunit by least-squares fit of corresponding Cα atoms, accounting for the 31-residue offset in the shared tail. The fits used 399–406 sites (RMSD 1.42–1.48 Å). Minimum transferred PEP–WV2 distances were 17.36–17.75 Å, or 17.67–18.04 Å fitting only R positions 250–429. A second template, 2VGB with 2-phosphoglycolate, gave 17.30–17.51 Å. No PEP and WV2 4 Å contact positions overlapped. The nearest observed FBP–WV2 distance in 8XFD was 24.57 Å. These results disfavor simple occupation of the PEP or FBP site. Interfacial binding could change subunit coupling or stability, but a remote site by itself does not show activation, inhibition or even a rate change.

## 4. What direction of effect is supported?

As biochemical bookkeeping, the ATP-producing direction of [RHEA:18157](https://www.rhea-db.org/rhea/18157) is PEP + ADP + H⁺ → pyruvate + ATP. A rise in ATP and a drop in an upstream branch pool such as 2,3-diphosphoglycerate (2,3-DPG) are compatible with greater downstream use of glycolytic intermediates. DPG is not a PK substrate. Neither change is required at steady state: ATP consumption, branch flux, cell age and cell concentration can change too.

**Ex vivo perturbation.** I extracted only tabulated ATP measurements from [Figshare data file 63950532](https://ndownloader.figshare.com/files/63950532), tables S2 and S4, and calculated `100 × (treated mean / contemporaneous 0 μM mean − 1)`. At 2 h the contrasts were:

| AG-348 (µM) | 0.5 | 1 | 3 | 10 | 50 | 100 |
|---|---:|---:|---:|---:|---:|---:|
| Healthy red cells | +7.27% | +20.51% | +23.67% | +24.03% | +24.20% | +22.90% |
| β-thalassemia major red cells | +14.44% | +19.82% | +33.84% | +33.66% | +35.40% | +35.00% |

The signal rises and then broadly plateaus. All 47 parseable positive-dose, post-baseline contrasts across 2–12 h were positive; I excluded the malformed `88800715736` cell at 10 µM, 4 h in S2. Baseline means repeat across doses. These are summary cells, not independent replicates. I use ratios because absolute ATP calibration and replicate covariance are unclear. This is stronger than a clinical correlation for a red-cell effect, but the preparation contains many enzymes and neither source is a genetically PK-deficient sample.

**Contrary ex vivo data.** From [Figshare data file 66056750](https://ndownloader.figshare.com/files/66056750), page 3, I extracted vector marker centers, calibrated each y axis on its five numbered ticks, and grouped points by the DMSO and AG-348 x labels. Healthy red-cell DPG means were about 331 vs 371 µg/mL (7 points per condition); sickle red-cell means were 251 vs 258 (15 per condition). These shifts are small relative to within-group SDs of about 196–268 µg/mL and run **opposite** to a universal DPG-decrease prediction. Pairing is unavailable from the points; I did not assume independent donors or infer a significant increase.

**Randomized checks.** From ClinicalTrials.gov result JSON I extracted arm means, SDs and time-specific denominators, ignoring supplied comparative analyses. The common week-12 pre-dose comparison uses independent-arm Welch 95% intervals. Day 1 is the pre-exposure check. Both studies randomized mitapivat versus placebo in thalassemia, not inherited PK deficiency.

| Study, analyte (µg/mL) | Day 1 drug − placebo | Week 12 drug vs placebo (n) | Week 12 difference [95% CI] |
|---|---:|---|---:|
| [NCT04770753](https://clinicaltrials.gov/api/v2/studies/NCT04770753) ATP | −4.04 | 242.07 (91) vs 176.81 (47) | +65.26 [51.67, 78.85] |
| Same, DPG | +20.26 | 434.90 (91) vs 497.68 (47) | −62.78 [−101.17, −24.39] |
| [NCT04770779](https://clinicaltrials.gov/api/v2/studies/NCT04770779) ATP | −11.90 | 283.39 (135) vs 204.19 (64) | +79.20 [66.24, 92.16] |
| Same, DPG | +9.54 | 274.25 (134) vs 365.88 (65) | −91.63 [−112.62, −70.64] |

All five on-treatment pre-dose time points across these studies had higher ATP and lower DPG. The intervals are nominal cross-sectional comparisons, not paired changes; missing samples, transfusion and altered red-cell mass matter. **Data quality exception:** in NCT04770753 all five week-20 post-dose ATP rows reverse direction but exactly duplicate the DPG means, SDs and counts in both arms. I retained them in the output, excluded both sets of suspect rows from interpretation and did not try to guess the correct values.

![ATP response, randomized contrasts and contrasting DPG measurements](metabolites.png)

*B: NT and T denote non-transfusion-dependent and transfusion-dependent thalassemia. C: each point is a digitized marker; black lines are group means.*

In PK deficiency itself, [NCT02476916](https://clinicaltrials.gov/api/v2/studies/NCT02476916) is much less decisive: day-1 mean maximum changes in ATP were +16.50 and +20.67 µg/mL at 50 and 300 mg twice daily, but DPG maxima were also positive (+42.25 and +59.57). These small active-dose groups (4–7 measured participants), selection of maxima and lack of placebo preclude a clean direction test. [Ex vivo ATP](../analysis/tables/ex_vivo_ATP.tsv) · [DPG points](../analysis/tables/ex_vivo_DPG.tsv) · [registry arms](../analysis/tables/registry.tsv) · [all contrasts](../analysis/tables/contrasts.tsv)

## 5. How the links fit together

The disease and drug need not involve the same residues. For example, Asp339 is near PEP and 19.60 Å from drug; a full-length mutant might retain a drug pocket despite impaired catalysis. In contrast, terminating at R270 or frameshifting at D339 would remove 11 of 14 observed drug-contact positions. An activator requires residual protein capable of responding. K354 is a drug contact (3.17 Å), but the affected K354R submission only specifies single heterozygosity. Neither resistance nor rescue follows from that proximity. In an exploratory position-level control, only 1 of 35 resolved affected missense sites versus 8 of 257 nonoverlapping population missense sites lay within 4 Å of drug; widening to 6 Å gave 6/35 versus 10/257. The result is cutoff-sensitive, with multiple comparisons and reporting bias; there is no robust requirement for disease variants to line the pocket. [Per-position distances](../analysis/tables/site_distances.tsv)

A useful independent intervention check is [NCT03548220](https://clinicaltrials.gov/api/v2/studies/NCT03548220). Eligibility required at least two mutant PKLR alleles including a missense allele and excluded R479H homozygotes. This selection cannot prove the gene association. The randomized comparison can test benefit in the selected population. From the reported percentages and denominators, 16/40 treated versus 0/40 placebo participants sustained a ≥1.5 g/dL hemoglobin rise on at least two assessments at weeks 16, 20 and 24. I calculate a **40 percentage point difference** (Newcombe 95% CI 23.8–55.4 points; two-sided Fisher P = 4.66 × 10⁻⁶). Subtracting the reported arm-specific adjusted mean changes also gives +18.21 g/L hemoglobin, −26.26 µmol/L indirect bilirubin and −70.81 U/L LDH, consistent with less hemolysis. **24/40 treated participants did not meet the response threshold.** These data support benefit in a subset, not universal rescue, mediation solely through R, or efficacy in people with no functional protein.

Overall, a direct binder at a remote interface, red-cell ATP responses and benefit in a genetically selected deficiency point in the same direction: **positive modulation of residual PK-R is the best-supported explanation**. A simple model of net inhibition fits poorly. The missing decisive measurement is a matched series of initial pyruvate or ATP production rates with equal amounts of purified R, vehicle versus mitapivat, over PEP and ADP concentrations, with no-enzyme and assay-interference controls. Parallel mutant, L and M measurements and measurements of active protein over time would separate kinetic activation from stabilization and address selectivity. No binding constant, catalytic fold change, change in substrate affinity or tetramer stabilization is established here.

## Reproduction

[Run instructions](../analysis/README.md) · [input URL log](../analysis/tables/fetch.tsv) · [snapshot hashes](../analysis/tables/manifest.tsv). The analysis uses deposited measurements, sequences, individual submission fields, coordinates, density maps and arm-level data. The data tables and marker coordinates from the two Figshare files are inputs, not publication conclusions. The scripts and their saved outputs under `analysis/` specify all filters, fits and comparisons. Live archives can change.
