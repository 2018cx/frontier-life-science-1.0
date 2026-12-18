# ACLY, LDL/ASCVD, and bempedoic acid: an evidence reconstruction

## Conclusions

**Disease to ACLY: the LDL link is supported as a genetic prediction, but a clean causal link to ASCVD is not.** Human blood expression has a strong cis-eQTL signal, and three linkage-disequilibrium-separated eQTL variants predict higher LDL cholesterol when they predict higher ACLY transcript abundance. The coronary-disease estimates are imprecise, change direction between instruments, and fail a specificity control: every one of the 376 FDR-significant ACLY eQTL associations in the source file also strongly regulates at least one neighboring gene at FDR significance. The data therefore support association/prediction and make ACLY biologically credible, but do not isolate ACLY as the causal mediator in the liver or establish an ACLY-to-ASCVD causal effect.

**Drug to ACLY: direct engagement is not established by these data.** Bempedoic acid is a dicarboxylic acid and cannot acquire the structure of a CoA thioester without metabolic activation. The active-form hypothesis, modeled as bempedoic-CoA, is chemically concrete and tissue expression makes liver activation plausible, because SLC27A2 mRNA is much richer in liver than in skeletal muscle or arteries while ACLY is expressed in all of them. These are predictions, not a measured conversion. No bempedoic acid or bempedoic-CoA ligand occurs among the 36 human-ACLY PDB entries I inventoried. A restrained alignment into a cryo-EM ACLY substrate site did not produce a clean passive fit in the substrate pose. Most importantly, no direct recombinant-ACLY binding or concentration-response measurement was reconstructed here. The target-drug link is therefore mechanistic plausibility, not measured engagement.

## Data and processing

I downloaded the GTEx v8 per-tissue gene TPM matrices for liver, skeletal muscle, whole blood, coronary and aortic artery, and subcutaneous and visceral adipose tissue, then calculated each sample's median, quartiles, range, and fraction above zero for `ACLY` and `SLC27A2` (`gtex_expression_summary.json`; generator commands retained in the trajectory). Values below are sample-level TPM medians:

| Tissue | n | ACLY | SLC27A2 |
|---|---:|---:|---:|
| Liver | 226 | 12.945 | 87.18 |
| Skeletal muscle | 803 | 10.75 | 0.0149 |
| Whole blood | 755 | 17.36 | 0.5053 |
| Coronary artery | 240 | 53.235 | 0.11985 |
| Aorta | 432 | 58.48 | 0.1308 |

ACLY is detected in every sample in each tissue. SLC27A2 has a 5,851-fold higher liver median than skeletal-muscle median, 727-fold higher than coronary artery, and 667-fold higher than aorta. This tests mRNA abundance only. It neither proves SLC27A2 protein activity nor shows that SLC27A2 is necessary or sufficient for conversion.

For the human genetic link I used the eQTLGen FDR-significant blood cis-eQTL file, whose fields include sample count, effect allele, standardised Z statistic, and gene annotation. The ACLY extract has 376 associations in 31,524–31,644 people. Its lead is rs34200091 (assessed allele A, Z=-17.9642, P=3.70e-72). I converted Z to a per-allele expression estimate with beta=Z/sqrt(N); the corresponding first-stage F values are approximately Z squared (about 322, 40, and 39 for the three genome-wide-significant variants retained below). Exposure is consequently on an approximate transcript-SD scale.

I obtained regional LDL associations from the GLGC 2021 non-Finnish European summary statistics (`LDL_INV_EUR...` in the ancestry-specific directory; GRCh37) and coronary outcomes from FinnGen release 12 `I9_CHD` and `I9_MI_STRICT` summary statistics (GRCh38). Tabix region queries retained variants matching the eQTL IDs or coordinates. Effects were oriented to the eQTL assessed allele after checking alleles, including complements; ambiguous allele matches were excluded. This gave 371 LDL matches and 359 FinnGen matches.

To remove shared genetic signal I used 1,000 Genomes phase 3 European genotypes (503 samples), matched 374 of the 376 ACLY eQTLs by GRCh37 position/allele, and retained variants with |r|<0.2 against all previously selected variants. Three independent variants also passed P<5e-8:

| Variant | GRCh37 position | Assessed allele | eQTL Z | eQTL P | Other FDR genes in source file |
|---|---:|---|---:|---:|---|
| rs34200091 | 40,014,216 | A | -17.9642 | 3.70e-72 | 7 |
| rs11870406 | 40,105,688 | T | -6.3346 | 2.38e-10 | 1 |
| rs7209507 | 40,027,651 | A | 6.2523 | 4.05e-10 | 7 |

Their absolute pairwise correlations were 0.190, 0.160, and 0.085. These variants have strong first-stage associations, but the last column is a specificity failure rather than a minor sensitivity: the source file only retains FDR-significant eQTLs, and a scan of all such rows found **zero** ACLY variants associated only with ACLY. At the lead, NT5C3B has Z=97.25 and CNP Z=-15.55; the source file also links several other nearby genes. Thus the instruments are locus instruments in substantial part, not clean ACLY instruments.

## Disease-target results and controls

I fit the outcome associations by generalized inverse-variance weighting with the signed 1,000 Genomes European correlation matrix. This accounts for the modest residual LD and weights by outcome precision. Results are for a one-transcript-SD increase in genetically predicted ACLY expression.

| Outcome | matched variants | estimate | 95% CI | P | test of heterogeneity |
|---|---:|---:|---|---:|---|
| LDL cholesterol (mg/dL) | 3 | +0.1031 | +0.0640 to +0.1423 | 2.38e-7 | Q=1.62, df=2, P=0.444 |
| FinnGen CHD (log odds) | 2 | -0.1111 | -0.2722 to +0.0501 | 0.177 | Q=4.82, df=1, P=0.028 |
| FinnGen strict MI (log odds) | 2 | -0.1960 | -0.4063 to +0.0143 | 0.0677 | Q=0.301, df=1, P=0.583 |

rs11870406 was absent from the FinnGen extract, leaving only two CHD instruments. An iid IVW calculation gave nearly the same LDL result (+0.1063 mg/dL, SE 0.0188); the weighted median was +0.1000 mg/dL. LDL estimates after omitting one variant at a time ranged from +0.1000 to +0.1472, so no single variant generated the LDL direction. In contrast, omitting either CHD instrument gave +0.568 or -0.129 log odds per expression SD: the variants disagree in direction, consistent with the heterogeneity P=0.028. The apparent strict-MI odds ratio is 0.822 (0.666–1.014), but one variant alone is essentially null and only two correlated-instrument observations are available. These are sensitivity checks, not evidence strong enough to call ACLY protective against ASCVD.

The LDL result is biologically coherent with an enzyme that generates cytosolic acetyl-CoA for cholesterol synthesis, and it is the strongest part of the disease-target chain. It remains a genetic association/prediction because (i) the measured transcript is in blood rather than liver, the relevant organ for statin-like LDL effects; (ii) GTEx has no genome-wide-significant ACLY liver eQTL and its precomputed ACLY set contains no liver, blood, or aortic eQTL (its strongest precomputed ACLY signal is skeletal muscle, P=3.95e-6); (iii) the usable large blood instruments fail a single-gene specificity control; and (iv) participant overlap between the eQTL cohorts and outcome cohorts was not quantified. A clean causal test needs an ACLY-specific liver or isoform instrument, colocalisation with the LDL signal, and independent replication without overlapping samples. A coding mutation or controlled liver perturbation that changes LDL and ASCVD while leaving neighboring genes unchanged would supply the complementary evidence.

## Target-drug chemistry, structural data, and model

I downloaded the PubChem SDF records for bempedoic acid (CID 10472693; C19H36O5) and coenzyme A (CID 87642; C21H36N7O16P3S). The bempedoic-acid record has two terminal carboxylates and no thiol. I constructed the CoA thioester by replacing one carboxyl OH and the CoA thiol H with a carbon–sulfur thioester bond. The constructed graph has formula C40H70N7O20P3S, 71 heavy atoms, and neutral-form molecular mass 1094.018. The two ends of symmetric bempedoic acid are chemically equivalent, but its hydroxyl stereochemistry is unspecified in the PubChem graph; the calculation does not choose a biological stereoisomer or assign physiological protonation. This is a constructed active-form hypothesis, not an experimental chemical record of the metabolite.

UniProt P53396 linked to 36 RCSB entries. I read their entry titles and nonpolymer ligand descriptions directly through the RCSB data API. None contained bempedoic acid or a bempedoic-CoA component. Entry 9R90 (3.25 Å cryo-EM) does contain a structurally different CoA conjugate, EVT0185-CoA, showing that human ACLY can be captured with a large CoA-linked ligand. That observation establishes structural precedent for the class; ligand identity does not transfer to bempedoic acid.

For a geometry check I used 7RIG chain A (2.20 Å cryo-EM), which contains the bound reaction-intermediate analogue citryl-CoA (component Q5B). Its citryl moiety has 12 heavy atoms, makes 4 Å contacts with residues 309, 345, 346, 347, 348, and 379, has no protein-heavy-atom distance below 2.5 Å, and has a minimum distance of 2.773 Å. I aligned the shared 48-atom CoA graph of my constructed bempedoic-CoA to this bound CoA. I generated 406 RDKit conformers and assessed only alignments whose CoA-graph RMSD was below 2 Å (nine conformers). The least clashing of those still had eight acyl-tail-to-protein heavy-atom distances below 2 Å and a minimum distance of 1.048 Å. This says that a large, restrained aliphatic CoA conjugate does not simply substitute for citrate when the CoA moiety is held at the observed substrate-site orientation. It does not test an alternate pocket, induced fit, cofactor rearrangement, or solvation. No docking energy was calculated and protonation, ligand strain, water, and dynamics were omitted, so this result must not be converted into an affinity or a negative binding claim.

The missing observation for this link is direct: a purified human-ACLY assay of bempedoic acid and authentic bempedoic-CoA across concentrations; an orthogonal binding or engagement measurement; competition with citrate/CoA; and a ligand-bound structure or directed mutagenesis locating the acyl tail. Chemical conversion also needs a sensitivity-matched human hepatocyte or tissue measurement showing SLC27A2-dependent formation of authentic bempedoic-CoA. Only after those observations would pocket engagement, metabolite identity, and liver selectivity become direct measurements rather than chemical and expression-based predictions.

## Evidence strength

The disease-target link reaches **genetically predicted association with LDL**, with replicated variants and consistent sensitivity checks, but not a clean causal demonstration in liver or a reliable causal link to coronary disease. The target-drug link reaches **chemical plausibility and expression-based prediction of prodrug selectivity**. It does not reach measured enzymatic conversion, direct binding, target engagement, or tissue-selective pharmacology in the data analyzed here.
