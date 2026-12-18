# Xanthine oxidoreductase, gout, and allopurinol

The chain has three measured links and one that the public data do not close. Human XDH is the enzyme that oxidizes hypoxanthine and xanthine at a molybdenum center, and common variation in the gene is associated with lower serum urate. Loss-of-function alleles are annotated to xanthinuria rather than to gout. Oxypurinol, the oxygenated product of allopurinol, is directly coordinated to molybdenum in xanthine dehydrogenase crystal structures, in the same pocket that holds substrate-site ligands in the human enzyme. Allopurinol itself is not in any xanthine oxidoreductase structure. In a placebo-controlled gout trial, allopurinol lowers serum urate within the treatment window, but the same trial does not show fewer treated flares between weeks 8 and 28, and it does not show tophus shrinkage by week 28.

## Data and processing

Protein sequence and residue annotation came from UniProt P47989 (human XDH, 1333 amino acids) and P80457 (bovine). Genomic coordinates came from Ensembl: GRCh38 chr2:31,334,320–31,414,756 and GRCh37 chr2:31,557,187–31,637,581, transcript ENST00000379416, 36 exons, CDS 4,002 bp. Structures were the mmCIF files for human XOR 2E1Q (2.60 Å) and 2CKJ (3.59 Å), bovine XOR with oxypurinol 3BDJ (2.00 Å) and 8J79 (1.99 Å), and Rhodobacter capsulatus XDH with oxypurinol 1JRP (3.00 Å). Ligand identity was matched by InChIKey: allopurinol OFCNXPDARWKPPY-UHFFFAOYSA-N is PDB component A1BD4, and oxypurinol HXNFUBHNUDHIGC-UHFFFAOYSA-N is component 141. RCSB returns A1BD4 only in 9E1F, a ryanodine receptor, and returns 141 in 3BDJ, 8J79, 1JRP, plus two non-XOR entries.

Serum urate associations are Pan-UK Biobank biomarker 30880, inverse-rank normalized, meta-analysis of up to 420,090 participants, GRCh37 coordinates. The 2 MB tabix index was used to fetch gene bodies without downloading the 2.0 GB file. Column order was checked against value ranges: columns 5–8 are alternate-allele frequency, beta, standard error, and −log10 p for the meta-analysis; ancestry blocks follow as six frequencies, six betas, six standard errors, six −log10 p values, and six low-confidence flags, in the order AFR, AMR, CSA, EAS, EUR, MID. Gout case-control associations are FinnGen release 12 endpoint M13_GOUT, 12,342 cases and 315,115 controls, GRCh38, streamed in full (21,320,645 variants). ClinVar GRCh38 VCF was streamed and restricted to the XDH interval, giving 1,053 records. Tissue RNA is the Human Protein Atlas consensus file, 51 tissues. Trial numbers are ClinicalTrials.gov results for NCT00174915 and NCT00430248, recomputed here from the posted counts, means, and standard deviations. Chemistry used PubChem CID 135401907 (allopurinol), 135398752 (oxypurinol), and the matching hypoxanthine, xanthine, and urate records, compared with RDKit.

Human and bovine XDH differ by one residue after position 531 (human 1,333; bovine 1,332). Pairwise alignment gives 1,195 identities over 1,332 aligned bovine residues. Bovine pocket residues therefore map one step higher in human numbering after that indel: bovine Glu802, Arg880, Phe914, Thr1010, Ala1078–Ala1079, and Glu1261 are human Glu803, Arg881, Phe915, Thr1011, Ala1079–Ala1080, and Glu1262.

## Link 1. Disease and target

### The enzyme and where it is expressed

UniProt P47989 records two reactions on this polypeptide: hypoxanthine + NAD+ + H2O to xanthine + NADH, and xanthine + NAD+ + H2O to urate + NADH, with a second oxidase reaction of xanthine + O2 + H2O to urate + H2O2. The cofactor annotation is two [2Fe-2S] clusters, one FAD, and one molybdenum-molybdopterin. In the human structure 2E1Q the molybdenum atom of the molybdopterin ligand has five atoms within 2.8 Å, all from that cofactor (three oxygens at 1.71–2.02 Å and two sulfurs at 2.44–2.72 Å). Salicylate, not a purine, occupies the adjacent cavity: its closest atom is 5.44–6.02 Å from molybdenum across the four chains, and it contacts Arg881, Phe915, Thr1011, and Ala1080. Those same residues, shifted by the bovine indel, contact oxypurinol in 3BDJ. This is a direct structural measurement that the human protein has the purine-oxidation site, not a measurement that the site sets the serum urate level in people.

Consensus RNA places the transcript in the organs that handle dietary purines. Across 51 tissues, nTPM is 64.0 in liver, 46.6 in small intestine, 42.3 in duodenum, 39.2 in breast, 10.4 in colon, and 8.9 in rectum. Kidney is 0.2, blood-cell-rich tissues are near zero, and brain regions are 0. This is an expression association. It does not show that transcript abundance differs between people with and without gout; no gout-versus-control expression matrix was analyzed.

### Common variation changes serum urate, not gout case status, in these datasets

In Pan-UKB urate, the strongest variant inside the XDH gene body is GRCh37 chr2:31,570,917 T>C, rs45461698. Meta-analysis alternate-allele frequency 0.01132, beta −0.07988, standard error 0.01106, −log10 p 12.29, so p = 5.13×10^−13. The EUR-only result is frequency 0.01152, beta −0.07901, standard error 0.01109, p = 1.07×10^−12. African, Admixed American, and Central/South Asian estimates are flagged low confidence or are imprecise; East Asian is missing. Approximate variance explained in the rank-normalized trait is 2×0.01132×(1−0.01132)×(−0.07988)^2 = 1.43×10^−4. The direction is lower urate for the minor allele.

Ensembl VEP on GRCh37 calls rs45461698 an intron variant of canonical XDH, between exons 28 and 29, 217 bp and 401 bp from the two exon boundaries. It is not a coding change. Two other gene-body variants pass 5×10^−8 and are in linkage disequilibrium with it in 1000 Genomes phase 3 EUR: rs140136459 (chr2:31,617,018 T>G, p = 8.51×10^−12) has r^2 0.747 and D′ 1.000, and rs28493055 (chr2:31,573,390 G>T, p = 1.17×10^−9) has r^2 0.798 and D′ 1.000. Both are also intronic. No common variant with frequency at least 0.05 inside the gene reaches 5×10^−8; the best is p = 2.40×10^−5. The intronic signal is therefore a low-frequency haplotype, not a common coding allele, and the three variants have not been conditionally tested in the individual-level genotypes. That keeps the association at the locus, not at a specific nucleotide.

A separate missense variant in the same gene body, rs139515054 A>G, has frequency 0.004236, beta −0.1024, standard error 0.01706, p = 1.99×10^−9. VEP assigns it to Ile1179Thr (codon aTt/aCt, CDS position 3536, SIFT deleterious 0, PolyPhen probably damaging 0.975). Ensembl LD against the three intronic leads returned no pairwise result, and the allele is rarer, so it is not explained by the r^2 values above. In 2E1Q, every atom of Ile1179 is at least 18.4 Å from the nearest molybdenum and 20.4 Å from salicylate. It is not a contact residue of the substrate pocket. The association is real; a claim that Ile1179Thr directly blocks the catalytic site is not supported by this structure.

The same urate file shows much larger effects at other gene bodies, which is a positive control that the fetch and column mapping work. SLC2A9 reaches p reported as 0 (beta 0.376, SE 0.00241 at chr4:9,927,898). ABCG2 reaches p 0 (beta 0.220, SE 0.00340). SLC22A12 reaches 7.9×10^−194, GCKR 1.0×10^−157, and SLC17A1 p 0. XDH is a true but small urate locus beside these.

FinnGen gout does not reproduce a disease association at the gene. In M13_GOUT, the best p inside the GRCh38 gene body is 7.57×10^−5 at rs11678319 (beta −0.214, SE 0.054, frequency 0.0173). No variant within 1 Mb has p < 1×10^−5. Genome-wide, 3,735 variants have p < 5×10^−8, and none has XDH as the nearest gene. The strongest bins are elsewhere: chr19:49,465,749 near ALDH16A1 (p 1.7×10^−171), ABCG2 rs2231142 (p 9.0×10^−109), and SLC2A9 (p about 10^−100). A common-variant gout association at XDH is absent in this scan. That is expected if the urate effect is a 1% allele shifting a normalized trait by 0.08 SD: the gout sample is not powered to turn that into a case-control signal, and this analysis did not compute that power formally.

### Rare loss of function is annotated to xanthinuria, on the low-urate side of the pathway

ClinVar's 1,053 XDH-region records include 55 pathogenic or likely pathogenic alleles without a conflicting classification: 20 frameshift, 15 nonsense, 12 splice acceptor, 7 splice donor, and 1 missense. All 55 condition strings mention xanthinuria or XDH. None mention gout, urate, or uric acid. Fourteen have multiple submitters and no conflicts, 39 have a single submitter, and 2 have no assertion criteria. The single missense allele is rs72549369, GRCh38 chr2:31,397,718 G>A. The reference codon read from Ensembl at 31,397,716–31,397,718 is CGC on the transcribed strand; G>A on the forward strand changes it to TGC, which is Arg149Cys. Arg149 sits between the Fe-S ligands Cys148 and Cys150. This is a coordinate and codon measurement. The clinical label "xanthinuria" is an annotation in the VCF, not a biochemical assay reanalyzed here. UniProt describes xanthinuria type 1 as high urinary xanthine and strikingly low serum and urinary uric acid caused by isolated xanthine dehydrogenase deficiency. That sentence is a database statement tied to the variant list; the primary metabolite measurements from those patients were not reprocessed in this workspace.

Directionally, the genetic data point the same way: the low-frequency XDH haplotype and Ile1179Thr are associated with lower serum urate, and disruptive alleles are catalogued with xanthinuria rather than with gout. They do not, by themselves, show that monosodium urate crystals are caused by XDH activity. Crystal deposition was not measured in these genetic datasets.

### Human perturbation of the pathway lowers serum urate

NCT00174915 randomized people with gout to febuxostat, allopurinol, or placebo for up to 28 weeks. Allopurinol was 300 mg daily if serum creatinine was at most 1.5 mg/dL, and 100 mg if it was higher. Posted results give the percentage with serum urate below 6.0 mg/dL and the mean percent change from baseline.

Using the posted percentages and denominators, rounded to counts:

| Contrast | Allopurinol | Placebo | Difference | 95% CI | p |
|---|---|---|---|---|---|
| Serum urate <6 mg/dL at week 28 | 85/208 (40.9%) | 1/99 (1.0%) | +39.9 percentage points | 32.9 to 46.8 | 3.6×10^−13 |
| Serum urate <6 mg/dL at final visit | 103/263 (39.2%) | 1/127 (0.8%) | +38.4 percentage points | 32.3 to 44.5 | 9.7×10^−16 |
| Last three visits <6 mg/dL | 59/268 (22.0%) | 0/134 (0%) | +22.0 percentage points | 17.1 to 27.0 | 4.1×10^−9 |
| Treated gout flare, weeks 8–28 | 109/237 (46.0%) | 62/119 (52.1%) | −6.1 percentage points | −17.1 to 4.9 | 0.28 |

Mean percent change in serum urate at week 28 was −34.4 (SD 14.21, n 208) on allopurinol and −3.6 (SD 13.85, n 99) on placebo. The Welch difference is −30.8 percentage points (95% CI −34.2 to −27.4, df 197, p 1.1×10^−43). At the final visit the difference is −30.7 (95% CI −33.6 to −27.8). Febuxostat 80 mg, a second drug aimed at the same enzyme, moved the week-28 percent change by −44.0 versus placebo (95% CI −47.7 to −40.3). These are controlled perturbations of serum urate in people with gout.

The same trial does not show that the urate change had removed crystal burden or stopped flares by 28 weeks. The flare difference above includes the null. Median percent change in primary tophus size at week 28 was −31.5 (n 46) on allopurinol and −52.0 (n 21) on placebo; the posted Wilcoxon p against placebo for the febuxostat 80 mg arm is 0.79, and the allopurinol-versus-placebo comparison was not posted as significant. Median change in tophus count was 0 in every arm. A 28-week window with 21 placebo participants who had a measurable tophus is a weak test of crystal dissolution. It is reported here because it is the direct crystal-related endpoint in the same controlled experiment, and it did not move.

NCT00430248 supplies the early time course, without a placebo arm. Baseline mean serum urate was 9.5–9.6 mg/dL. On allopurinol 200 or 300 mg, mean percent change was −33.8 at month 2 (SD 13.2, n 685; 95% CI −34.8 to −32.8), −34.5 at month 4 (n 646), and −34.4 at month 6 (n 616). The proportion below 6.0 mg/dL was 43.2% at month 2 and 46.6% at month 6. Urate lowering is already present at the first on-treatment laboratory visit in that file. The adverse-event table does not contain a timed flare count, so this trial cannot be used for the flare comparison.

NCT01451645 started allopurinol in both arms and randomized colchicine 0.6 mg against placebo for 16 weeks, in people with serum urate at least 7.5 mg/dL and at least two flares in the prior year. Mean gout flares per person were 1.1 (SD 1.90) on placebo and 0.3 (SD 0.56) on colchicine (difference 0.80, 95% CI 0.18 to 1.42, p 0.013). At least one flare occurred in 18/41 versus 10/41 (Fisher p 0.10); at least two flares in 10/41 versus 2/41 (Fisher p 0.026). This shows that flares are frequent in the first 16 weeks after allopurinol is started, and that a drug which does not lower urate can reduce them. It does not contain serum urate results, so it is context for timing rather than a second urate estimate.

### What this link can and cannot support

Association: XDH variants associate with serum urate in Pan-UKB, with independent replication of the direction in the EUR slice. The gout case-control scan at the locus is null.

Prediction: the sign of the association predicts that less XDH activity lowers urate. Disruptive alleles being catalogued as xanthinuria, a low-urate state, agrees. Patient-level xanthine and urate values were not recomputed.

Perturbation with controls: allopurinol versus placebo in NCT00174915 lowers serum urate by about 31% at week 28. That perturbation is pharmacological, not genetic. A second compound, febuxostat, does the same in the same trial. Neither comparison is an XDH knockout.

Causal or direct measurement: there is no Mendelian randomization, no conditional fine-mapping, and no crystal assay tied to genotype in this analysis. The step from lower serum urate to fewer monosodium urate deposits is not demonstrated by the 28-week tophus counts.

The disease-target link is therefore strong for serum urate and incomplete for crystal gout. The missing observations are individual-level genotypes for conditional analysis, a properly powered gout association or a rare-variant burden test, and paired urate and imaging or joint-crystal measurements over a longer interval than 28 weeks.

## Link 2. Target and drug

### Allopurinol is a hypoxanthine isomer; oxypurinol is a xanthine isomer

PubChem and RDKit agree on formula and mass. Allopurinol and hypoxanthine are both C5H4N4O, molecular weight 136.114, 10 heavy atoms, 4 nitrogens, 1 oxygen. Oxypurinol and xanthine are both C5H4N4O2, molecular weight 152.113, 11 heavy atoms, 4 nitrogens, 2 oxygens. Urate is C5H4N4O3. The maximum common substructure covers 8 of 10 heavy atoms for allopurinol versus hypoxanthine and 9 of 11 for oxypurinol versus xanthine. Allopurinol is a complete substructure of oxypurinol (MCS 10 of 10 heavy atoms), just as hypoxanthine is a complete substructure of xanthine. The structural difference that RDKit counts directly is the nitrogen–nitrogen bond: allopurinol and oxypurinol each have one N–N bond, and hypoxanthine, xanthine, and urate have none. Morgan fingerprints (radius 2, 2048 bits) give Tanimoto 0.375 for allopurinol versus hypoxanthine and 0.314 for oxypurinol versus xanthine, so the scaffolds are close but not identical. This is a chemical identity measurement. It does not by itself show binding.

### Oxypurinol is inside the molybdenum coordination sphere; allopurinol is not

In 3BDJ, both oxypurinol copies have atom N8 2.280 Å from molybdenum of the molybdopterin cofactor EAK. The PDB `struct_conn` records mark that contact as a metal coordination link. The rest of the molybdenum sphere is one oxygen at 1.67 Å and three sulfurs at 2.37–2.42 Å, all from the cofactor. Protein atoms within 5 Å of oxypurinol are Glu802 (2.49 Å), Glu1261 (2.61 Å), Arg880 (2.81 Å), Thr1010 (3.08 Å), Ala1078, Ala1079, Phe914, and Phe1009. Those are the human residues Glu803, Glu1262, Arg881, Thr1011, Ala1079, Ala1080, Phe915, and Phe1010 after the alignment above, and each of those human residues is identical.

1JRP, a bacterial enzyme at 3.0 Å, shows the same geometry four times: oxypurinol N8 is 1.788, 1.891, 2.056, and 2.090 Å from molybdenum, and each is recorded as a metal coordination link. Sequence identity of the bacterial molybdopterin subunit to human XDH is only 44.8% over the aligned C-terminal region, so this is convergent geometry rather than a human structure.

8J79 is the counterexample that keeps the claim tied to the actual coordinates. Its title says bovine XOR crystallized with oxypurinol, and oxypurinol is present, but the closest oxypurinol atom is 3.44 Å and 3.80 Å from the two molybdenum atoms. Molybdenum's ligands within 2.8 Å are two oxygens and three sulfurs of the cofactor, with no oxypurinol atom. Protein contacts remain (Glu802 at 2.51 Å, Arg880 at 2.95–3.11 Å), but this deposition does not show a short Mo–N bond. The direct coordination claim rests on 3BDJ and 1JRP, not on every oxypurinol-containing file.

No human XOR structure contains allopurinol or oxypurinol. 2E1Q is a Glu803Val mutant with salicylate. 2CKJ has FAD, iron-sulfur, phosphate, acetate, and glycerol, and no purine-like ligand. The only deposited allopurinol complex found by InChIKey is 9E1F, ryanodine receptor 1. There is therefore no direct human co-crystal of the drug or its product with XDH. The human inference is residue identity at the bovine contact sites plus the salicylate-occupied cavity in 2E1Q.

There is also no enzyme-rate measurement in this analysis. A distance of 2.28 Å and a `struct_conn` metalc record are structural evidence of coordination. They are not an inhibition constant, and docking was not used.

### Urate falls quickly; flares and tophi do not follow on the same clock

The pharmacological time course is the part of the target-drug question that asks why urate and flares diverge.

In NCT00430248, allopurinol had already reduced serum urate by 33.8% at month 2, with no further mean change at month 4 or 6 (−34.5% and −34.4%). In NCT00174915, the week-28 percent change versus placebo was −30.8 points, while the proportion needing treatment for a flare in weeks 8–28 was 46.0% versus 52.1% (95% CI for the difference −17.1 to +4.9 points, p 0.28). Tophus size and tophus count did not separate from placebo. NCT01451645, in which both arms started allopurinol, still recorded a mean of 1.1 flares per person on the colchicine-placebo arm over 16 weeks.

The observations support a difference in timescale: circulating urate is lower by the first reported on-treatment draw, at one to two months, whereas flares over the following two to four months are not reduced by allopurinol relative to placebo, and a non-urate drug reduces those early flares. They do not prove the physical reason. A crystal-dissolution measurement with serial dual-energy CT or joint microscopy, in the same people whose urate was lowered, is absent. The 28-week tophus palpation result is too small and too null to substitute for that.

### What this link can and cannot support

Direct measurement: oxypurinol N8–molybdenum distances of 2.280 Å in bovine 3BDJ and 1.79–2.09 Å in bacterial 1JRP, recorded as coordination bonds, with the same side chains conserved in human XDH.

Chemical match: allopurinol is the N–N isomer of hypoxanthine, and oxypurinol is the N–N isomer of xanthine, the substrate that accepts one more oxygen to become urate.

Perturbation with controls: allopurinol versus placebo lowers serum urate by about 31% and does not reduce treated flares between weeks 8 and 28.

Not shown: a human co-crystal, an allopurinol (as opposed to oxypurinol) complex with XOR, an enzyme kinetic constant, or a paired crystal-burden series. 8J79 shows that oxypurinol can be present in the protein without a short molybdenum bond, so proximity of the ligand in a deposition is not automatically coordination.

## Conclusions

1. Human XDH carries the molybdenum site that oxidizes xanthine. Bovine and bacterial structures put oxypurinol in that site, coordinated to molybdenum through N8. Allopurinol itself is not observed on the enzyme. Strength: direct structural measurement for oxypurinol in orthologous XOR, transferred to human by a one-residue-indel alignment with identical contact residues. Not a human drug-bound structure and not a kinetic proof.

2. Low-frequency variation at XDH is associated with lower serum urate (lead p 5.1×10^−13, beta −0.08 on the rank-normalized scale, minor-allele frequency about 1%). The lead haplotype is intronic. Ile1179Thr is a second, rarer urate association and is not in the substrate pocket. FinnGen gout shows no genome-wide signal at the gene. Strength: association for urate, replicated in the European ancestry slice; no case-level gout association in the scan that was run.

3. Allopurinol, against placebo, lowers serum urate in gout by about 31% at week 28, and the drop is already complete by month 2 in an active-comparator trial. Flares from weeks 8 to 28 are not reduced, and tophi are not reduced by week 28. Strength: controlled human perturbation for the urate endpoint; a negative controlled result for short-term flares and tophi. The crystal-dissolution step remains unmeasured.

The enzyme is a credible cause of the urate pool. The drug's oxygenated product sits on the catalytic metal of that enzyme in two independent structures. The clinical separation between fast urate lowering and slow or absent short-term flare benefit is measured. The missing piece is a direct human demonstration that the urate change removes monosodium urate crystals on a longer clock than the urate change itself.
