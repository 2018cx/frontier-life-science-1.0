# Cyclooxygenases in acute pain and fever, and ibuprofen

Two links were rebuilt from primary records rather than from mechanism databases. The disease–target link is a controlled perturbation of expression, repeated in independent tissues, and it stops short of a causal demonstration that prostaglandin synthesis itself moves nociceptor thresholds or the hypothalamic set point. The target–drug link is a direct crystallographic measurement: ibuprofen occupies the cyclooxygenase channel of both isoforms and makes the same polar contacts, while the structural difference usually invoked for isoform selectivity is real but not, by itself, evidence of selective inhibition.

## Data and processing

Drug identity is PubChem CID 3672. The deposited 2D SDF has formula C13H18O2 (13 carbons, 2 oxygens, 18 hydrogens), InChI `InChI=1S/C13H18O2/c1-9(2)8-11-4-6-12(7-5-11)10(3)13(14)15/h4-7,9-10H,8H2,1-3H3,(H,14,15)`, and InChIKey `HEFNNWSXXWATRW-UHFFFAOYSA-N`. RCSB component IBP has the same formula and the name ibuprofen. A text search of PDB entries containing IBP or the enantiomer component IZP returned 15 IBP entries and 7 IZP entries. Polymer metadata restricted the cyclooxygenase complexes to 1EQG (ovine prostaglandin H2 synthase-1, UniProt P05979, 2.61 Å, ligands NAG, BOG, HEM, IBP), 4PH9 (mouse prostaglandin G/H synthase 2, Q05769, 1.81 Å, IBP and HEM), 4RS0 (mouse COX-2, Q05769, 2.81 Å, IBP, no heme), and 8ET0 (mouse COX-2 plus an alpaca nanobody, 2.15 Å, IBP, no heme). The other IBP/IZP entries are albumin, fatty-acid-binding proteins, aldo-keto reductases, phospholipase A2, lactotransferrin, and unrelated enzymes, so ibuprofen is not COX-exclusive in the PDB.

Coordinates were taken from the mmCIF files. Contacts are non-hydrogen distances below 4 Å. Ligand identity was checked by element count and by bonded distances in 1EQG chain A: 13 carbons and 2 oxygens, a carboxylate (C1–O1 1.307 Å, C1–O2 1.226 Å), and an aromatic ring with bond lengths 1.409–1.420 Å. Sequences are UniProt P23219 (human PTGS1, 599 aa), P35354 (human PTGS2, 604 aa), P05979 (ovine, 600 aa), and Q05769 (mouse, 604 aa). Global alignment used match 1, mismatch 0, gap open −2, extension −0.5.

Expression used GEO series matrices or featureCounts tables, not the narrative summaries:

- GSE99056, GPL13497: human monocyte-derived macrophages from three donors, differentiated with GM-CSF or M-CSF, then untreated or 10 ng/ml LPS for 4 h. Probes were matched in the family SOFT file: PTGS1 `A_23_P216966` and `A_24_P64167` (NM_000962), PTGS2 `A_24_P250922` (NM_000963), PTGES `A_24_P403417`.
- GSE14769, GPL1261: mouse bone-marrow macrophages, LPS at 0–120 min in three biological series, plus separate 240 and 360 min arrays. Probe symbols came from GPL1261.annot.gz. Only titles matching `LPS<replicate>-<minute>` were used as the controlled time course, because an earlier digit parse mixed the later samples.
- GSE38072, GPL15572: rat skin, five untreated and four carrageenan-treated replicates. Gene symbols came from the platform SOFT file (`merck-NM_017043_at` Ptgs1; `merck-NM_017232_at` Ptgs2).
- GSE161764: mouse L3–L5 dorsal-root ganglion featureCounts after 1% carrageenan in the hind paw, two biological replicates at days 0, 1, 3 and 30. Counts were converted to CPM with the sum of all 24,421 genes as the library size.
- GSE34673, GPL6246: mouse hypothalamus, IL-6 knockout and wild-type littermates, intraperitoneal LPS 120 µg/kg or saline. Sample metadata gives 7 wild-type LPS, 4 wild-type saline, 7 knockout LPS and 4 knockout saline. Probe IDs from GPL6246.annot.gz: Ptgs2 `10350516`, Ptgs1 `10471721`, Ptges `10481518`, Il1b `10487597`, Il6 `10520452`.

Statistics are paired t tests where donors match, and Welch tests otherwise, with Mann–Whitney checks on the hypothalamus arrays. With three pairs, a Wilcoxon p-value cannot fall below 0.25, so the paired t is reported and the small n is treated as a limit.

Genetics used the BOLT-LMM summary statistics for multisite chronic pain, GCST008512 (`chronic_pain-bgen.stats.gz`, 387,649 British-ancestry individuals; effect allele ALLELE1, p from `P_BOLT_LMM`). The file was streamed and only ±250 kb of each gene was kept. Gene coordinates are NCBI RefSeq on hg38: PTGS1 chr9:122,370,532–122,395,703 and PTGS2 chr1:186,671,790–186,680,423. The minimum p in each window was multiplied by the number of SNPs in that window as a Bonferroni bound. This is an association scan, not Mendelian randomization: there is no instrument selection, no colocalization, and no outcome measured as fever or acute experimental pain.

## Disease–target

### What the expression data show

PTGS2 is induced by an inflammatory stimulus. PTGS1 is not.

In human macrophages the PTGS2 probe rose in every donor. GM-CSF macrophages: log-scale values 5.24, 5.39, 5.89 untreated versus 14.22, 13.88, 14.52 after LPS, paired differences +8.98, +8.49, +8.63 (mean +8.70, paired t = 59.7, p = 2.8×10⁻⁴). M-CSF macrophages: differences +5.44, +6.52, +4.23 (mean +5.40, t = 8.16, p = 0.015). Both PTGS1 probes fell: `A_24_P64167` mean paired change −1.27 (p = 0.023) in GM-CSF cells and −1.38 (p = 0.0011) in M-CSF cells; `A_23_P216966` fell by about 1 unit in GM-CSF cells (p = 0.040) and was not consistent in M-CSF cells (one donor dropped from 12.52 to 4.70; p = 0.29). PTGES did not change (GM-CSF p = 0.10, M-CSF p = 0.80).

The mouse macrophage time course repeats the split. Probe `1417262_at` (Ptgs2) means were 2.95 at 0 min, 6.03 at 40 min (Welch p = 0.0032), 8.05 at 60 min (p = 3.9×10⁻⁴) and 9.09 at 120 min (p = 1.1×10⁻⁵), three replicates each. The second Ptgs2 probe moved the same way (delta +4.60 at 120 min, p = 3.3×10⁻⁴). Ptgs1 probe `1423414_at` stayed near 6.7 at 0 and 40 min (p = 0.86) and was slightly lower at 60 min (−0.25, p = 0.042); the second Ptgs1 probe did not move (p = 0.79 at 60 min, p = 0.45 at 120 min). Ptges was not significantly up by 120 min (delta +0.47, p = 0.076).

In the tissue that actually receives the inflammatory pain stimulus, rat plantar skin after carrageenan, the RefSeq Ptgs2 probe rose from a control mean of 54.6 (n = 5) to 1178 (n = 4), a log2 difference of +4.39 (Welch t = 11.09, p = 6.0×10⁻⁵). A second Ptgs2 probe rose about twofold (log2 delta +1.00, p = 0.014). Ptgs1 did not change (787 versus 751; log2 delta −0.07, p = 0.80).

Sensory-neuron cell bodies do not show that induction. In GSE161764, Ptgs2 is barely detected in DRG (mean CPM 0.21 at day 0, 0.20 at day 1, 0.16 at day 3; fold changes 0.93 and 0.74). Ptgs1 stays near 2.5 CPM (fold change 0.82 and 1.06). Ptges is expressed (about 14 CPM) and does not change. With two replicates and no statistical model beyond the fold change, this is a negative observation, not a precise null. It does say that a bulk DRG count is the wrong place to look for the Ptgs2 response that is large in the inflamed skin.

The fever-relevant tissue does show the induction. In wild-type mouse hypothalamus (GSE34673), Ptgs2 moved from mean −1.036 on saline (n = 4) to +0.516 after LPS (n = 7), delta +1.55 (Welch p = 4.6×10⁻⁵, Mann–Whitney p = 0.0061). The same direction is present in IL-6 knockout hypothalamus (delta +1.35, p = 2.2×10⁻⁴). Ptgs1 did not change (wild-type delta −0.09, p = 0.14). Ptges rose in wild-type animals (delta +0.36, p = 0.0087) and more weakly in the knockout (delta +0.20, p = 0.021). Il1b and Il6 rose as positive controls for the LPS exposure. The series has no temperature measurement, so the transcript change is in the right brain region at an LPS dose used as a fever stimulus, but the set-point shift itself was not recorded in this matrix.

A second preoptic series, GSE43181, compares wild-type and mPGES-1 knockout mice 5 h after the same 120 µg/kg LPS dose, with laser-captured preoptic tissue. All ten arrays are LPS-treated. Ptgs2 and Ptgs1 do not differ by genotype. One of three Ptges probes is higher in the knockout, which is not interpretable as loss of the enzyme without a probe-level check, and there is no saline arm. That series therefore does not test induction and does not test whether removing PGE synthase changes temperature.

### What is missing for a causal disease link

The expression pattern is a perturbation with controls: stimulus versus vehicle or untreated, repeated across human macrophages, mouse macrophages, rat inflamed skin, and mouse hypothalamus, with PTGS1 as the within-experiment negative contrast. It supports the claim that inflammatory signalling turns on PTGS2, including in hypothalamus, and turns it on at the inflamed site rather than in the DRG cell bodies sampled here.

It does not show that the resulting prostaglandin changes nociceptor firing or the hypothalamic temperature set point. The missing observations are a product measurement (PGE2 or PGH2) in the same samples, a temperature or nociceptive readout in the same animals, and a genetic or pharmacological interruption of PTGS2 or PTGES with that readout. The IL-6 knockout does not supply the interruption: Ptgs2 still rises after LPS in the knockout, so IL-6 is not required for this hypothalamic transcriptional response in these arrays. Common-variant association also does not close the gap. In GCST008512, the best PTGS2-locus SNP within the gene is rs6666199 (beta 0.0076, SE 0.0036, allele frequency 0.87, p = 0.039); Bonferroni over the 16 gene-body SNPs is 0.62, and over 1,726 SNPs in ±250 kb it is 1. The best PTGS1 gene-body SNP is rs144127099 (beta 0.032, SE 0.011, frequency 0.99, p = 0.0027, Bonferroni 0.19 across 69 SNPs). The one window that survives correction, rs12379289 at chr9:122,625,002 (beta −0.018, SE 0.0036, frequency 0.86, p = 8.2×10⁻⁷, Bonferroni 0.0014 across 1,727 SNPs), sits about 229 kb downstream of PTGS1. On hg38 that position falls among OR1Q1, OR1B1 and LOC124902265, not in PTGS1. It is not assigned to PTGS1 here.

Strength of the disease–target link: perturbation with controls for inducible PTGS2 expression in inflamed tissue and hypothalamus; association only, and a weak one, for any effect of common PTGS variants on multisite chronic pain; no measurement in this analysis of nociceptor sensitisation or of the febrile set point.

## Target–drug

### Direct placement in the active-site channel

In every COX chain that contains IBP, the ligand is C13O2 and its carboxylate is within hydrogen-bonding distance of one conserved arginine and one conserved tyrosine.

| Structure | Chain | Isoform | Closest Arg–carboxyl O | Tyr OH–carboxyl O | Gate side chain to ligand | Carboxyl O to heme Fe |
|---|---|---|---|---|---|---|
| 1EQG | A | ovine COX-1 | Arg120 NE–O2, 2.83 Å | Tyr355–O1, 2.78 Å | Ile523 CG2, 3.71 Å | 23.68 Å |
| 1EQG | B | ovine COX-1 | Arg120 NH2–O1, 2.70 Å | Tyr355–O1, 2.65 Å | Ile523 CG2, 3.72 Å | 23.69 Å |
| 4PH9 | A | mouse COX-2 | Arg121 NE–O1, 2.97 Å | Tyr356–O2, 2.42 Å | Val524 CG1, 4.43 Å | 23.51 Å |
| 4PH9 | B | mouse COX-2 | Arg121 NH2–O1, 2.71 Å | Tyr356–O1, 2.44 Å | Val524 CG1, 4.38 Å | 23.35 Å |
| 4RS0 | A | mouse COX-2 | Arg120 NH2–O1, 2.78 Å | Tyr355–O1, 2.72 Å | Val523 CG1, 4.37 Å | no heme |
| 8ET0 | A | mouse COX-2 | Arg120 NH2–O2, 2.69 Å | Tyr355–O2, 2.44 Å | Val523 CG1, 4.40 Å | no heme |
| 8ET0 | B | mouse COX-2 | Arg120 NH2–O1, 2.46 Å | Tyr355–O1, 2.56 Å | Val523 CG1, 4.18 Å | no heme |

Author numbering differs between depositions. In 4PH9 the selectivity-position valine is author residue 524 (label sequence 492), not the methionine at author 523. Side-chain distances above use that valine. The arginine and tyrosine were confirmed by residue name as well as number. Across seven chains the closest arginine hydrogen donor is 2.46–2.97 Å from a carboxyl oxygen, and the tyrosine hydroxyl is 2.42–2.78 Å from the other, or the same, carboxyl oxygen. That is a repeated direct measurement of binding pose, not a docking model.

The pose is in the cyclooxygenase channel, not on the heme. Where heme is present, the carboxyl oxygens are 23.4–23.7 Å from the iron, so the structure does not show ibuprofen coordinating the peroxidase iron. No occupancy, B-factor comparison, or soaked-versus-apo difference map was recomputed here; the claim is limited to the deposited atomic coordinates.

Human transfer of the pocket uses the alignments above. Ovine versus human COX-1 is 547/599 identities (91.3%). Mouse versus human COX-2 is 524/604 (86.8%). Human PTGS1 versus PTGS2 is 371/585 (63.4%). The contacting sheep residues map to human PTGS1 Arg119, Tyr354 and Ile522, and to human PTGS2 Arg106, Tyr341 and Val509. Sheep Ile434, a second-shell position, maps to human PTGS1 Ile433 and human PTGS2 Val420; in the structures its side chain is 7.9 Å from the ligand in 1EQG and about 9.3–9.4 Å in 4RS0 and 8ET0, so it is not a contact.

### Selectivity is not established by these coordinates

The gate difference is consistent: Ile523 in both COX-1 chains approaches the ligand more closely (side-chain minimum 3.71–3.72 Å) than the corresponding valine in the five COX-2 chains (4.18–4.43 Å). That is structural support for a narrower COX-1 side chain at this position, conserved as human Ile522 versus Val509. It is not a selectivity measurement. Both isoforms bind ibuprofen in these crystals. There is no COX-1 versus COX-2 affinity, IC50, or substrate-turnover comparison in the records used here, and no human PTGS crystal with ibuprofen was found among the IBP entries. Isoform selectivity therefore stays an inference from a side-chain difference, not a demonstrated preference.

Other IBP complexes show that a COX pose is not the only crystallographic interaction available to this molecule. Those structures were not analysed beyond identity, because they are outside the target claim.

Strength of the target–drug link: direct measurement that ibuprofen binds the cyclooxygenase channel of COX-1 and COX-2 with the same carboxylate contacts to the conserved arginine and tyrosine. Isoform selectivity is not supported beyond the Ile-versus-Val gate difference; a quantitative selectivity result is absent.

## Conclusion

PTGS2 transcription is a reproducible response to LPS in macrophages and hypothalamus and to carrageenan in skin, while PTGS1 is stable or slightly reduced and DRG bulk RNA does not carry the PTGS2 rise. That is evidence that the inducible cyclooxygenase is placed where an inflammatory pain and fever stimulus acts. It is not evidence that prostaglandin synthesis is what sensitises the nociceptor or shifts the set point, because product, physiology, and a PTGS interruption were not in these data, and common variants at the two loci do not associate with multisite chronic pain after a simple multiple-testing bound.

Ibuprofen, as the C13H18O2 molecule in CID 3672 and component IBP, sits in the COX channel in one COX-1 and three COX-2 crystal structures. The carboxylate–arginine and carboxylate–tyrosine distances are 2.4–3.0 Å in every chain, 23 Å away from the heme iron. The human sequences preserve those two residues and replace COX-1 Ile522 with COX-2 Val509. Binding to both isoforms is directly observed. Selective inhibition of one isoform is not.
