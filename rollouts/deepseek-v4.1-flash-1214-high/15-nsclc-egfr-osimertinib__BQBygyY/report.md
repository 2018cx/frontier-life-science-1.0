# EGFR in EGFR-mutant lung adenocarcinoma and engagement by osimertinib

## Conclusion

The two links have different strengths.

| Link | What the data show | Strength reached |
|---|---|---|
| Activating EGFR mutation → EGFR dependency in lung adenocarcinoma | The mean EGFR knockout effect is lower in activating-mutant than mutation-negative lung adenocarcinomas, but the direct comparison is small and heterogeneous. A within-model EGFR-versus-KRAS contrast and the osimertinib response of mutant lung models are more consistent. | Mixed genotype-associated perturbation evidence. This is not a causal estimate of the mutation. |
| Osimertinib → EGFR | Osimertinib is present in solved EGFR kinase complexes and makes the expected covalent contact to Cys797 in wild-type, L858R and T790M structures. | Direct measurement of drug–target co-complexes. |
| Osimertinib selectivity for activating mutants over wild-type EGFR | Matched recombinant and cellular assays often favor exon 19 deletion or L858R, and EGFR-mutant lung models are much more sensitive to osimertinib in an independent dose-response dataset. Other matched assays show little or reversed biochemical selectivity. | Direct functional measurements with independent convergence, but selectivity is protocol- and background-dependent. These are not equilibrium binding affinities. |

Thus, direct EGFR engagement by osimertinib is well established by the data analyzed here. Mutant-over-wild-type selectivity is supported as a functional and cellular phenotype, but its size is not a stable constant across assays. The genetic dependency link is compatible with the published triplet but remains weaker than a causal claim: the public screens do not contain a clean same-background mutation edit with EGFR knockout and rescue.

## Data and processing

All analyses were run locally from public measurement files accessed on 2026-12-17. I did not use literature summaries, mechanism databases, or curated target-activity conclusions.

The dependency and dose-response data came from the Wellcome Sanger Cell Model Passports archive:

- `model_list_20261013.csv`, used for lineage, cancer subtype, and model identifiers.
- `mutations_all_20260724.csv`, streamed from its ZIP archive; 5,707 EGFR, KRAS, ERBB2 and BRAF rows were retained without changing their fields.
- Project Score2 combined CRISPR fitness fold-change values dated 2025-06-24. There were 930 screened models and 44 strict lung-adenocarcinoma models with EGFR and KRAS scores. A negative fold change means guide depletion or lower fitness.
- GDSC2 raw fluorescence intensities dated 2023-10-27. I selected compound ID 1919. Its InChIKey, `DUYJMQONPNNFPI-UHFFFAOYSA-N`, matches the osimertinib record used below. For every screen containing compound 1919, I normalized each well as `(intensity - median blank)/(median NC-0 negative control - median blank)`. I averaged replicate wells and screens at each concentration, then integrated normalized response over log10 concentration. A lower normalized area therefore means more inhibition across the tested dose range.

A broader, secondary dependency check used the public Zenodo record 17161166, which contains processed DepMap Public 25Q2 CRISPR effects. The uploader removed models with more than 50 missing gene effects and median-imputed remaining gaps. I therefore treat it as sensitivity analysis, not as raw screen data. Its 1,165 models were mapped to Sanger mutation calls through the shared Broad model identifier.

EGFR activating-only cases had an exact protein change `p.L858R`, or an in-frame deletion beginning between residues 743 and 760. Models carrying T790M or C797S in addition to an activating change were kept separate as acquired-resistance genotypes. A mutation-negative control had no coding EGFR call. The KRAS comparator had a coding KRAS mutation marked as a cancer driver. Strict lung adenocarcinoma was the recorded subtype `Lung Adenocarcinoma` or `Papillary Lung Adenocarcinoma`; bronchiolo-alveolar carcinoma was excluded from the primary analysis.

For group comparisons I report mean and median differences, Cliff's delta, an exact Mann–Whitney p value, and a permutation p value for the mean difference. The permutation enumerated all allocations when there were at most 200,000; otherwise it used 100,000 deterministic draws. The p values below are nominal and were not adjusted for the several exploratory contrasts.

The structural evidence came from RCSB mmCIF coordinate files. Biopython parsed the coordinates, and I measured all heavy-atom distances from the `YY3` ligand to protein residues. `YY3` and PubChem CID 71496458 have the same InChIKey and formula, so the structural ligand is osimertinib rather than a related analogue.

## Disease–target link

The direct knockout comparison is mixed. In Project Score2, three activating-only lung models were compared with 34 mutation-negative models. Their mean EGFR fitness scores were -0.499 and 0.007, respectively, for a difference of -0.506. The exact Mann–Whitney p value was 0.693, the mean-permutation p value was 0.164, and Cliff's delta was +0.157. The mean is pulled downward by PC-14 (-2.504), while HCC-827 (+0.309) and HCC-2935 (+0.699) show no depletion. NCI-H1975, an acquired L858R/T790M model, was strongly depleted (-2.722), but it was not part of the activating-only comparison.

| Dependency dataset | Activating-only / control n | EGFR mean, activating / control | Mean difference | Mann–Whitney p | Permutation p |
|---|---:|---:|---:|---:|---:|
| Project Score2, model average | 3 / 34 | -0.499 / 0.007 | -0.506 | 0.693 | 0.164 |
| Project Score2, Broad screens | 3 / 28 | -0.431 / -0.043 | -0.388 | 0.635 | 0.376 |
| DepMap-derived processed 25Q2 subset | 2 / 39 | -0.764 / -0.282 | -0.482 | 0.663 | 0.080 |

The Sanger-only Project Score2 stratum had one activating-only and 13 mutation-negative lung models, so it could not support a two-group test. The KRAS-driver comparator did not improve the direct separation: in Project Score2 the activating-only mean was -0.499 versus 0.090 for 13 EGFR-mutation-negative, KRAS-driver models, with Mann–Whitney p = 0.800.

There is stronger within-model evidence that the dependency is driver-specific. I subtracted each model's KRAS fitness score from its EGFR fitness score. In activating-mutant models this contrast averaged -0.585, compared with +1.442 in mutation-negative models, a difference of -2.027 (Cliff's delta -0.745, exact Mann–Whitney p = 0.032, permutation p = 0.027). In the processed DepMap sensitivity set, the corresponding difference was -1.347 (p = 0.049 Mann–Whitney; 0.037 permutation), although that set has only two activating-only cases and imputed values. The direction says that EGFR is depleted relative to KRAS in activating-mutant models, while KRAS is more depleted in KRAS-driven controls.

The independent GDSC2 raw dose-response measurements support the drug-relevant consequence of EGFR activation. Four activating-only lung-adenocarcinoma models had a mean normalized osimertinib area of 0.546, compared with 0.958 in 43 mutation-negative models: a difference of -0.412 (exact Mann–Whitney p = 1.12 × 10^-5). H3255, PC-14, PC-3 and HCC-827 were all lower (0.577, 0.543, 0.566 and 0.500). The acquired L858R/T790M model NCI-H1975 also responded (0.506). This is strong evidence that EGFR-mutant lung models are unusually sensitive to osimertinib in this screen, but it is still a drug-response association across different cell lines, not proof that the EGFR mutation alone created a genetic dependency.

Evidence against a clean disease–target conclusion is therefore explicit: the direct Project Score2 knockout difference is non-significant, two of three activating-only models lack depletion, the source-specific Sanger data are too sparse, and the processed DepMap replication contains only two activating-only models. The public data do not supply a same-background comparison in which exon 19 deletion or L858R is introduced and EGFR is then knocked out, alongside a wild-type clone, multiple independent guides and restoration of EGFR. That experiment, with viability and EGFR-pathway readouts, is the missing observation needed to move this link from genotype association to a causal mutation effect.

## Target–drug engagement

Osimertinib is directly observed bound to EGFR in multiple crystal structures. The selected ligand has heavy-atom contacts with the ATP-site residues Lys745, Met793, Leu844 and Asp855, and a short contact to Cys797. In the wild-type, L858R and T790M structures, the Cys797 sulfur-to-ligand distance is approximately 1.80 Å, consistent with the modeled covalent bond.

| PDB | Construct verified in coordinates | Resolution (Å) | Cys797-SG to ligand (Å) | Other close EGFR contacts within 4 Å |
|---|---|---:|---:|---|
| 6JXT | wild type: Thr790, Leu858, Cys797 | 2.307 | 1.801 | Lys745 3.125, Met793 3.185, Asp855 3.498 |
| 6JWL | L858R: Thr790, Arg858, Cys797 | 2.551 | 1.801 | Met793 2.889, Asp800 2.731, Leu844 3.491 |
| 6JX0 | T790M: Met790, Leu858, Cys797 | 2.530 | 1.795 | Met793 2.830, Val726 2.993, Asp800 3.273 |
| 6LUD | L858R/T790M/C797S: Arg858, Met790, Ser797 | 2.050 | no Cys; Ser797 contact 3.127 | Met793 2.932, Asp800 3.052, Leu844 3.556 |

A fifth wild-type structure, 4ZAU at 2.800 Å, also places osimertinib in the ATP site, with a 3.038 Å contact to Met793 and a 3.272 Å minimum contact to Cys797; its coordinates do not model the covalent bond. Taken together, these coordinates directly establish engagement in wild-type and mutant EGFR. They show that wild-type EGFR is also bound, so the structures do not establish mutant exclusivity or a free-energy difference. The C797S structure shows that the drug can still occupy the pocket while losing the modeled Cys797 covalent contact, which provides a structural mechanism for reduced efficacy without pretending that a distance is an affinity.

## Quantitative selectivity

The PubChem BioAssay records below contain individual IC50 measurements for CID 71496458. I recomputed every wild-type-over-variant ratio from the reported IC50 values. The series deliberately include favorable and unfavorable results.

| Series | Wild type | Exon 19 deletion | L858R | L858R/T790M |
|---|---:|---:|---:|---:|
| Recombinant kinase, 30-min preincubation, AIDs 1896772–1896775 | 34.5 nM | 0.5 nM (69.0-fold) | 1.8 nM (19.2-fold) | 0.8 nM (43.1-fold) |
| Recombinant kinase-Glo, 40 min, AIDs 1382532–1382534 | 0.9 nM | not reported | 1.2 nM (0.75-fold) | 2.4 nM (0.38-fold) |
| Cellular autophosphorylation, sandwich ELISA, AIDs 1289545–1289555 | 150 nM | PC9 56 nM (2.68-fold); HCC827 23 nM (6.52-fold) | 36 nM (4.17-fold) | 15 nM (10.0-fold) |
| Cellular autophosphorylation, 3-h ELISA, AIDs 1321092–1321095 | 73.7 nM | 2.5 nM (29.5-fold) | 4.1 nM (18.0-fold) | 2.5 nM (29.5-fold) |

The favorable series support a real functional preference for the activating mutants, especially in the preincubated recombinant assay and the 3-hour cellular assay. The kinase-Glo series is evidence against a robust intrinsic advantage under those conditions: wild type was slightly more sensitive than L858R, and the double mutant was less sensitive. The cellular series also vary from 2.7-fold to 29.5-fold preference for activating mutants. They use different cell backgrounds and exposure protocols, so the ratios cannot be treated as a single mutation-only effect. The PubChem summary records provide point estimates without replicate variance or confidence intervals.

GDSC2 adds independent cellular convergence. In raw dose-response curves normalized to plate blank and untreated controls, all four activating-only lung-adenocarcinoma models were more inhibited than the mutation-negative group, as reported above. That result makes the selectivity phenotype more convincing than any single assay, but the same cell-background limitation applies.

Selectivity therefore has independent support, while a precise and context-free selectivity constant does not. A quantitative binding claim would require matched purified wild-type and mutant proteins measured under the same ATP concentration, with replicate constants and uncertainty, plus direct covalent-occupancy kinetics. Those measurements are absent from this analysis. Docking was not used and is not treated as binding evidence.

## What would close the remaining gaps

For disease–target causality, the key missing experiment is an isogenic set of lung epithelial cells carrying wild type, exon 19 deletion, or L858R EGFR. Each clone should receive multiple independent EGFR knockouts, matched non-targeting guides, and an EGFR allele that resists the guides. Viability and EGFR-phosphorylation readouts would show whether the mutation changes dependence and whether restoring EGFR reverses the effect. A reciprocal L858R-to-wild-type edit would address the reverse direction.

For target–drug selectivity, the missing measurement is a replicated, same-buffer comparison of purified wild-type and activating-mutant EGFR kinases. Reporting equilibrium constants alone would be inappropriate for an irreversible inhibitor; inactivation kinetics, covalent occupancy over time, and IC50 values at matched ATP concentrations are needed. Replicate measurements would supply confidence intervals for the selectivity ratios, which the public BioAssay point estimates cannot provide.

## Reproducibility

The main scripts and outputs are in `/app/analysis/`:

- `dependency_analysis.py` → `dependency_results.json`, `project_score_model_level.csv`, and `depmap25q2_model_level.csv`.
- `gdsc_dose_response.py` → `gdsc_results.json` and `gdsc_model_level.csv`.
- `analyze_structures.py` → `structure_contacts.json`.
- `analyze_pubchem.py` → `pubchem_selectivity.json` and the raw osimertinib SDF.
- `filter_sanger_mutations.py`, `filter_gdsc2_osimertinib.py`, and `extract_gdsc2_screen_controls.py` document how the retained near-raw records were selected from the large archives.

The Project Score2 and GDSC2 packages contain derived fitness or fitted-response machinery upstream, but the analyses above operate on their published fold-change and raw intensity layers. The 2.8 GB Project Score2 sgRNA-count package was not downloaded or re-normalized, so no claim here depends on a new guide-level count analysis.
