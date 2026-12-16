# KLKB1–HAE and lanadelumab–KLKB1: limited raw-data audit

## Scope and outcome

This pilot did **not** establish either requested link. The available fetches were sufficient to verify protein identities and to reject several incorrectly guessed structural accessions, but not to perform a valid genetic, protease-cascade, antibody-interface, enzymatic, or selectivity analysis. I therefore report both links as **unresolved in this analysis**, rather than inferring support from background knowledge or from the drug/target names.

## Data actually retrieved and checks performed

| Raw input | Observed identity / use |
|---|---|
| UniProt `P03952.fasta` (`raw.d1`, 733 bytes returned) | Header identifies human plasma kallikrein, `GN=KLKB1`; provides the reviewed protein sequence. |
| UniProt `P03951.fasta` (`raw.d10`, 721 bytes returned) | Header identifies human coagulation factor XI, `GN=F11`; intended as a closely related protease sequence control. |
| `6H7C.cif` (`raw.d2`) | Rejected: the deposited citation/entity text identifies a tRNA guanine transglycosylase H333A mutant, not a kallikrein–antibody complex. |
| `6H7D.cif` (`raw.d4`) | Rejected: entity text identifies sugar transport protein 10 / hexose transporter 10. |
| `6P8Z.cif` (`raw.d5`) | Rejected: entity text identifies KRAS. |
| `6PUN.cif` (`raw.d7`) | Rejected: title identifies an FBF-2/LST-1/RNA ternary complex. |
| `7N3I.cif` (`raw.d9`) | Retrieved but not substantively analysed; it must not be treated as evidence for either link. |

The identity checks were direct string/entity inspection of the returned CIF text. This negative accession control prevented unrelated coordinates from being repurposed as an antibody-interface model.

## Link 1: KLKB1 in hereditary angioedema

**Evidence generated here: none beyond target sequence identity.**

The UniProt record establishes which human sequence was retrieved; it does not establish disease causality, tissue specificity, biochemical activity in HAE, or specificity relative to generic coagulation proteases. No patient genotypes, ClinVar/gnomAD records, HAE-associated variant table, raw proteomic measurements, kinin measurements, protease activity assays, or controlled perturbation data were analysed. Consequently:

- No human-genetic association or causal estimate was calculated.
- No kallikrein–kininogen–bradykinin cascade measurement was tested.
- No comparison against factor XI or other coagulation proteases was completed.
- Disease association, causality, and protease specificity remain unsupported **by this analysis**; this is not evidence against the biological hypothesis.

**Strongest missing observations:** independently curated rare KLKB1 variants with HAE phenotypes and segregation/functional follow-up; and paired patient/control measurements showing a KLKB1-dependent biochemical change, with factor XI and other proteases measured as controls. Genetic association alone would still not establish pathway causality.

## Link 2: direct lanadelumab engagement of KLKB1

**Evidence generated here: none.**

No verified lanadelumab–KLKB1 coordinate file, antibody variable-domain sequence, epitope mapping measurements, affinity measurements, competition experiment, or enzyme-inhibition assay was obtained. The inspected CIF entries were unrelated and were excluded. Therefore there is no executed analysis from which to report:

- a measured antibody–antigen interface or contact residues;
- an epitope or CDR footprint;
- active-site/occlusion versus allosteric blockade;
- affinity or binding kinetics;
- inhibition potency or mechanism;
- selectivity against factor XI or other human serine proteases.

A sequence-based epitope prediction or docking model would not repair this gap and was not used. **Direct binding and interface evidence is missing**, so no claim of direct engagement, measured blockade, or selectivity is made.

## Controls and limitations

The useful control performed was structural-accession identity validation: four guessed entries were explicitly rejected on deposited title/entity evidence. This controls against false-positive structural evidence but does not substitute for a positive complex or a biochemical selectivity panel. The factor XI FASTA was retrieved as a comparator, but no executed alignment or selectivity inference is claimed.

## Evidence grading and conclusion

- **Disease–target (HAE–KLKB1): ungraded / not tested.** No association, perturbation-with-controls, causal, or independent-convergence level can be assigned from these raw data.
- **Target–drug (KLKB1–lanadelumab): ungraded / not tested.** No direct measurement or measured interface was obtained.
- **Overall:** inconclusive pilot, not a negative result about HAE biology or lanadelumab pharmacology. The missing decisive observations are HAE-linked human genetic/functional data with cascade controls, and a verified lanadelumab–KLKB1 complex plus orthogonal binding, controlled enzymatic inhibition, and related-protease counterscreens.