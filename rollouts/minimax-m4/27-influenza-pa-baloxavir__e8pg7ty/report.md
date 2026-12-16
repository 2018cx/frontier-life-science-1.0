# Influenza PA endonuclease and baloxavir: evidence rebuilt from primary data

## Executive verdict

| Link | Verdict | Evidence strength | Main limitation |
|---|---|---|---|
| Disease → PA N-terminal endonuclease | The PA N-terminal domain is a strongly conserved, structurally coherent viral nuclease target across influenza A and B. Its metal-binding core is nearly invariant. Essentiality is plausible and strongly inferred, but not directly demonstrated by the raw data analyzed. | **Strong independent convergence for conservation and catalytic architecture; moderate prediction/structural inference for essentiality.** | No controlled PA catalytic-mutant reverse-genetics rescue, PA deep mutational scan, or matched enzyme-dead mutant dataset was found in the allowed raw archives. |
| PA endonuclease → baloxavir | Yes. The deposited coordinates directly show baloxavir acid, not baloxavir marboxil, in the PA endonuclease metal center. The interaction is reproducible across influenza A and B structures. | **Direct structural measurement, with independent coordinate convergence and a controlled treatment-perturbation signal.** | The structures do not measure affinity, inhibition, or intracellular prodrug conversion. Mutant complexes still retain ligand, so structural contact loss cannot be converted into a binding constant. |

The two links should not be assigned the same strength. The target–drug link reaches direct measurement. The disease–target link reaches strong conservation and structural evidence, but not a causal essentiality test.

## Data and processing

### Sequence conservation

The broad sequence set was the NCBI Influenza FTP protein archive (`influenza.faa.gz`, 35,701,439 bytes; 1,115,382 protein records). I extracted full-length PA candidates using header text, length 680–760 residues, and sequence similarity to PA references, then required an unambiguous amino-acid sequence. This yielded 81,141 candidates: 69,896 influenza A and 11,245 influenza B. After exact deduplication and alignment QC, the primary set contained 25,485 unique sequences: 23,259 A and 2,226 B, representing 68,065 and 10,882 clean full-length records, respectively.

The A set contained 22,626 distinct strain labels, 17,509 subtype-labeled sequences, and 121 distinct H/N combinations. Parseable collection years spanned 1902–2020. The B set contained 2,136 strain labels, with years spanning 1940–2020. These are surveillance records, not a random sample of viral diversity, so I report both unique-sequence and record-weighted statistics. The B sample is also substantially smaller than the A sample.

Sequences were globally aligned to full-length references C3W5S0 (A/California/04/2009) and Q5V8Z9 (B/Memphis/13/2003). Alignment QC required at least 90% coverage and at least 50% identity across reference positions 1–198, which cover the crystallized N-terminal domain. A current UniProt query was used as a sensitivity set: 1,762 A and 50 B records passed the same length, sequence, and alignment filters, corresponding to 708 and 25 unique sequences. The NCBI archive is a 2020 snapshot; the UniProt set is current but much smaller.

Primary outputs are [pa_conservation_A.tsv](../analysis/ncbi/pa_conservation_A.tsv), [pa_conservation_B.tsv](../analysis/ncbi/pa_conservation_B.tsv), [pa_diversity_summary.tsv](../analysis/ncbi/pa_diversity_summary.tsv), and [pa_key_variant_frequencies.tsv](../analysis/ncbi/pa_key_variant_frequencies.tsv).

### Structures and chemical identity

An RCSB chemical-component search for “baloxavir” returned 14 coordinate entries containing ligand E4Z. Nine are influenza PA endonuclease structures: 6FS6, 6FS7, 6FS8, 6FS9, 7K0W, 7KAF, 7KBC, 8T5V, and 8T5W. Their resolutions range from 1.65 to 2.29 Å. The other five are non-influenza viral cap-snatching endonuclease complexes.

Chemical identity was checked from the chemical-component dictionary and PubChem, not from an entry title. E4Z and PubChem CID 124081876 have the same formula, C24H19F2N3O4S, and exactly the same InChIKey, `FIDLLEYNNRGVFR-CTNGQTDRSA-N`. PubChem CID 124081896 is baloxavir marboxil, C27H23F2N3O7S, with a different InChIKey and six additional heavy atoms. The coordinate ligand is therefore the active acid form; no marboxil-bound PA structure appeared among these entries.

For every coordinate copy, I calculated heavy-atom contacts, metal contacts, and pocket membership directly from the PDB coordinates. Alternate conformer A was selected, hydrogens were excluded, and a ligand was classified as active-site only if it was within 3 Å of a deposited Mn ion. This produced 20 active-site ligand copies. A second E4Z molecule in 8T5W was 13.745 Å from the nearest metal and was excluded. Most structures lack ligand hydrogens, so polar contacts are reported as heavy-atom geometry rather than assigned hydrogen bonds.

Protein and ligand poses were compared by Kabsch superposition on common Cα atoms. The structural scripts and outputs are [structure_contacts.py](../analysis/structure_contacts.py), [structure_pocket_residues.tsv](../analysis/structure_pocket_residues.tsv), [structure_metal_contacts.tsv](../analysis/structure_metal_contacts.tsv), [structure_rmsd.tsv](../analysis/structure_rmsd.tsv), and [matched_structure_rmsd.tsv](../analysis/matched_structure_rmsd.tsv).

### Treatment-linked raw sequencing

Two ENA datasets were analyzed.

1. **PRJNA1416403, controlled H5N1 mouse experiment.** All 38 paired-end runs were downloaded. The samples came from one isolate, A/lesser scaup/Georgia/W22-145E/2022(H5N1), and included 6 baloxavir-treated samples, 10 untreated controls, and 22 samples from oseltamivir-, favipiravir-, or amantadine-treated animals. Brain and lung were represented. I built a PA consensus from the 32 non-baloxavir samples, iterated mapping until the consensus stabilized, and counted overlapping paired mates once per fragment. Bases were required to have Q≥20. The mapper is an ungapped exact-seed/local-diagonal method, appropriate for SNVs but not indels.

2. **PRJNA573567, serial clinical isolates.** I downloaded read 1 for all 138 runs belonging to 39 patients with more than one ordered isolate suffix. I counted exact local probes spanning PA codon 38, using subtype-specific flanking sequence. For H3N2, four local sequence contexts were required because the initial reference context did not match the clinical reads. Seven major-variant time points were also checked in read 2. The public sample records do not contain a per-sample treatment field, and the suffix units are not defined. This dataset therefore supports serial human emergence, not sample-level proof of drug exposure.

The mouse analysis is in [i38_sample_counts.tsv](../analysis/ena/PRJNA1416403/i38_sample_counts.tsv), [i38_stats.log](../analysis/ena/PRJNA1416403/i38_stats.log), and [i38_read_validation.tsv](../analysis/ena/PRJNA1416403/i38_read_validation.tsv). The clinical analysis is in [serial_series_summary.tsv](../analysis/ena/PRJNA573567/serial_series_summary.tsv), [i38_screen.tsv](../analysis/ena/PRJNA573567/i38_screen.tsv), [i38_screen_H3N2.tsv](../analysis/ena/PRJNA573567/i38_screen_H3N2.tsv), and [i38_r2_validation.tsv](../analysis/ena/PRJNA573567/i38_r2_validation.tsv).

### Excluded sources

No publication abstract, DOI, PubMed/Europe PMC record, Open Targets, DrugBank, DGIdb, STRING, KEGG/Reactome, ChEMBL, BindingDB, or Wikipedia conclusion was used. PubChem was used for chemical identity and structures. Its 174 baloxavir-linked assay records comprised 166 ChEMBL imports, 2 BindingDB imports, and 6 unrelated NCGC screens; none was used as target or activity evidence.

## Link 1: influenza disease → PA N-terminal endonuclease

### Evidence for a conserved catalytic target

The structures reveal a two-metal nuclease center. In influenza A, the first Mn is coordinated by H41 NE2, D108 OD2, an E119 carboxylate oxygen, and the I120 backbone carbonyl; the second is coordinated by E80 and D108. D108 bridges the two metals. The corresponding influenza B residues are H41, E81, D109, E120, and the V121 backbone carbonyl. These assignments come from metal–oxygen/nitrogen distances in the coordinates, not from a curated active-site annotation.

The side-chain metal ligands are among the most conserved positions in the domain:

| Type | Residues | Unique-sequence consensus range | Record-weighted consensus range |
|---|---|---:|---:|
| A | H41, E80, D108, E119 | 99.944–99.974% | 99.979–99.990% |
| B | H41, E81, D109, E120 | 99.955–100% | 99.991–100% |

The A and B N-terminal sequences are only 34.7% identical over 196 aligned positions, yet their Cα structures superimpose with an RMSD of 1.843 Å over 168 mapped residues. Their baloxavir poses differ by only 0.971 Å after that superposition. This is strong structural convergence despite low sequence identity.

The conservation result is not confined to one lineage. The A set includes 121 H/N combinations and more than 22,000 strain labels. The same four side-chain metal ligands remain near-invariant in both unique-sequence and record-weighted analyses. This is the strongest disease–target evidence in the available raw data.

![PA conservation](../analysis/figures/pa_conservation.png)

### Evidence against perfect conservation

The binding pocket is not invariant. In influenza A, A20 is consensus in 93.1% of unique sequences, Y24 in 95.3%, and A37 in 94.9%; A20T, Y24H, and A37S are common alternatives. I120, which contributes its backbone carbonyl to the metal center, is 99.3% consensus. Thus, the catalytic metal geometry is much more conserved than the surrounding hydrophobic pocket.

The B conservation estimates are based on 2,226 unique sequences and should not be overinterpreted as universal invariance. The current UniProt sensitivity set is smaller still. Absence of a substitution in these sets is not proof that it cannot occur.

### Essentiality assessment

Near-invariance of a metal-coordination network, conservation across more than a century of isolates, and the same fold in influenza A and B are consistent with strong purifying selection and an essential catalytic function. They do not constitute a direct essentiality experiment.

I searched GEO, ENA, GitHub, and Zenodo for raw PA deep mutational scanning, catalytic-mutant rescue, or matched H41/E80/D108/E119 perturbation data. The searches found PA-X host-response studies, an RNA-display PA experiment, and unrelated host-factor screens, but no dataset that perturbs the PA endonuclease catalytic residues and measures rescue with appropriate controls. The search record is summarized in [data_source_search.tsv](../analysis/data_source_search.tsv).

**Link 1 conclusion:** the PA N-terminal endonuclease is a strongly conserved and structurally coherent target across influenza A and B. The raw evidence supports an essential-looking catalytic core, but the essentiality component remains a strong inference rather than a demonstrated causal link. The missing observation is a controlled catalytic-mutant experiment, ideally an isogenic rescue or a complete PA N-terminal mutational scan with replication and protein-expression controls.

## Link 2: PA endonuclease → baloxavir

### Direct engagement and interaction mode

All nine influenza structures contain E4Z in the two-Mn center. Across the 20 active-site copies, ligand O1 is 1.985–2.250 Å from the first Mn, O2 is 2.136–2.493 Å from the first Mn and 1.990–2.460 Å from the second, and O3 is 1.910–2.407 Å from the second. The chemical-component bond table identifies O2 as the hydroxyl oxygen. It therefore bridges both metals, while O1 and O3 are the adjacent carbonyl oxygens. This is a tridentate metal-chelating interaction, not a docking prediction.

The pose is highly reproducible. Relative to 6FS6 chain A, the 16 other influenza A ligand copies have heavy-atom RMSDs of 0.088–0.598 Å (median 0.187 Å). The two other influenza B copies have RMSDs of 0.179 and 0.355 Å relative to 6FS8 chain A. The cross-type A/B ligand RMSD is 0.971 Å. These values include different crystal forms, loop-truncated constructs, and mutant proteins.

The core influenza A pocket comprises A20, M21, Y24, E26, K34, A37, I38, H41, E80, D108, E119, I120, Y130, and K134. The mapped influenza B pocket comprises T20, M21, F24, E26, M34, N37, I38, H41, E81, R85, D109, E120, V121, Y131, and K135. The same residue-38 hydrophobic surface and the same metal center are used in both types.

Polar heavy-atom geometry includes K134/K135 NZ to ligand O1 at approximately 2.77–3.12 Å in wild-type structures and E80/E81 carboxylate oxygen to O3 at approximately 2.55–3.18 Å. Because most coordinates do not contain hydrogens and the metal/protonation state is not resolved, these are reported as polar contacts rather than assigned hydrogen bonds. The crystals contain Mn; they do not establish which metal or protonation state dominates in infected cells.

### Structural sensitivity to variants

The coordinate set contains matched wild-type and variant complexes. Mutations were called by aligning each construct sequence to its full-length reference, rather than relying on the entry title.

| Variant comparison | Direct structural change | Ligand pose RMSD | Interpretation |
|---|---|---:|---|
| A I38T, 6FS6 → 6FS7 | I38 heavy-atom pairs within 5 Å fall from 45.7 to 27.0; within 4 Å from 12.0 to 9.0 | 0.166 Å | Local hydrophobic contact loss; ligand remains in the same pose. |
| A I38T, 7K0W → 7KAF | Pairs within 5 Å fall from 45 to 26 | 0.234 Å | Independent construct reproduces the contact loss. |
| B I38T, 6FS8 → 6FS9 | Pairs within 5 Å fall from 40.5 to 21; within 4 Å from 10.5 to 3 | 0.355 Å | The same local effect occurs in influenza B. |
| A E119D, 7K0W → 7KBC | E119 minimum ligand distance changes from 2.707 to 4.106 Å; the K134 NZ–O1 distance changes from 2.773 to 3.607 Å; D119 is 3.161 Å from Mn | 0.265 Å | Loss of a direct ligand and metal contact; ligand is still present. |
| A A36V, 7K0W → 8T5V | Residue 36 is 6.68 Å from ligand and has no heavy-atom contact within 5 Å | 0.775 Å | No direct structural mechanism is supported; the larger pose difference is descriptive only. |

The I38T structures therefore support a local contact penalty, not binding loss. The E119D structure supports a direct perturbation of the metal/ligand network. Neither structure supplies a Kd or inhibition constant. A36V should not be promoted to a direct pocket-contact mechanism from these coordinates.

### Natural variation at structurally important sites

In the NCBI sequence set, I38T is rare: 5 of 23,257 non-gap unique influenza A sequences and 0 of 2,226 influenza B sequences. I38L occurs in 13 A sequences, I38V in 80, and I38M in 10. E119D occurs in 4 A sequences, and A36V in 9. Record-weighted frequencies are even lower. The current UniProt sensitivity set contained no I38T or E119D, one A36V, and five I38V records. These counts show that the structurally tested variants are naturally possible but uncommon, not that they are treatment-derived.

The common A20T, Y24H, and A37S substitutions occur at ligand-contact positions but have no matched baloxavir structures in the analyzed set. Their effects remain unknown.

### Controlled treatment perturbation

The H5N1 mouse dataset provides the strongest raw functional evidence for treatment-linked PA evolution. Four of six baloxavir-treated samples carried a high-frequency I38 substitution:

| Sample | Tissue | Variant | Supporting fragments / depth | Fraction |
|---|---|---|---:|---:|
| SRR37089540 | Brain | I38L | 2,751 / 2,863 | 96.1% |
| SRR37089539 | Lung | I38L | 1,370 / 1,397 | 98.1% |
| SRR37089508 | Brain | I38L | 28 / 131 | 21.4% |
| SRR37089517 | Lung | I38V | 57 / 141 | 40.4% |

The other two baloxavir samples had no I38L/V reads. None of the 32 untreated or other-drug samples met the analysis call threshold of at least 5% and at least 10 supporting fragments; the maximum I38L/V fraction among those 32 was 0.649%. The sample-level comparison was 4/6 versus 0/32 (Fisher exact p=2.03×10^-4); against the 10 untreated controls it was 4/6 versus 0/10 (p=0.00824). Restricting non-baloxavir samples to I38 depth of at least 100 gave 4/6 versus 0/29 (p=2.86×10^-4). Each tissue alone was underpowered: 2/3 treated versus 0/5 control in both brain and lung (p=0.107 each).

The signal is not a single-read or strand artifact. In the four positive samples, alternate bases were supported by both read orientations and both mates. Mean alternate-base qualities were 37.4–38.3. When both mates covered codon 38, 21–1,998 fragments per sample had both mates carrying the alternate base, with 0–1 discordant fragments.

![Controlled I38 selection](../analysis/figures/i38_controlled_selection.png)

This is a controlled perturbation with tissue-matched and drug-specificity controls. It supports treatment-associated selection of PA I38L/V. It does not prove that the substitutions arose de novo in each mouse: the inoculum was not sequenced here, and I38L/V are naturally observed in influenza A. The strongest conservative statement is that baloxavir treatment was associated with expansion of I38L/V from below the call threshold in all controls to 21–98% in four treated animals.

### Serial human isolates

In the 39 multi-timepoint clinical series, the earliest ordered isolate was usually almost entirely I38. Eight series later contained a major substitution at I38, defined as at least 5% at a time point with at least 100 probe-positive reads. Four were H1N1pdm and four H3N2. Among the dominant alternate calls at those time points, 13 were I38T, one I38M, and one I38S. Example trajectories include I38T rising from below 0.2% at the earliest isolate to 73.9% and 94.2% in KK001, and from about 0.03% to 31.2% and 35.2% in GR113.

Seven major-variant time points were checked in read 2; I38 fractions agreed between mates within 1.02 percentage points. This argues against a read-1-specific artifact.

The public project is a baloxavir-focused clinical isolate collection, but the sample records do not state which individual time points were before or after dosing. The suffix is ordered but its units are undefined. These data support serial emergence of I38 substitutions in humans; they do not independently establish treatment causality or transmission.

### Evidence against and limitations

- The I38T, E119D, and A36V structures still contain baloxavir acid. Structural contact loss is therefore not evidence of complete loss of binding.
- I found no allowed raw dataset that supplied matched Kd, Ki, or IC50 values for wild type and I38T/L/V, E119D, or A36V.
- Five of the 14 E4Z-bound PDB entries are non-influenza cap-snatching endonuclease complexes. The metal-chelating interaction is therefore not uniquely influenza-specific.
- The structures establish engagement by baloxavir acid. They do not measure conversion of marboxil to the acid in cells or patients.
- The mouse experiment has only six baloxavir samples, no pre-dose inoculum sequence, and no sample-level evidence of randomization or blinding in the public metadata.
- The clinical screen used exact local probes rather than full-genome assembly and analyzed only the 39 multi-timepoint series. It can miss variants with altered flanking sequence.

**Link 2 conclusion:** direct engagement is established at the coordinate level. Baloxavir acid occupies the two-metal PA endonuclease center, chelates both Mn ions through O1/O2/O3, and reproduces the same pose across influenza A and B. I38T and E119D directly alter local contacts in matched structures. Controlled mouse treatment is associated with strong selection of I38L/V, and serial human isolates show repeated I38T/M/S emergence. The structural and sequencing evidence converges, but biochemical affinity/inhibition for each variant remains the missing observation.

## Overall conclusion

The PA N-terminal endonuclease is a well-supported, conserved influenza A/B target, with a nearly invariant metal-binding core and a shared three-dimensional active site. The raw evidence does not directly prove that every catalytic residue is essential, so the disease–target link should be rated strong for conservation and targetability but only moderate for essentiality.

Baloxavir acid directly engages that target in the metal center. The target–drug link is strong: it includes exact chemical identity, 20 active-site coordinate copies across nine influenza entries, residue-level contacts, matched variant structures, a controlled treatment-selection signal, and serial human observations. The principal unresolved questions are quantitative variant affinity, the origin of the selected variants in the mouse inoculum, sample-level treatment timing in the clinical series, and intracellular conversion of the marboxil form.

The analysis artifacts and command-level outputs are indexed in [analysis/README.md](../analysis/README.md).
