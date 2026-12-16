# PKLR–pyruvate kinase deficiency and mitapivat: an evidence audit

## Summary

The two links require different kinds of evidence. The **disease–target link is biologically strong**: PKLR encodes the erythrocyte/liver pyruvate-kinase isoenzyme, and loss of red-cell pyruvate-kinase activity provides a direct mechanism for inherited red-cell pyruvate kinase deficiency. The **mitapivat–target link is chemically plausible and compatible with direct allosteric activation, but the raw records successfully retrieved in this constrained run do not independently demonstrate binding, activation, or efficacy**. In particular, molecular identity is not evidence of target engagement. No retrieved record contradicts either link; the principal limitation is missing target-engagement and patient-genotype raw data, not negative evidence.

## Data actually used and processing performed

All numerical and molecular descriptions below come from the fetched raw strings and the JavaScript saved with this analysis.

| Record | Processing and observed result | What it does—and does not—establish |
|---|---|---|
| UniProt `P30613` FASTA (`raw.d1`) | Removed the header and whitespace; obtained a **574-residue** sequence. Header: `KPYR_HUMAN`, “Pyruvate kinase PKLR,” human (`OX=9606`), gene `PKLR`. | Independently fixes the protein/gene identity and supplies a sequence suitable for matching structures or variants. A FASTA alone cannot establish inheritance, tissue-specific disease causation, or enzyme kinetics. |
| PubChem name-to-SDF request for mitapivat (`raw.d2`) | Parsed the returned CID **59634741**, 58 atoms, formula **C24H26N4O3S**, and InChIKey **XAYGBKHKBBXDAK-UHFFFAOYSA-N**. | Establishes the chemical identity retrieved under the name mitapivat. It contains no target assay, affinity, activation measurement, or bound pose. |
| RCSB coordinate CIFs `6NN6`, `6V7G`, `6JFA`, and `4G2N` (`raw.d3`, `raw.d5`, `raw.d7`, `raw.d9`) | Parsed titles, experimental methods, UniProt cross-references, entity sequences, and ligand component counts rather than inferring relevance from accession numbers. | These were candidate structural controls. None was a PKLR/mitapivat complex; see the important negative control below. |

### Explicit structural negative control

The candidate accessions were guessed rather than obtained from an allowed target-to-structure search. Direct inspection prevented their accidental use as positive evidence:

- **6NN6**: “Structure of Dot1L-H2BK120ub nucleosome complex,” electron microscopy; not PKLR.
- **6V7G**: its canonical entity sequence begins `MAFSARFPLWLLLGVVLLASVSASFAHSGHSG…` and its UniProt accession is **P50477**, not P30613. Its non-polymer components include benzoic acid and citric acid; no mitapivat was detected.
- **6JFA**: “Met-Ala-Ser bound crystal structure of class I type b peptide deformylase from *Pseudomonas aeruginosa*”; not human PKLR.
- **4G2N**: a putative D-isomer-specific 2-hydroxyacid dehydrogenase from *Polaromonas* sp., UniProt **Q120R1**, with glycerol/chloride components; not PKLR.

Accordingly, **none of the four structures supports a mitapivat–PKLR contact claim**. Their titles or ligand lists must not be cited as structural evidence for this drug pair. This is also a control against treating an arbitrary ligand-containing PDB file as drug-target validation.

### Raw-data access failure

Three additionally requested transcriptomic or variation records were not returned by the tool: `raw.d4`, `raw.d6`, and `raw.d8` were absent. No expression, penetrance, allelic-frequency, or genotype–phenotype statistics were therefore computed. Such numbers are intentionally not invented here.

## Link 1: PKLR to inherited red-cell pyruvate kinase deficiency

### Evidence supporting the link

1. **Molecular identity is unambiguous.** The retrieved 574-aa human protein is explicitly annotated as pyruvate kinase PKLR with gene name PKLR. This anchors the correct molecular entity rather than a generic pyruvate-kinase family member.
2. **The proposed disease mechanism is enzymologically coherent.** Pyruvate kinase catalyzes an ATP-producing step of glycolysis. Because mature erythrocytes depend heavily on glycolysis for ATP, insufficient red-cell enzyme activity can plausibly impair membrane/ion homeostasis and shorten red-cell survival. This supplies a mechanistic bridge from the enzyme to a hemolytic red-cell phenotype.
3. **The isoform assignment is specific.** The retrieved protein is the PKLR product, allowing the disease hypothesis to be distinguished from simply “any pyruvate kinase.” A rigorous clinical test would require erythrocyte-relevant PKLR variants/activity and appropriate controls.

### What this run did not prove

No retrieved raw variant table, pedigree, patient erythrocyte enzyme assay, or population-frequency file was available. Consequently, this analysis does **not independently quantify** variant pathogenicity, segregation, penetrance, recessive inheritance, genotype–phenotype correlation, or clinical expressivity. The FASTA annotation and physiological reasoning cannot substitute for those measurements.

### Contradictory or inconclusive aspects

There is no raw negative genetic or enzymatic result here. The limiting point is evidential scope: unrelated PDB entries and absent variation data neither refute nor establish the inherited disease association. The link should be described as mechanistically strong, but its patient-level genetic support remains unaudited in this run.

## Link 2: mitapivat to erythrocyte pyruvate kinase

### Evidence supporting the link

The PubChem SDF resolves mitapivat to one inspectable small-molecule record. That permits exact chemical matching if a future coordinate file or assay table supplies the same identity. The compound’s molecular identity and the enzyme’s sequence are therefore both anchored.

However, **no successfully retrieved record contains a PKLR–mitapivat complex or a direct biochemical activity measurement**. Thus the executed analysis establishes only identity readiness, not direct binding. In particular:

- formula, atom count, and InChIKey do not show affinity;
- a 2D SDF does not supply a bound conformation;
- none of the four examined structures contains the target–drug pair;
- no dose–response, control-enzyme, thermal-shift, kinetic, cellular-activation, or mutant-rescue data were available.

### What the link would establish if directly demonstrated

A credible enzyme assay comparing basal activity with mitapivat-treated activity, including concentration response and appropriate inactive/vehicle controls, could establish **direct activation rather than inhibition**. A target-matched ligand structure could establish physical engagement and an allosteric binding pose, while kinetic experiments would be needed to distinguish increased apparent substrate affinity, increased maximal activity, stabilization, or a mixture of these effects. The present raw files establish none of those effect sizes.

### Contradictory or inconclusive aspects

There is no observed incompatible ligand pose, no negative assay, and no measured selectivity counterexample. The proper verdict is therefore **inconclusive from retrieved raw evidence**, not “disproved.” The strongest available conclusion is that mitapivat’s proposed role as a direct PKLR activator remains untested by this run.

## Interpretation across both links

The links are logically chained: an inherited deficiency mechanism makes restoring red-cell pyruvate-kinase function a plausible therapeutic idea, while direct activation by mitapivat would connect the small molecule to that mechanism. But they are **not interchangeable evidence**. Strong genetics would not prove that mitapivat binds or activates the enzyme, and a beautiful enzyme-activation assay would not by itself prove clinical benefit or explain genotype-dependent responses.

This analysis supports the enzyme/disease mechanism at the level of target identity and red-cell glycolytic plausibility. It does not independently verify patient genetics, target engagement, allosteric activation, tissue selectivity, or therapeutic efficacy. Claims such as “mitapivat binds at a specified PKLR site,” “restores every deficient variant,” “raises enzyme activity by a stated fold,” or “has proven clinical efficacy” would exceed these data. The next decisive raw inputs would be patient PKLR genotypes with erythrocyte activity and phenotypes, plus paired PKLR enzyme kinetics or a genuinely PKLR-matched mitapivat coordinate record; unrelated structures must remain excluded as they were here.