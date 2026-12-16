# PTGS1/PTGS2 in acute inflammatory pain and fever, and ibuprofen engagement

## Conclusion

The public measurements analyzed here support two parts of the chain, but do not complete it. Inflammatory challenge produces a large hypothalamic **Ptgs2** response in a controlled mouse experiment, and ibuprofen is directly observed in the active sites of both COX-1 and COX-2 structures. The data do **not** establish that COX activity causes acute nociceptor sensitization or the hypothalamic set-point shift, and they do **not** provide a defensible ibuprofen COX-1/COX-2 selectivity ratio.

| Proposed link | Highest supported strength | Assessment |
|---|---|---|
| Inflammation → hypothalamic Ptgs2 expression | Perturbation with time-matched saline and restraint controls | Supported at the transcript level; positive inflammatory controls respond. Two replicates per condition limit significance. |
| COX/PGE2 → acute nociceptor sensitization | Perturbation with controls, but inconclusive | Direct PGE2 treatment gives a coordinated sodium-channel trend that does not pass the corrected permutation test. No raw acute electrophysiological phenotype was available. |
| COX/PGE2 → fever set-point shift | Not measured | No body-temperature, local PGE2, set-point, or rescue measurement was analyzed. |
| Ibuprofen → COX-1/COX-2 binding | Direct structural measurement with multiple entries | Strong evidence for binding to both isoforms in crystallo. This is not a solution affinity or an in-vivo occupancy measurement. |
| Ibuprofen → functional COX inhibition and isoform selectivity | Unresolved from the data used | Active-site occupancy is consistent with inhibition, but no admissible raw concentration–response curves were retrieved. No IC50/Ki or selectivity ratio is claimed. |

![Evidence summary](../analysis/figures/evidence_summary.png)

*Figure 1. (A) Minimum ibuprofen–protein heavy-atom distances to the catalytic arginine and tyrosine in five deposited ligand copies. (B) Hypothalamic Ptgs2 average-difference signals with individual GEO replicate values and group means. (C) Sodium-channel responses to direct PGE2 treatment; the set-level permutation result is shown rather than only selected significant genes.*

## Data and provenance

All data were accessed on 2026-12-14. Literature summaries, drug labels, pathway annotations, and curated activity claims were not used as evidence. ChEMBL-sourced or literature-extracted assay values encountered during the PubChem availability check were excluded from every calculation below.

| Source | Primary data used | Role |
|---|---|---|
| PubChem CID 3672 | [2D SDF](https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/3672/record/SDF?record_type=2d) and identity properties | Drug identity, formula, molecular weight, and stereochemistry |
| PDB [1EQG](https://www.ebi.ac.uk/pdbe/entry-files/download/1eqg.cif) | Deposited mmCIF coordinates | Ovine COX-1–ibuprofen complex, 2.61 Å, two IBP copies |
| PDB [4PH9](https://www.ebi.ac.uk/pdbe/entry-files/download/4ph9.cif) | Deposited mmCIF coordinates | Mouse COX-2–ibuprofen complex, 1.81 Å, two IBP copies |
| PDB [4RS0](https://www.ebi.ac.uk/pdbe/entry-files/download/4rs0.cif) | Deposited mmCIF coordinates | Supporting mouse H90W COX-2 structure with S-ibuprofen, 2.807 Å, one copy |
| GEO GSE161764 | Raw featureCounts matrix, eight samples | Mouse DRG neurons before and after carrageenan; two replicates at days 0, 1, 3, and 30 |
| GEO GSE268606 | Gene-level FPKM workbook, 11 samples | Direct overnight 1 µM PGE2 treatment of cultured rat DRG neurons; untreated n=3, PGE2 n=4, Schwann-cell conditioned medium n=4 |
| GEO GSE268585 | Expected-count matrix, eight samples | Human iPSC-derived sensory neurons; inflammatory soup or matched control, two cell lines and two replicates per condition |
| GEO GSE367 | Probe-level GEO average-difference values and GPL81 annotation, 12 samples | Mouse paraventricular hypothalamus after saline, LPS, or restraint stress at 1 and 3 hours; two replicates per condition |

The GSE367 analysis used the deposited probe-level average differences, which are nearer to raw measurements than series-level summaries but are not a new CEL-level normalization. The GSE268606 experiment supplied normalized FPKM rather than raw counts. These limitations are carried into the interpretation.

## Link 1: cyclooxygenases, prostaglandins, and disease

### Acute inflammatory pain

**Carrageenan perturbation.** I normalized the GSE161764 counts with median-of-ratios size factors (range 0.755–1.259), calculated log2 CPM with a 0.5 pseudocount, and fit a four-time-point ordinary least-squares model. Day 0 came from naïve untreated mice, not a vehicle-injected sham. Residual degrees of freedom were four. Across 15,454 genes passing the expression filter, no gene had day-1 FDR q < 0.05.

The direct cyclooxygenase results do not support neuronal induction in this model:

| Gene | Day 0 mean CPM | Day 1 mean CPM | Day 1 vs day 0 log2FC | FDR q |
|---|---:|---:|---:|---:|
| Ptgs1 | 2.457 | 2.022 | −0.229 | 0.999 |
| Ptgs2 | 0.215 | 0.200 | −0.025 (descriptive) | Not tested because it failed the expression filter |

This is **absence of detected induction**, not proof that COX is absent from the intact DRG. Two replicates per time point, the purified-neuron preparation, and the lack of a vehicle-injected control prevent a stronger negative conclusion. A non-neuronal prostaglandin source remains possible.

**Direct PGE2 perturbation.** GSE268606 tests whether PGE2 itself can alter nociceptor transcription. I analyzed log2(FPKM+1) with a three-group model and eight residual degrees of freedom, testing 11,956 genes and controlling FDR across all of them. No gene met q < 0.05 with absolute log2FC > 0.5.

There was, however, a coordinated directional trend in the 12 tested sodium-channel genes:

- The set mean PGE2-versus-untreated effect was **0.613 log2 units**.
- *Scn10a* increased from mean FPKM 20.003 to 56.138 (log2FC 1.281, q = 0.580).
- *Scn9a* increased from 13.527 to 28.018 (log2FC 0.820, q = 0.583).
- In 5,000 permutations preserving the 3/4/4 sample design, the sodium-channel set gave **p = 0.0734**, or **p = 0.147** after Bonferroni correction for the two permutation tests reported here.

This is an inconclusive perturbation result. It does not demonstrate acute nociceptor sensitization, and the overnight developmental culture context is not an acute pain model. The correlation between PGE2 and conditioned-medium response estimates was r = 0.827, but its label-permutation p value was 0.122 (0.245 after the same correction), so it is not presented as independent convergence.

**Human inflammatory-soup control.** In GSE268585, I normalized expected counts and fit treatment while adjusting for cell-line/batch. None of 12,446 tested genes passed FDR q < 0.05. For example, *SCN9A* had log2FC 0.275 and *SCN2A* had log2FC 0.186, both with q = 0.999. This argues against a robust transcriptional response in this simplified culture model. It does not test action-potential firing, and the soup contains mediators in addition to PGE2, so it neither isolates COX nor excludes acute sensitization in intact tissue.

**Strength and missing observation:** the nociceptor link reaches perturbation-with-controls at the transcriptional level, but remains weak and context-dependent for acute sensitization. The decisive missing observation is a within-neuron functional measurement—for example, current-clamp firing or threshold before and after PGE2 or COX inhibition—with vehicle controls, cell-specific *Ptgs1/Ptgs2* perturbation, and rescue by downstream PGE2 or receptor activation. Local PGE2 concentration and behavioral nociceptive thresholds would be needed to connect that measurement to acute pain.

### Fever and hypothalamic set point

GSE367 provides a controlled inflammatory perturbation in paraventricular hypothalamus. I mapped GPL81 probes to gene symbols, retained the highest-mean-signal probe per gene, and compared LPS with time-matched saline using Welch tests. Restraint stress served as a separate challenge control. FDR correction was applied across the 22 targeted genes in each contrast.

| Condition | Ptgs2 mean average-difference signal | Challenge minus saline | Raw p | q across 22 targeted genes |
|---|---:|---:|---:|---:|
| Saline, 1 h | 4.0 | — | — | — |
| LPS, 1 h | 117.5 | +113.5 | 0.111 | 0.497 |
| Restraint, 1 h | 22.5 | +18.5 | 0.374 | 0.747 |
| Saline, 3 h | 4.0 | — | — | — |
| LPS, 3 h | 77.0 | +73.0 | 0.0227 | 0.163 |
| Restraint, 3 h | 13.0 | +9.0 | 0.297 | 0.582 |

The two individual 3-hour LPS values were 75 and 79, compared with saline values of 9 and −1. The experiment responded to inflammatory challenge: at 3 hours, *Cxcl10* increased by 854.5 signal units (raw p = 0.000586, q = 0.0129). *Ptgs1* did not show a comparable LPS-specific increase, although negative baseline average-difference values limit interpretation of its fold change.

This supports **LPS-induced hypothalamic Ptgs2 transcription with controls**, not fever causality. The average-difference signal is not a PGE2 concentration, and no body temperature was measured. Restraint controls also do not substitute for a COX-specific genetic or pharmacological control.

The missing causal observation is a simultaneous body-temperature and local-PGE2 experiment with hypothalamic *Ptgs2* loss or acute COX inhibition, appropriate vehicle and inflammatory controls, and rescue with PGE2 or the relevant prostaglandin-receptor agonist. That would test whether the transcript response is necessary for the set-point shift.

## Link 2: ibuprofen engagement of PTGS1 and PTGS2

### Drug identity

RDKit independently read the PubChem SDF and obtained formula C13H18O2, molecular weight 206.285, one hydrogen-bond donor, two acceptors, and one unassigned stereocenter. PubChem records molecular weight 206.28 and identifies CID 3672 as “Ibuprofen, (+-)-.” The SDF and PubChem connectivity encode the same molecule. No stereochemistry was inferred for PDB entries merely described as “IBUPROFEN”; 4RS0 explicitly contains S-ibuprofen.

### Direct structural binding

I used only deposited coordinates, without docking. For every IBP copy in model 1, I measured heavy-atom distances to protein residues and retained contacts within 4 Å. Oxygen-to-protein-N/O proximity within 3.5 Å was recorded separately, without assigning hydrogen-bond geometry or angles.

| Entry | Protein | Resolution / R-free | IBP copies | Key minimum distances |
|---|---|---:|---:|---|
| 1EQG | Ovine COX-1 | 2.61 Å / 0.250 | 2 | Tyr355: 2.783 and 2.652 Å; Arg120: 2.835 and 2.703 Å |
| 4PH9 | Mouse COX-2 | 1.81 Å / 0.197 | 2 | Tyr356: 2.424 and 2.439 Å; Arg121: 2.972 and 2.708 Å |
| 4RS0 | Mouse H90W COX-2 | 2.807 Å / 0.1982 | 1 | Tyr355: 2.724 Å; Arg120: 2.777 Å |

The slightly different numbering in 4PH9 is retained as deposited rather than silently harmonized. Additional hydrophobic contacts line the same pocket; the complete residue-by-residue results are in `analysis/tables/ibp_contacts_all.csv`.

These are direct measurements of ibuprofen–COX complexes and independently support active-site engagement of both isoforms. The 4RS0 mutant is supportive only and is not treated as another wild-type measurement. Crystal contacts do not measure solution affinity, association/dissociation kinetics, cellular occupancy, or enzyme velocity.

### Functional inhibition and selectivity

**Functional inhibition and isoform selectivity remain unresolved in this analysis.** Binding to both proteins is not evidence of equal potency, and a selective inhibitor can also bind both isoforms. The structures use different species and experimental conditions, so they cannot supply a selectivity ratio.

The necessary missing measurement is a raw concentration–response experiment for human PTGS1 and PTGS2 under the same conditions, with at least three independent experiments per isoform. It should report enzyme and substrate concentrations, preincubation and reaction times, vehicle and positive controls, and every replicate response. Four-parameter fits would then provide IC50 values with confidence intervals. If time dependence appears, onset/recovery experiments would be needed before interpreting a Ki. The COX-2/COX-1 or COX-1/COX-2 ratio should be calculated only from those paired results, with its confidence interval.

## Overall assessment

There is direct structural evidence that ibuprofen binds both cyclooxygenases, and controlled transcriptomic evidence that LPS induces hypothalamic *Ptgs2*. The full disease–target–drug causal chain is not established by the public data analyzed here. In particular, acute nociceptor sensitization, the fever set-point shift, and ibuprofen’s functional selectivity remain open measurements rather than assumptions to fill in.

## Reproducibility

Run from `/app`:

```sh
python analysis/drug_identity.py
python analysis/structure_analysis.py
python analysis/geo_analysis.py
python analysis/make_figures.py
```

Raw inputs are under `data/raw/`; complete tested-gene tables, selected-gene tables, contact distances, and JSON summaries are under `analysis/tables/`; command outputs are under `analysis/logs/`. The network helper `analysis/net.py` records the direct-DNS/TLS retrieval workaround used because the session proxy failed. Figure code is in `analysis/make_figures.py`.
