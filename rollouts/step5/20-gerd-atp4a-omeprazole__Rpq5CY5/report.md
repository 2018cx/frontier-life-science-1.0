# Gastric H+/K+-ATPase (ATP4A/ATP4B), peptic ulcer/GERD, and omeprazole

## Bottom line

The public data support a coherent preclinical chain, but not every link has the same strength.

| Link | Strongest evidence obtained | Strength | Main limitation |
|---|---|---|---|
| ATP4A/ATP4B to peptic ulcer disease/GERD | Raw FinnGen GWAS plus GTEx stomach expression | **Association, weak/nominal** | No locus survives locus-wide correction; no target-expression instrument for MR/colocalization; GERD signal is inconsistent |
| H+/K+-ATPase as the terminal executor of acid secretion | Omeprazole inhibits both histamine- and db-cAMP-stimulated rabbit gastric glands; famotidine is pathway-selective; direct enzyme inhibition | **Perturbation with controls + direct measurement** | Matched gastrin and acetylcholine/cholinergic experiments are missing; rabbit, not human, tissue |
| Omeprazole to H+/K+-ATPase | Acid-activated omeprazole inhibits rabbit H+/K+-ATPase and acid secretion, with assay controls | **Direct biochemical perturbation in a close human homolog** | No human enzyme engagement, covalent-adduct measurement, or omeprazole-bound structure |

I did **not** use drug labels, reviews, curated drug-target databases, GWAS Catalog association calls, or mechanism/activity queries. For the primary paper, I restricted the evidence extracted to methods, table values, and plotted measurements; the conclusions below come from my own calculations.

## Data and processing

### Human genetics and expression

- Downloaded the FinnGen R13 manifest and streamed the raw summary statistics for `K11_REFLUX`, `K11_PULC`, `K11_GASTRODUOULC`, `K11_GULC`, and `K11_DULC` directly from the FinnGen public bucket. Each file contained about 21.3 million variants; I retained chr19:34.5–36.6 Mb and chr13:112.6–114.7 Mb, yielding 30,714–30,715 variants per phenotype.
- Used Ensembl GRCh38 coordinates: `ATP4A` chr19:35,549,339–35,563,658 and `ATP4B` chr13:113,648,804–113,658,198. I tested each gene plus 10 kb (209 ATP4A variants; 190 ATP4B variants), selected the lowest-p variant, calculated OR=exp(beta) and its normal 95% CI, and applied a conservative within-locus Bonferroni correction. No LD clumping or fine-mapping was possible from these files alone.
- Queried GTEx v8 median gene expression and significant stomach eQTLs for versioned genes `ENSG00000105675.8` and `ENSG00000186009.4`. As a control, I also queried the full ATP4A and ATP4B loci for significant stomach eQTLs of any gene.
- Used UniProt sequences for human ATP4A (`P20648`), rabbit ATP4A (`P27112`), pig ATP4A (`P19156`), and human ATP4B (`P51164`). Global alignment gave 98.74% rabbit–human and 98.07% pig–human ATP4A identity.

Key outputs: `/app/analysis/outputs/finngen_atp4_locus_summary.csv`, `/app/analysis/outputs/genetics_summary.json`, and `/app/analysis/outputs/sequence_identity.json`.

### Functional measurements

I downloaded the open primary experiment “Effects of omeprazole and famotidine on (H+-K+) ATPase and acid secretion in rabbit gastric glands” (DOI `10.1254/fpj.92.105`). I transcribed Tables 1–2 and digitized Figures 5–6 from 8× page renders using the printed axis labels for calibration. For potency I used a model-light log-linear interpolation of the measured 50% crossing; 4-parameter logistic fits were also computed as a sensitivity analysis.

The methods define H+/K+-ATPase activity as total ATPase activity minus K+-free Mg2+-ATPase activity. Omeprazole was preincubated at pH 5.7, 37°C for 60 min before enzyme activity was measured at pH 7.0. Acid secretion was measured as dinitrophenol-corrected 14C-aminopyrine accumulation in isolated rabbit gastric glands. These design details matter: the experiment models acid activation of omeprazole, but it is not a human in-vivo target-occupancy experiment.

Key outputs: `/app/analysis/outputs/functional_fits.json`, `/app/analysis/outputs/histamine_table2.csv`, `/app/analysis/outputs/fig5_enzyme_digitized.csv`, and `/app/analysis/outputs/fig6_dbcamp_omeprazole_digitized.csv`.

### Structures

Downloaded mmCIF files for pig gastric H+/K+-ATPase with vonoprazan (`5YLU`) and SCH28080 (`5YLV`). I calculated heavy-atom contacts within 4 Å and compared contact sets and ligand positions. These are **not** omeprazole structures.

Key output: `/app/analysis/outputs/structure_analysis.json`.

## Link 1A: disease–target

### Evidence for

GTEx v8 shows strong stomach enrichment for both subunits:

- ATP4A: 1,206.25 TPM in stomach versus 9.8269 TPM in adrenal gland, the highest non-stomach tissue: **122.75-fold** enrichment.
- ATP4B: 1,162.26 TPM in stomach versus 0.777575 TPM in thyroid, the highest non-stomach tissue: **1,494.72-fold** enrichment.

This supports the correct tissue context for a gastric acid target. It is expression evidence, not disease causation.

Raw FinnGen results show nominal ATP4A-locus signals, especially for ulcer phenotypes:

| Phenotype | Cases / controls | Lead variant in gene±10 kb | OR (95% CI) | p | Within-locus Bonferroni p |
|---|---:|---|---:|---:|---:|
| Gastro-oesophageal reflux disease | 37,811 / 420,114 | ATP4A rs141192219 | 0.868 (0.800–0.941) | 0.000616 | 0.129 |
| Peptic ulcer, narrow definition | 371 / 420,114 | ATP4A rs139075511 | 2.81 (1.23–6.44) | 0.0145 | 1.000 |
| Gastroduodenal ulcer | 12,712 / 420,114 | ATP4A rs2733743 | 1.069 (1.030–1.111) | 0.000471 | 0.0984 |
| Gastric ulcer | 8,215 / 420,114 | ATP4A rs185575934 | 0.762 (0.608–0.955) | 0.0181 | 1.000 |
| Duodenal ulcer | 4,812 / 420,114 | ATP4A-region rs117481265 | 0.660 (0.525–0.830) | 0.000372 | 0.0777 |

The common ATP4A-gene variant rs2733743 has the same risk direction for gastroduodenal ulcer (p=0.000471) and duodenal ulcer (p=0.00157), but not gastric ulcer (p=0.0675), narrow peptic ulcer (p=0.162), or GERD (p=0.419). This is suggestive ulcer-subtype convergence, but the samples overlap and the signal is not independent across phenotypes.

ATP4B does not provide robust support. Its best narrow-peptic-ulcer signal is a rare variant with OR 10.75 but a very wide 95% CI of 2.41–47.92 and Bonferroni p=0.349.

### Evidence against and limitations

- None of the locus leads reaches genome-wide significance (5×10^-8), and none survives the conservative within-locus correction.
- GERD does not show the same convergent ATP4A signal as ulcer phenotypes; its lead variant is protective and differs from the ulcer-associated variant.
- GTEx returned **zero** significant stomach eQTLs for ATP4A or ATP4B in v8 or v10. Locus-wide control queries were not empty: 2,280 significant eQTLs across 33 genes in the ATP4A region and 1,730 across 15 genes in the ATP4B region, but zero for ATP4A/ATP4B themselves. Therefore I did not perform MR or colocalization; no validated target-expression instrument was identified to orient these GWAS variants.
- The summary statistics do not provide LD-aware fine-mapping, functional annotation, or lesion-specific expression for GERD.

**Strength call: association only, and weak.** The data make ATP4A biologically plausible and show nominal PUD-associated signals, but they do not establish that altered ATP4A/ATP4B causes human PUD or GERD. The missing observation is a target-resolving human perturbation—e.g., a validated ATP4A/ATP4B loss- or gain-of-function model with measured acid output and disease-relevant outcomes—or a colocalized target-expression/disease signal plus functional validation.

## Link 1B: terminal step and upstream convergence

### Evidence for

The functional experiment directly tests whether a pump inhibitor acts downstream of different initiating signals.

For **histamine-stimulated** rabbit gastric glands, the mean omeprazole responses from two experiments were:

- 0.1 µM: 89.1% of control
- 0.32 µM: 45.85%
- 1 µM: 19.95%
- 10 µM: 5.9%

The log-linear 50% crossing is **0.286 µM** (individual-experiment crossings 0.247 and 0.331 µM).

For **db-cAMP-stimulated** glands, digitized omeprazole responses were 99.45%, 95.93%, 57.78%, and 7.90% at 0.01, 0.1, 1, and 10 µM. The 50% crossing is **1.43 µM**, bracketed between 1 and 10 µM. A ±2-percentage-point digitization displacement moves this estimate only to 1.31–1.57 µM.

The pathway control is informative: famotidine strongly inhibits histamine-stimulated uptake (mean 12.75% of control at 10 µM) but leaves db-cAMP-stimulated uptake at 90.48% at 10 µM and 99.70% at 100 µM. Thus the assay distinguishes an upstream H2-receptor effect from a downstream effect.

Direct enzyme measurements converge with the gland data. Acid-activated omeprazole leaves **70.30%, 39.87%, and -12.76%** H+/K+-ATPase activity at 1, 10, and 100 µM. The log-linear 50% crossing is **4.65 µM** (3.99–5.41 µM under ±2-point digitization). At 100 µM, the K+-free Mg2+-ATPase control retains 82.7% activity, showing that the H+/K+-ATPase effect is not simply a universal ATPase collapse, although high-dose selectivity is not absolute.

The pig structures provide independent structural context: vonoprazan and SCH28080 occupy overlapping pockets, with 10 shared contact residues, contact-set Jaccard 0.526, and ligand centroids 3.20 Å apart. This supports a defined pump-inhibitor site, but says nothing direct about omeprazole binding.

### Evidence against and limitations

- Omeprazole is about fivefold more potent in the histamine than db-cAMP gland assay by the 50% crossing. The data support convergence qualitatively, not identical potency across stimuli.
- The experiment did not test gastrin/pentagastrin or acetylcholine/carbachol. Therefore the specific claim “regardless of histamine, gastrin, or acetylcholine” is not fully demonstrated by this dataset.
- The tissue is rabbit gastric gland, not human parietal cell, and the readout is aminopyrine accumulation rather than direct luminal proton flux.

**Strength call: perturbation with controls, supported by direct enzyme measurement.** This is strong evidence that inhibiting the pump can suppress acid downstream of both histamine-receptor activation and cAMP in rabbit glands. It is not yet a complete three-agonist human demonstration. The missing experiment is the same controlled design with gastrin/pentagastrin and carbachol/acetylcholine, appropriate receptor-antagonist controls, and ideally ATP4A/ATP4B knockdown with rescue.

## Link 2: omeprazole–target engagement

### Evidence for

Omeprazole directly inhibits the rabbit gastric H+/K+-ATPase after acid activation, with a measured 50% crossing of 4.65 µM in the digitized enzyme assay. The same treatment inhibits histamine- and db-cAMP-stimulated acid secretion in isolated gastric glands. Rabbit ATP4A is 98.74% identical to human ATP4A, so the assay construct is closely relevant to the human target.

This is more than docking or association: it is a measured biochemical perturbation with a functional acid-secretion correlate and selectivity controls.

### Evidence against and limitations

- The direct measurement is in rabbit enzyme, not purified human ATP4A/ATP4B.
- The experiment measures acid-activated inhibition, not parent-omeprazole binding, covalent occupancy, or the identity of a protein adduct.
- No omeprazole-bound H+/K+-ATPase structure was found. The available structures contain vonoprazan and SCH28080; treating their pocket as an omeprazole binding result would be an unsupported promotion from structural analogy to binding.
- The assay does not establish human gastric target occupancy at therapeutic dosing, duration of engagement, or target-mediated explanation of all clinical acid suppression.

**Strength call: direct preclinical biochemical perturbation with functional convergence; human target engagement remains unmeasured.** The missing observations are human ATP4A/ATP4B inhibition under acid-activating conditions and direct target-engagement evidence such as covalent-adduct mass spectrometry or quantitative occupancy in human gastric tissue.

## Integrated conclusion

The evidence is strongest for the preclinical pharmacology: acid-activated omeprazole inhibits H+/K+-ATPase and suppresses acid secretion downstream of two distinct stimuli in rabbit gastric glands. The human disease–target link is weaker: stomach expression and nominal PUD associations support plausibility, but genetics do not establish causality and GERD support is inconsistent. The data therefore justify a **mechanistically coherent, directly supported preclinical chain**, not a claim that every link is causal or directly measured in humans. I did not analyze a raw clinical ulcer-healing or GERD symptom-outcome dataset, so clinical disease modification is not independently tested here.

## Reproducibility

Scripts are under `/app/analysis/scripts/`:

- `analyze_functional.py`
- `analyze_genetics.py`
- `analyze_structures.py`
- `analyze_sequences.py`

Intermediate CSV/JSON files and the fitted-dose-response figure are under `/app/analysis/outputs/`. Raw downloaded data are under `/app/data/`.
