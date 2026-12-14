# XDH in gout and allopurinol engagement

## Bottom line

- **Disease–target link: supported for serum urate, incomplete for MSU crystal causality.** Purified human XDH directly catalyzes xanthine-to-urate production, and randomized allopurinol treatment lowers serum urate. Together with genetic evidence linking urate to gout, this is meaningful convergence. However, the public data analyzed here do **not** directly test human XDH loss-of-function against serum urate, gout, and crystal burden, and the urate-to-gout Mendelian randomization is extremely heterogeneous. I therefore do not claim an unqualified XDH→MSU causal proof.
- **Target–drug link: strong for oxypurinol, not for parent allopurinol binding.** Allopurinol is directly measured as a human XDH substrate and is followed by human oxypurinol exposure. Oxypurinol is directly measured as a human XDH inhibitor in a kinetic assay and is directly observed bound in two bovine XDH crystal structures. No parent-allopurinol/XDH co-crystal or direct parent-allopurinol binding measurement was found.
- **Timescales: rapid urate lowering is measured; slower crystal/flare kinetics are not.** A single allopurinol dose was followed by a substantial serum-urate decrease within 24 hours in a small nonrandomized pharmacokinetic study. Flare resolution and tophus/crystal changes were assessed over days to months and were inconsistent or underpowered. The data are compatible with, but do not directly demonstrate, a crystal-mobilization/dissolution explanation.

No prohibited drug label, review, curated drug-target/activity source, or precomputed target assertion was used. SABIO-RK supplied near-raw kinetic records, not a drug-target conclusion. GWAS Catalog was used only to locate summary-statistic files; conclusions below come from the downloaded summary statistics and executed analyses.

## Data and processing

### Genetic data

I downloaded and MD5-verified two European-ancestry GRCh37 GWAS summary-statistic files:

- Serum urate `GCST90319906`: 677,373 individuals; 7,912,246 variants; MD5 `76d2c3e1d76fc6bd9b3d4682ccd5dd3e`.
- Gout `GCST90428600`: 27,194 cases and 614,881 controls; 12,983,443 variants; MD5 `dfa2295a1a3e0df43c67e2c911dcbeeb`.

The urate metadata do not state the biochemical unit, and the gout metadata do not explicitly label the beta scale; the MR estimate is therefore reported per one unit on the published urate scale, with gout beta treated as log odds by case-control convention.

For MR, I selected urate instruments at `p < 5e-8` **without filtering on gout significance**, clumped by 1-Mb position, harmonized exact chromosome/position/effect/other alleles, flipped outcome alleles where required, and fitted random-effects IVW, weighted-median, and MR-Egger models. Controls included leave-one-out, a 0.5-Mb clumping sensitivity, a `1e-6` instrument threshold, MHC exclusion, palindromic-allele exclusion, effect-allele-frequency checks, and exclusion of the top urate loci. The top urate locus at `rs7675964` was used as a positive control because it has a strong gout association in the raw data.

For XDH, I used the Ensembl GRCh37 gene body `2:31557187-31637581`. I also queried gnomAD r2.1 GRCh37 and matched high-confidence XDH loss-of-function variants to the urate and gout files by exact alleles and rsID. This tests whether the available common-variant GWAS files contain the rare XDH perturbations.

Relevant outputs: `analysis/urate_prep_summary.json`, `analysis/gout_prep_summary.json`, `analysis/mr_results.json`, `analysis/mr_results_unselected.out`, `analysis/mr_heterogeneity.json`, and `analysis/xdh_lof_gwas_summary.json`.

### Enzyme, chemistry, and structure data

I extracted SABIO-RK records for human UniProt `P47989`, retaining reaction, enzyme source, conditions, kinetic law, parameter values, standard deviations, units, and variable ranges. The selected experiments used purified, nonrecombinant human liver enzyme at pH 6.8 and 37 °C. These are near-raw curated kinetic records, not primary rate traces; all four selected records share publication ID 2922, so they are not independent replication.

I downloaded PDB mmCIFs and RCSB chemical-component records, identified ligands by component ID, calculated heavy-atom contacts and metal distances, and aligned bovine XDH to human XDH to test whether observed contact residues are conserved. Apo and product-bound structures were used as structural controls. An RCSB candidate search was checked at the entry level to avoid confusing allopurinol-containing RyR1/HLA structures with XDH.

Relevant outputs: `analysis/sabio_relevant.out`, `analysis/sabio_relevant_parameters.tsv`, `analysis/sabio_relevant_ranges.tsv`, `analysis/structure_summary.json`, `analysis/structure_contacts.json`, `analysis/ligand_analysis.out`, and `analysis/pdb_allopurinol_candidate_entries.json`.

### Clinical data

I used the public AACT/ClinicalTrials.gov snapshot dated 2026-11-16 and exported registered aggregate outcome tables. These are not individual-patient raw data. I prioritized randomized placebo-controlled results and clearly separated nonrandomized pharmacokinetic and active-comparator evidence. Extraction retained allocation, masking, outcome time frame, arm, value, units, dispersion, and denominator.

Relevant outputs: `analysis/trial_evidence.tsv` and `analysis/trial_evidence.out`.

## Link 1: disease–target

### 1a. XDH activity produces urate — **direct measurement**

In SABIO-RK entry 36465, purified human XDH catalyzed:

`xanthine + O2 + H2O → urate + H2O2`

The recorded Michaelis–Menten parameters were `Vmax = 3.0 ± 0.15 µmol/(min·mg)` and `Km = 0.007 ± 0.0009 mM` for xanthine, i.e. `7.0 ± 0.9 µM`. Entry 36475 similarly recorded hypoxanthine conversion to urate. This directly establishes the biochemical capacity of human XDH to generate urate; it does not by itself establish how much whole-body urate originates from XDH or whether urate crystals cause flares.

### 1b. XDH inhibition lowers serum urate — **perturbation with controls, supported by independent convergence**

The strongest clinical evidence is randomized, triple-blind, placebo-controlled trial `NCT00174915` (APEX, 28 weeks). Allopurinol dose was based on renal function. Registered results showed:

- Last three serum urate values `<6 mg/dL`: **22%** with allopurinol (`n=268`) versus **0%** with placebo (`n=134`).
- Week-28 serum urate `<6 mg/dL`: **41%** (`n=208`) versus **1%** (`n=99`).
- Week-28 mean percent change in serum urate: **−34.4% (SD 14.21)** versus **−3.6% (SD 13.85)**.

This is a controlled perturbation with a large biochemical effect. Attribution specifically to XDH is strengthened by the direct enzyme and oxypurinol evidence in Link 2, but the trial itself does not measure XDH occupancy and cannot exclude every off-target action of allopurinol or oxypurinol.

### 1c. Common XDH variation does not provide a positive human genetic test — **association evidence absent**

Within the XDH gene body:

- The smallest urate association p-value was `1.443e-7`, not genome-wide significant.
- The smallest gout association p-value was `0.000457`.
- At the urate lead variant `2:31617018 G>T` (urate beta `0.0775`, SE `0.0147`), gout beta was `0.1867` (SE `0.0686`), `p=0.006466`.

A stronger urate signal at `2:31746967` (`p=1.43e-8`) lies outside XDH, immediately upstream of `SRD5A2` (`SRD5A2` starts at 31,747,550), and was excluded from XDH attribution.

This null common-variant result is **not evidence that rare XDH loss-of-function is harmless**. gnomAD r2.1 contained 99 high-confidence XDH LoF variants, 97 with allele frequency `<1e-4`, but none matched either GWAS file. Thus the available summary statistics cannot test the most direct human XDH perturbation.

### 1d. Urate is statistically linked to gout, but the causal estimate is fragile — **association plus MR prediction, not clean causal proof**

Using 224 harmonized urate instruments:

- Random-effects IVW: beta `1.511` per published urate unit, 95% CI `1.412–1.610`, `p=1.67e-196`.
- Weighted median: `1.456`, bootstrap 95% CI `1.323–1.607`.
- MR-Egger slope: `1.587`, 95% CI `1.504–1.669`; intercept `p=0.124`.
- Mean approximate instrument F statistic `156.38`; minimum `29.29`.
- Positive control `rs7675964`: urate beta `−0.351`, gout beta `−0.4509`, gout `p=2.25e-251`.

However, Cochran Q was `728,160` on 223 degrees of freedom and `I² = 0.99969`. Only 29 of 224 instruments had gout `p < 5e-8`, although all 29 were direction-concordant. Positional clumping is not LD-aware clumping; sample overlap, horizontal pleiotropy, gout-subtype heterogeneity, and scale ambiguity remain possible. The MR result supports a urate→gout relationship but does not rescue the missing XDH-specific human perturbation.

### 1e. Crystal deposition and clinical outcomes — **mixed and mostly indirect**

Evidence against an immediate or uniformly protective clinical effect includes:

- In `NCT00174915`, flare treatment during weeks 8–28 occurred in **46%** with allopurinol (`n=237`) versus **52%** with placebo (`n=119`), a small numerical difference without a reported confidence interval for that outcome.
- Week-28 primary-tophus median change was **−31.5%** with allopurinol (`n=46`) versus **−52.0%** with placebo (`n=21`), with no IQRs supplied; this does not support superior dissolution at 28 weeks.
- Median change in total tophi at week 28 was **0** in both arms (`n=47` allopurinol; `n=22` placebo).

Longer active-comparator studies were more favorable but uncontrolled for placebo: in `NCT00102440`, allopurinol 300 mg produced serum-urate change `−34.8%` at both weeks 28 and 52, while primary-tophus median change was `−28.6%` at week 28 (`n=33`) and `−49.7%` at week 52 (`n=30`). In randomized open-label `NCT00175019`, final primary-tophus median change was `−67%` (`n=14`), but there was no placebo arm and long-term denominators were small.

These observations are compatible with slow tophus regression, but physical tophus size is not a direct serial measurement of MSU crystal burden. The selected registry records did not provide randomized serial ultrasound or DECT crystal outcomes.

## Link 2: target–drug

### 2a. Allopurinol is converted to oxypurinol — **direct measurement plus human exposure**

SABIO-RK entry 36485 directly recorded human XDH-catalyzed:

`allopurinol + O2 + H2O → oxypurinol + H2O2`

The recorded parameters were `Vmax = 1.77 ± 0.09 µmol/(min·mg)` and `Km = 0.004 ± 0.0005 mM` for allopurinol, i.e. `4.0 ± 0.5 µM`. This establishes allopurinol as a substrate in the assay; it is not itself a demonstration of reversible inhibition by the parent drug.

Human exposure to oxypurinol after allopurinol was measured in nonrandomized `NCT02956278`. After at least one 300-mg allopurinol dose, oxypurinol AUC₀₋₂₄ was:

- BCRP CC: `95.9 ± 25.1 µg·h/mL` (`n=9`).
- BCRP CA: `99.1 ± 30.1 µg·h/mL` (`n=7`).
- BCRP AA: `108.5 ± 36.1 µg·h/mL` (`n=3`).

This establishes human metabolite exposure but does not identify the converting enzyme in vivo.

Chemical-component records are consistent with an oxidation relationship: allopurinol is `C5H4N4O` (136.114 Da), oxypurinol is `C5H4N4O2` (152.113 Da), and urate is `C5H4N4O3` (168.112 Da); allopurinol and oxypurinol share a 10-atom maximum common substructure. Chemical similarity alone was not treated as binding or mechanism evidence.

### 2b. Oxypurinol directly inhibits XDH — **direct functional measurement**

SABIO-RK entry 36496 fitted mixed noncompetitive inhibition of purified human XDH:

`v = Vmax·S / [Km·(1 + I/Kis) + S·(1 + I/Kii)]`

For oxypurinol, recorded `Kis = 0.13 ± 0.018 mM` and `Kii = 0.28 ± 0.078 mM`. The uninhibited parameters in the same record were `Vmax = 4.5 ± 0.23 µmol/(min·mg)` and `Km = 0.23 ± 0.03 mM`; substrate ranged `0.1–2.0 mM` and inhibitor `0–0.5 mM`.

This is direct functional inhibition evidence, but with important limits: the substrate was **6-methylaminopurine, not xanthine**; the record is a curated fit without primary rate traces; and the magnitude should not be translated into clinical potency without matching assay conditions, exposure, and inhibition mode. A purified human-XDH xanthine assay with raw allopurinol/oxypurinol dose-response and time-course data remains missing.

### 2c. Oxypurinol binds XDH — **direct structural measurement, with species limitation**

In bovine XDH structure `3BDJ` (2.00 Å), oxypurinol component `141` had:

- `N8–Mo = 2.280 Å`, with an explicit metal-connection record.
- Nearest protein contact `O6–Glu802 OE1 = 2.487 Å`.
- 30 protein contacts within 4 Å; all 30 mapped to identical human residues.
- Bovine/human XDH sequence identity `1194/1332 = 89.64%` over aligned positions.

A separate bovine oxypurinol complex, `8J79` (1.99 Å), contained 11 oxypurinol heavy atoms and a nearest protein contact of `2.677 Å`, although it did not show the same explicit Mo bond. Product complex `3AMZ` placed urate `O24–Mo` at `1.967 Å`; apo structures `2CKJ` and `6AC4` were used as controls.

This is direct binding evidence in bovine XDH with strong contact conservation, not a direct human-XDH ligand-bound structure. Entry-level checking of allopurinol candidates found RyR1/HLA structures and the oxypurinol-containing XDH structure, but no XDH co-crystal containing parent allopurinol. Parent-allopurinol engagement therefore remains a prediction from substrate conversion and clinical response, not a direct binding measurement.

### 2d. Do different timescales follow? — **perturbation evidence for urate; incomplete for flares/crystals**

The clinical observations separate the timescales:

- In nonrandomized `NCT02956278`, the maximum serum-urate reduction within 24 hours after a single allopurinol dose was `21.4–26.8%` across BCRP genotype cohorts (`n=3–9` each). This supports rapid biochemical effects, but there was no placebo arm.
- In randomized triple-blind acute-flare trial `NCT01988402`, day-28 serum urate was `6.4 mg/dL` (SE 1.0; `n=14`) with allopurinol versus `8.2 mg/dL` (SE 1.0; `n=17`) with placebo, while flare resolution was `15.4 days` (SD 7.9) versus `13.4 days` (SD 7.8). The small trial does not show faster flare resolution despite lower day-28 urate.
- In randomized double-blind `NCT01451645`, all participants initiated allopurinol; colchicine versus placebo reduced mean flares during the first 16 weeks from `1.1 ± 1.9` to `0.3 ± 0.56`, and at least one flare from `43.9%` to `24.4%` (`n=41` per arm). This supports substantial early flare burden and benefit of anti-inflammatory co-therapy, but it is not XDH-specific and contains no crystal imaging.

Thus urate lowering can precede clinical improvement and can coexist with early flares. That pattern is consistent with pre-existing crystals being remodeled or mobilized, but the public data analyzed here do not directly measure the proposed crystal kinetics.

## Overall assessment

| Proposition | Strongest evidence here | Strength and limitation |
|---|---|---|
| Human XDH catalyzes urate production | Purified human-XDH kinetic record | **Direct measurement**; curated fit, one study |
| XDH inhibition lowers serum urate | Randomized placebo-controlled allopurinol trial plus enzyme data | **Perturbation with controls + independent convergence**; no occupancy measurement |
| XDH is causally responsible for human MSU gout | Direct catalysis + drug perturbation + urate→gout MR | **Supportive convergence, not complete causal proof**; no direct human XDH LoF/crystal test and severe MR heterogeneity |
| Allopurinol yields oxypurinol in humans | Human PK after allopurinol | **Direct measurement**; nonrandomized, no placebo |
| Oxypurinol inhibits XDH | Human enzyme mixed-inhibition fit | **Direct functional measurement**; alternate substrate and no primary traces |
| Oxypurinol binds XDH | Two bovine XDH crystal structures | **Direct structural measurement**; not human, though contacts are conserved |
| Parent allopurinol directly binds XDH | Substrate conversion and clinical response only | **Prediction**; direct binding missing |
| Urate lowering explains slower flare/crystal outcomes | Clinical time-course pattern | **Compatible prediction**; serial crystal burden and dense longitudinal PK/PD missing |

## Exactly what is missing

1. **Direct human XDH genetics/perturbation:** individuals with biallelic XDH loss-of-function or controlled XDH perturbation, with serum urate, adjudicated gout, and serial ultrasound/DECT MSU burden compared with family or genotyped controls. Current common-variant GWAS files do not cover the rare XDH LoF variants.
2. **Direct human xanthine inhibition assay:** purified human XDH with xanthine as substrate, allopurinol and oxypurinol dose-response, preincubation/time dependence, no-enzyme and no-inhibitor controls, and raw rate traces. The available inhibition record uses an alternate substrate and reports fitted constants only.
3. **Serial crystal-outcome trial:** randomized allopurinol versus placebo with frequent serum urate, standardized flare diaries, and serial ultrasound or DECT crystal measurements over months. Physical tophus size and sparse registry endpoints are not substitutes.
4. **Linked PK/PD:** oxypurinol exposure measured alongside XDH inhibition/occupancy and crystal dynamics in the same participants. Current pharmacokinetic and clinical trials are separate.
5. **Stronger urate→gout causal analysis:** LD-aware instrument handling, explicit sample-overlap assessment, colocalization where possible, and analysis stratified by gout subtype or crystal status. The present extreme heterogeneity prevents a clean causal interpretation.

Reproduction scripts and intermediate outputs are under `/app/analysis/`; the principal new extraction scripts are `extract_sabio_relevant.py` and `summarize_trials.py`.
