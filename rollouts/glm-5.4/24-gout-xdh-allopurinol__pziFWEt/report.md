# Xanthine oxidoreductase in gout and engagement by allopurinol

## Outcome first

**Neither link could be tested against raw data in this session.** The sandbox has no
working route to the public internet: all 23 reachability attempts against ten public
data hosts (NCBI E-utilities, Ensembl, EBI, RCSB, PubChem, gnomAD, ClinicalTrials.gov,
GWAS Catalog FTP, GTEx on Google Storage, PyPI) returned HTTP status `000` after a
15 s timeout, and all nine planned downloads failed the same way
(`/app/analysis/logs/network_probe.log`, `/app/analysis/logs/fetch_plan.log`). The
configured proxy accepts the CONNECT request and then closes the tunnel during the TLS
handshake, and there is no direct route or external DNS. No dataset is present on the
local disk. I did not use the only reachable service (a model gateway), because it is a
chat assistant and is excluded by the task.

What follows is therefore: (1) the evidence grades that are actually supportable, which
are low; (2) two pieces of own analysis that need no downloads, a structural-chemistry
comparison and a mechanistic simulation, both labelled as prediction; and (3) the exact
observations that are missing and the pulls that would supply them.

| Link | Strongest grade reached here | Why it stops there |
|---|---|---|
| 1. Disease → target (XDH determines serum urate and crystal deposition) | **Not established.** No data examined. | ClinVar/gnomAD variant records, GWAS summary statistics, GTEx expression and trial imaging data could not be downloaded. |
| 2. Target → drug (allopurinol/oxypurinol inhibit XDH directly) | **Prediction** (chemical graph analysis) plus an untested **model** for the timescales. | No enzyme structure to dock into, no kinetic measurements, no trial results. Binding and inhibition were not measured or computed. |

## What I used and how I processed it

* **Public data: none obtained.** Every planned source is listed with its URL and failure
  status in `analysis/scripts/03_fetch_plan.sh` and `analysis/logs/fetch_plan.log`.
* **Structures drawn by hand.** With PubChem unreachable, allopurinol, oxypurinol,
  hypoxanthine, xanthine, uric acid, adenine, guanine and caffeine were built from SMILES
  I wrote from their IUPAC names (`analysis/scripts/01_purine_structures.py`). These are
  **not verified against PubChem**. As a control I checked every graph's molecular formula,
  ring count and ring sizes; this control caught two errors in my first drafts (a uric acid
  graph with the wrong formula and a xanthine graph with one oxygen too few), which I
  corrected before interpreting anything. Remaining results are in
  `analysis/tables/structure_checks.csv`.
* **Simulation.** A three-variable ordinary-differential-equation model was written from
  scratch (`analysis/scripts/02_timescale_model.py`) and run over 3,000 Latin-hypercube
  parameter sets. Every parameter is an assumption drawn from a stated range; nothing was
  fitted, because there were no data to fit to. Results are in
  `analysis/tables/timescale_summary.csv` and `analysis/figures/timescale_simulation.png`.

## Link 1. Does XDH determine serum urate and crystal deposition?

**Grade: not established in this analysis.** I can only state the logic of the claim and
what would test it.

The claim has three legs, and each needs a different kind of observation:

1. *XDH activity sets urate production.* The decisive human evidence would come from
   people who lack the enzyme. Needed: biallelic loss-of-function variants in XDH from
   ClinVar (VCV records for gene XDH) and gnomAD (constraint metrics and carrier counts),
   paired with measured serum urate and urine xanthine in carriers and in heterozygous
   relatives. A direct measurement of very low serum urate in biallelic carriers, with
   xanthine replacing urate in urine and stones, would be a perturbation with a genetic
   control. None of these records could be retrieved.
2. *Common variation at the locus matters for the population.* Needed: summary statistics
   for serum urate and for gout (for example FinnGen `M13_GOUT`, plus a urate GWAS file
   located through the GWAS Catalog summary-statistics index) extracted for the XDH region
   on chromosome 2, then a regional comparison with liver eQTLs for XDH (GTEx v8) and a
   colocalisation. This would show whether the enzyme's expression is rate-limiting in
   the general population or only when it is absent. My expectation, which is a guess and
   not a result, is that the common-variant signal is small; that would be informative
   because it would separate "necessary for urate production" from "rate-limiting for
   serum urate", since renal and gut excretion also set the serum level.
3. *Urate level drives crystal deposition and flares.* Needed: a trial or cohort with
   serum urate, imaging of crystal deposits (ultrasound or dual-energy CT) and flare
   counts measured repeatedly under urate-lowering therapy. ClinicalTrials.gov results
   sections would have provided the time course; they could not be downloaded.

Because none of these observations was available, I make no claim that XDH is causal for
gout. The mass-balance argument (serum urate at steady state equals production divided by
elimination, so a change in production propagates one-for-one in logarithms) is reasoning,
not evidence, and it also shows that XDH is sufficient only jointly with excretion.

## Link 2. Do allopurinol or its metabolites directly inhibit XDH, and does that explain the timescales?

**Grade: prediction for the chemistry; model for the timescales; no binding evidence.**

### Structural chemistry (computed, `analysis/logs/01_purine_structures.log`)

* Allopurinol and hypoxanthine have the same molecular formula, C5H4N4O, but different
  atom connectivity (RDKit canonical SMILES differ), so allopurinol is a constitutional
  isomer of the first XDH substrate. Oxypurinol and xanthine are likewise constitutional
  isomers (both C5H4N4O2).
* Size and shape match closely. Heavy-atom extents along the principal axes are
  4.46 x 3.87 Å for allopurinol versus 4.33 x 3.81 Å for hypoxanthine (radii of gyration
  1.91 Å and 1.90 Å), and 5.72 x 4.09 Å for oxypurinol versus 5.65 x 4.17 Å for xanthine
  (2.09 Å and 2.08 Å). All are planar. This says the drug can fit the same volume as the
  substrate; it does not say that it binds. Adenine (4.36 x 3.93 Å) is equally close in
  size to hypoxanthine, so shape alone does not discriminate.
* Fingerprints are less similar than the formulas suggest: Morgan Tanimoto similarity is
  0.448 between allopurinol and hypoxanthine and 0.394 between oxypurinol and xanthine,
  versus 0.316 between allopurinol and guanine, a non-substrate.
* A graph rule for the enzymatic oxidation ("a ring carbon bearing one H, flanked by two
  ring nitrogens, gains an oxygen") reproduces both known XDH reactions when applied to the
  substrates: hypoxanthine maps to xanthine and xanthine maps to uric acid (identical
  tautomer-canonical graphs). Applied to allopurinol, the same rule gives oxypurinol. This
  is the basis for expecting allopurinol to be oxidised by XDH to oxypurinol. The rule is
  necessary but not specific: it also fires on adenine, guanine and caffeine, none of
  which is an XDH substrate, so the mapping cannot establish that the reaction happens.

These results are consistent with allopurinol being a substrate analogue that is converted
by the enzyme into oxypurinol. They are not evidence of binding, of the mode of inhibition,
or of affinity. A docking or molecular-dynamics calculation would have required an XDH
structure with its molybdenum cofactor from the PDB, which was unreachable; even then,
docking would remain a prediction and could not be reported as binding. The step that
would make this link a direct measurement is an enzymatic inhibition assay (IC50 or Ki for
allopurinol and oxypurinol against purified or recombinant human XDH, with a control
compound) or a co-crystal structure with oxypurinol bound at the cofactor.

### Why urate lowering and flares can have different timescales (simulation)

The model has three coupled quantities: fractional inhibition of urate production (set by
an accumulating inhibitor with a 12 to 30 h half-life), serum urate (production minus
linear excretion), and a crystal depot that dissolves in proportion to undersaturation.
Flare hazard is taken as proportional to the remaining crystal burden plus a term
proportional to the rate of crystal dissolution (crystals mobilised into the joint space).
Two alternative hypotheses for flares were simulated alongside it: flares proportional to
burden alone, and flares proportional to drug exposure alone.

Over 3,000 parameter sets, the ordering of timescales was the same in every set
(`analysis/tables/timescale_summary.csv`):

| Event | 5th to 95th percentile (days) | Median |
|---|---|---|
| 90 % of the final fall in serum urate | 3.2 to 8.1 | 4.5 |
| Peak flare hazard | 1.7 to 8.5 | 4.5 |
| Crystal burden halved | 18 to 265 | 47 |
| Crystal burden reduced by 90 % | 52 to 549 | 136 |

The time to halve the crystal depot exceeded the time to lower urate by a median factor of
9.8 (range 1.9 to 217 across sets). Which input controls which timescale is also stable:
the urate-lowering time correlated with the urate elimination rate (Spearman rho = -0.95)
and with the inhibitor half-life (rho = 0.27), and not at all with the crystal dissolution
rate; the crystal half-time correlated with the dissolution rate (rho = -0.73) and with the
depth of urate lowering (rho = -0.51) and not with the inhibitor half-life.

The simulation therefore gives a coherent explanation: the enzyme is inhibited within about
a day and urate falls within days, but flares depend on the crystal depot, which takes
weeks to months to dissolve, and the extra flares early in treatment come from crystals
being mobilised while the depot is still large. The explanation is not evidence. Its
weaknesses are concrete: the dissolution-rate constant and the mobilisation coupling are
free parameters with no data behind them, the flare excess in most runs was modest (median
peak hazard 1.12 times baseline, 95th percentile 1.62) and short (median 17 days back to
baseline), and excretion was modelled as linear. The "drug exposure" hypothesis produces a
different signature (hazard rising within days and staying elevated for as long as the drug
is given, independent of crystal burden), which is what trial flare data stratified by
baseline tophus burden would have to distinguish.

## What I conclude and what remains uncertain

* The structural analysis supports treating allopurinol as a close isostere of the
  substrate that the enzyme can oxidise to an isostere of the next substrate. That is a
  prediction, and the structures themselves are unverified against PubChem.
* The timescale difference follows naturally from a depot that dissolves slowly beneath a
  urate pool that equilibrates quickly, but the numbers depend on assumed parameters.
* Whether XDH determines serum urate in humans, whether lowering urate through XDH reduces
  crystal deposition and flares, and whether allopurinol or oxypurinol inhibit the enzyme
  in a direct assay remain unshown here. Each requires one of the downloads listed in
  `analysis/scripts/03_fetch_plan.sh`; the analysis code for the chemical and simulation
  parts is ready to be rerun on verified structures, and the same simulation can be
  refitted once trial time courses are available.

## Files

* `analysis/scripts/00_network_probe.sh`, `analysis/logs/network_probe.log`: repeated
  reachability probes (23 attempts, 0 successes).
* `analysis/scripts/03_fetch_plan.sh`, `analysis/logs/fetch_plan.log`: the nine planned
  raw-data pulls with their HTTP status.
* `analysis/scripts/01_purine_structures.py`, `analysis/logs/01_purine_structures.log`,
  `analysis/tables/structure_checks.csv`, `tanimoto.csv`, `shape_extents.csv`.
* `analysis/scripts/02_timescale_model.py`, `analysis/logs/02_timescale_model.log`,
  `analysis/tables/timescale_summary.csv`, `timescale_sims.csv`, `timescale_params.csv`,
  `timescale_spearman.csv`, `analysis/figures/timescale_simulation.png`.
