# Plasma kallikrein in hereditary angioedema: what is measured?

**Disease → target: independent convergence for a causal contribution to attacks in HAE types I/II.** Randomized interventions change attack rates, and one also changes measured prekallikrein and kininogen cleavage. Genetic evidence localizes inherited susceptibility to the surrounding pathway; it does **not** establish KLKB1 as the inherited lesion. Neither universal dependence across HAE subtypes nor exclusion of every other protease follows.

**Lanadelumab → KLKB1: direct structural measurement.** Both variable domains match a Fab observed on the human catalytic domain. The interface obstructs the substrate cleft. The structural case for blockade is strong; kinetic mode and quantitative selectivity remain unmeasured here. Cross-protease discrimination is a prediction.

## Genetics and the cleavage pathway

I retrieved ClinVar variant rows through [NLM Clinical Tables](https://clinicaltables.nlm.nih.gov/api/variants/v4/search) in pages of 500, required an exact gene symbol, deduplicated by VariationID and searched phenotype fields for `angioedema` or `angioneurotic edema`. P/LP accepts Pathogenic, Likely pathogenic or their combined label. Because the classification can apply to another condition in the same row, the last column requires every pipe/semicolon-separated phenotype to match. Counts are records, not patients or independent families (`analysis/cvar.py`, `cvar.txt`, `hae.tsv`).

|Gene|Exact gene records|Phenotype matches|P/LP among matches|Strict P/LP|
|---|---:|---:|---:|---:|
|SERPING1|923|376|269|231|
|KLKB1|164|0|0|0|
|F12|277|56|6|2|
|KNG1|160|6|2|2|
|PLG|648|139|7|1|
|F11|954|0|0|0|
|F10|190|0|0|0|
|F9|714|0|0|0|
|F7|376|0|0|0|
|PROC|499|1|0|0|
|KLK1|43|0|0|0|

The screen can miss synonyms and includes generic angioedema. It is subject to referral and annotation bias; a zero cannot exclude a modifier. KLKB1 records do include inherited prekallikrein deficiency (e.g. 1803727). No case-control genotypes, family segregation or protective KLKB1 loss-of-function test were available in these rows. I would not calculate disease odds from submissions.

I mapped substitutions to human UniProt precursor sequences and processing features (`get.py`, `variants.py`, `variants.txt`). Of the strict SERPING1 records, 93 names contain `fs)`; another line of evidence is substitution of the inhibitor's reactive Arg466 in `AISVAR|TLLVFE` (Arg466Gly, 3256142; Arg466Cys, 3947, broad screen). These support loss or alteration of inhibitor function but cannot specify the inhibited enzyme. F12 Thr328Lys/Arg (1169/1170) adds a basic residue in `PKPQPT|TRTPPQ`, distinct from the light-chain boundary `LSSMTR|VVGGLV`. This suggests altered processing, not demonstrated activation. Both rows have mixed phenotypes. PLG Lys330Glu (590291) also cautions against a single obligatory route.

KLKB1's light chain begins at `TKTSTR|IVGGTN` (Arg390 boundary). In KNG1 the annotated bradykinin peptide is 381–389, `RPPGFSPFR`; excising it would require cuts after Lys380 and Arg389. Met379Lys (1162306) adds a basic site immediately before Lys380. The annotated cut after 379 would instead retain Lys380, so generic kininogen cleavage cannot identify the released peptide. Neither KNG1 P/LP match passed the criteria-provided check. Sequence context alone cannot distinguish enzymes with similar basic-residue preferences or prove a reciprocal F12–KLKB1 activation loop.

## Perturbing the pathway in humans

I extracted arm measurements and endpoint-specific denominators from [ClinicalTrials.gov results JSON](https://clinicaltrials.gov/api/v2/studies/NCT04030598), not publication effect estimates. In NCT04030598 I compared randomized masked HAE-I/II Part A donidalorsen 80 mg with placebo, excluding open-label Part B. For each mean difference I used independent-arm variance SD²/n summed across arms and Welch–Satterthwaite degrees of freedom (`clinical.py`, `clinical.txt`).

|Endpoint|Placebo|Treated|Treated minus placebo (approx. 95% CI)|
|---|---:|---:|---:|
|Prekallikrein activity as reported, mg/L, week 9|95.467|37.676|−57.791 (−82.711, −32.871)|
|Week 17, same units|98.600|37.795|−60.805 (−99.871, −21.739)|
|Cleaved high molecular weight kininogen %, week 9|5.62|2.07|−3.55 (−6.955, −0.145)|
|Week 17, same units|7.00|2.35|−4.65 (−9.189, −0.111)|
|Attacks per 28 days, weeks 1–17|2.21|0.23|−1.98 (−3.613, −0.347)|

Placebo n=6; treated n=14 except week 17 biomarkers n=13. These small-sample, unadjusted intervals are descriptive, especially for skewed rates; repeated visits are not independent replications. Prekallikrein in mg/L is not free active enzyme flux. Arm means cannot show that the same individuals had proportional responses or estimate mediation. Direct bradykinin measurements, paired activity data and a matched unrelated-protease perturbation are missing.

I also divided each registered adjusted primary attack rate by its concurrent placebo rate in two masked randomized HAE-I/II trials. These are ratios of rounded arm estimates, not a refit of individual counts. Parentheses below are registry 95% intervals for the indicated **arm**, not ratios.

* [NCT05139810](https://clinicaltrials.gov/api/v2/studies/NCT05139810), weeks 1–25: pooled placebo 2.26 (1.657–3.085; n=22) per 28 days. Donidalorsen 80 mg every four weeks 0.44 (0.265–0.727; n=45), ratio 0.1947; every eight weeks 1.02 (0.651–1.594; n=23), ratio 0.4513.
* [NCT02586805](https://clinicaltrials.gov/api/v2/studies/NCT02586805), days 0–182: placebo 1.967 (1.640–2.358; n=41) per four weeks. Lanadelumab 150 or 300 mg every four weeks gave 0.480 and 0.526 (n=28,29; ratios 0.2440, 0.2674), so no monotone dose ordering there. At 300 mg every two weeks the rate was 0.257 (0.145–0.458; n=27), ratio 0.1307.

Randomization supports causal **treatment** effects. The reason to implicate KLKB1 specifically is convergence of a measured reduction in its precursor with less substrate cleavage and fewer attacks, plus benefit from an independently identified antibody physically occupying its catalytic site. Generic coagulation sequence similarity cannot explain that combination by itself. Off-target effects and parallel routes remain possible; no trial here randomized patients to selective inhibition of each homolog.

## What the antibody touches

I compared only the lanadelumab VH/VL sequence fields of [Thera-SAbDab](https://opig.stats.ox.ac.uk/webapps/sabdab-sabpred/static/downloads/TheraSAbDab_SeqStruc_OnlineDownload.csv) to deposited SEQRES and computed contacts from [4OGY](https://files.rcsb.org/download/4OGY.pdb) (X-ray, 2.10 Å, free R 0.221) and [4OGX](https://files.rcsb.org/download/4OGX.pdb) (2.40 Å). VH 122 and VL 106 residues match exactly at the starts of H/L and, in 4OGY, M/N. Antigen A (also B in 4OGY) matches human P03952 residues 391–631 except engineered N396E, N453E, N494E and C503S. None is in the 4 Å epitope. This measures binding to the processed-domain construct, not intact circulating zymogen or full-length native enzyme.

Using minimum non-hydrogen atom distances ≤4 Å, 4OGY A:H/L has 53 residue pairs (34 antigen, 21 Fab residues), B:M/N has 40, and 4OGX A:H/L has 55. In the first complex the pair count varies from 27 to 68 at 3.5–4.5 Å. The reproducible core below is the intersection of contacting residue sets, not an energetic hotspot assignment. Numbering is UniProt precursor and deposited Fab, not Kabat.

* Antigen: H434 Y475 S478 E479 G480 D483 E527 K528 D554 Y555 D572 A573 C574 K575 S597 W598 G599 E600 G601 C602 R604 G609.
* Heavy: I101 G102 V103 P104 R105 R106 E108. Light: Y49 K50 T53 L54 E55 S56 G57.

In 4OGY A:H/L, heavy Arg105 approaches catalytic His434 (ND1–NH1 3.26 Å) and Asp483 (OD2–NH1 2.93 Å). Adjacent Arg106 inserts against pocket Asp572 (OD2–NH1 2.74 Å, OD1–NH2 2.81 Å). The two Asp–Arg contacts recur in B:M/N and 4OGX. Heavy Phe29 approaches catalytic Ser578 OG at 3.90 Å and 3.68 Å in the A complexes; M27–30 are unresolved. Light Gly57 N contacts Glu527 OE1 at 2.82 Å. Deposited validation XML gives local real-space correlations of 0.903/0.966 for H105/H106 and 0.986/0.977 for A483/A572 in 4OGY. These support the fitted coordinates; I did not refine diffraction data. Crystal copies are consistency checks, not independent biochemical assays.

**Blockade.** I fit the catalytic domain of peptide-bound [5F8T](https://files.rcsb.org/download/5F8T.pdb) to 4OGY A by sequence-aligned Cα least squares with iterative 2.5 Å trimming (229 core positions, RMSD 0.534 Å). Of peptide P `CPKRFAALFC`, 52 heavy atoms across eight residues end up within 2 Å of Fab atoms, including Arg4 at 0.54 Å minimum. Thus the two observed poses cannot coexist. Together with direct catalytic-site contacts this supports steric exclusion of peptide substrates and possible perturbation of the charge relay. The peptide is not native kininogen. Neither a competitive rate law, catalytic protonation change, affinity nor inhibition constant follows from this overlay.

## Selectivity: testing a structural prediction

I aligned P03952 391–631 to human UniProt sequences (global BLOSUM62, gap open 10, extension 0.5). I separately transferred the 4OGY Fab pose onto experimental protease coordinates by the same trimmed fit as above. The right column counts protease heavy atoms within 2 Å of the fixed Fab, not energies or binding measurements.

|Human protein|Identical positions among 34 contacts, gaps count as differences|PDB:chain|Overlaps|
|---|---:|---|---:|
|KLKB1 controls|34|2ANW:A / 5F8T:A / 5TJX:A|2 / 8 / 9|
|FXI|22|1ZOM:A|20|
|FXII|18|6B77:B|14|
|Thrombin|22|1PPB:H|49|
|FX|18|2P16:A|15|
|FIX|17|4ZAE:A|14|
|FVII|20|1DAN:H|7|
|Tissue kallikrein KLK1|14|1SPJ:A|22|

All retain aligned His/Asp/Ser and pocket Asp. FXI matches 161 of 238 aligned residues but replaces the KLKB1 contact segment S478/E479/G480 with A/E/S and E527/K528 with L/R. The latter changes the light-chain contact chemistry. Peripheral contacts and loop geometry offer discrimination even when the catalytic anchors match. There is no clear sequence-only separation: protein C retains 23 contacts. Even within KLKB1 other conformations clash, and FVII falls inside that range. Side-chain relaxation, missing loops and alternate binding poses limit rigid comparisons. **No fold-selectivity claim is justified.** A matched binding and residual-activity panel on active human enzymes, with active enzyme and irrelevant antibody controls, substrate titrations, and a parallel prekallikrein binding measurement would resolve specificity and kinetic mode.

Reproduction: from `analysis/` run `python cvar.py`, `python variants.py`, `python clinical.py`, `python structure.py` and `python quality.py` on the saved inputs. `structure.txt` gives full footprints and alignments, `pairs.tsv` gives atom pairs out to 5 Å, and `quality.txt` gives local validation. PDB files are named by accession, UniProt JSON by symbol (accessions in `get.py`), registry JSON by NCT digits. The genetic counts use the saved `cl_` pages, not the bulk VCF.
