# Xanthine oxidoreductase in gout and oxypurinol engagement

## What was analyzed

I treated the problem as two separate causal links. For disease–target, I analyzed human expression, cis-expression quantitative trait loci (cis-eQTLs), serum urate, gout, and a control disease. For target–drug, I analyzed the two chemical structures, human exposure and urate response after a dose, and experimental enzyme structures. I then compared the timing of serum urate change, flares, and tophus change.

The raw or participant-level-derived public records were:

- GTEx v8 median transcript abundance and tissue-specific, LD-pruned cis-eQTL tables (`/app/data/gtex/`).
- FinnGen release 12 `M13_GOUT` (12,342 cases, 315,115 controls), `GOUT_STRICT` (6,715 cases, 490,619 controls), and `T2D` (82,878 cases, 403,489 controls). I extracted indexed regions directly from the summary-statistics files.
- The European serum-urate summary statistics GCST90319906 (677,373 participants). GWAS Catalog was used only to locate this summary-statistics file; none of its curated associations were used.
- PDB experimental structures 3BDJ and 8J79, UniProt human and bovine XDH sequences P47989 and P80457, and PubChem SDF records for allopurinol (CID 135401907) and oxypurinol (CID 135398752).
- ClinicalTrials.gov result records NCT02956278, NCT01451645, NCT00819585, and NCT00102440.

Scripts are in `/app/analysis/scripts/`; their tabular and logged outputs are in `/app/analysis/out/`. Allele matching used chromosome, GRCh38 position, and unordered allele pair. Outcome alleles were flipped when necessary, and the sign was carried into each Mendelian randomization (MR) ratio.

## Disease–target evidence

### XDH expression and the enzyme's relevant tissue

The GTEx median-abundance table places XDH first among the tissues in that table: liver median 26.05 transcripts per million (TPM). Kidney cortex was rank 21 at 0.138 TPM and kidney medulla rank 16 at 0.201 TPM. This is an association between gene and tissue, but it gives a concrete biological reason to prioritize hepatic expression over kidney expression.

GTEx v8 contained no significant independent XDH cis-eQTL in liver or kidney. The independent tables did contain 15 XDH eQTLs across 12 other tissues. I used those as expression instruments, while recognizing that a non-liver expression eQTL is an imperfect proxy for hepatic enzyme abundance.

### Inherited variation in XDH expression and serum urate

Each eQTL was tested against serum urate with a Wald ratio, and pairs of independent eQTLs within a tissue were combined by inverse-variance weighting. Of 14 tissue–variant tests that matched urate, 11 had the same direction: higher predicted XDH expression accompanied higher urate. Three had urate associations below 0.05:

| Tissue and variant | XDH eQTL slope (SE) | Urate effect at allele (SE), p | Higher-XDH urate estimate, p |
|---|---:|---:|---:|
| Prostate, rs35474245 | -0.558 (0.111) | -0.0243 (0.0047), 1.83e-7 | 0.0435, 2.34e-7 |
| Suprapubic skin, rs206843 | -0.283 (0.0556) | -0.0080 (0.0030), 0.00836 | 0.0283, 0.00766 |
| Thyroid, rs6758752 | -0.452 (0.0556) | -0.0076 (0.0030), 0.0122 | 0.0168, 0.0113 |

The negative eQTL slopes mean that the listed allele lowers predicted XDH expression; its negative urate effect therefore gives a positive higher-expression-to-higher-urate estimate.

These three variants did not associate with another gene's expression at the same variant in GTEx's independent eQTL tables. That is a useful specificity check, although absence from significant eQTL tables does not prove absence of pleiotropy. Other XDH instruments did affect neighboring genes. For example, rs45498201 was also a strong eQTL for EHD3 and GALNT14 in cultured fibroblasts, and rs207408 was also an eQTL for CAPN14 and GALNT14 in esophagus mucosa. The pleiotropic instruments weaken a single-instrument interpretation.

This is **causal inference from genetic perturbation**, not direct experimental perturbation of XDH. It supports XDH abundance as a contributor to serum urate, but only moderately: the relevant tissue is not directly instrumented, only three expression signals were significant for urate, and several other instruments have same-variant expression pleiotropy. Colocalization in liver, conditional fine-mapping, and a liver-specific functional instrument would make the claim stronger.

### XDH expression and gout itself

The direct expression-to-gout test was weaker. None of the 14 matched XDH eQTL–gout tests reached 0.05; the smallest gout p value was 0.130 (rs206804 in sun-exposed skin). The tissue-specific MR estimates had mixed signs and were imprecise. `GOUT_STRICT` was similar, with a smallest outcome p value of 0.129 and no significant eQTL-variant association.

The strongest common-variant gout association within the extracted XDH region was p = 4.3e-5 (rs112606420), far from genome-wide significance. It was not one of the XDH eQTL variants. Thus the current data show **local association with urate but not a direct eQTL-mediated gout signal at XDH**.

### Serum urate and clinical gout

To test the next step in the chain, I selected the strongest genome-wide-significant urate variant from each of eight previously defined biological regions and matched it to gout: SLC2A9, ABCG2, SLC22A12/SLC22A11, SLC17A3, GCKR, PDZK1, HNF4A, and MLXIPL. The instruments were in separate loci; the two neighboring chromosome 11 genes were treated as one region. Every one had the same direction: the allele that raised urate raised gout odds.

| Region | Variant | Urate beta | Oriented gout beta (SE), p |
|---|---|---:|---:|
| SLC2A9 | rs13129974 | 0.1088 | 0.143 (0.0140), 9.9e-25 |
| ABCG2 | rs2725202 | 0.1795 | 0.354 (0.0257), 3.7e-43 |
| SLC22A12/SLC22A11 | rs17372915 | 0.0751 | 0.0642 (0.0136), 2.4e-6 |
| SLC17A3 | rs1165209 | 0.0907 | 0.102 (0.0140), 2.9e-13 |
| GCKR | rs1260326 | 0.0673 | 0.129 (0.0139), 1.6e-20 |
| PDZK1 | rs10910845 | 0.0552 | 0.0507 (0.0136), 1.9e-4 |
| HNF4A | rs1800961 | 0.0700 | 0.0235 (0.0321), 0.465 |
| MLXIPL | rs35368205 | 0.0478 | 0.0721 (0.0180), 6.5e-5 |

The estimates below are on the beta scale supplied by the urate GWAS; its metadata did not state a physical unit, so I did not relabel them as mg/dL.

- Random-effects inverse-variance MR: beta 1.38 (SE 0.444), p = 0.0019.
- Weighted median: beta 1.32 (bootstrap SE 0.297), p = 9.2e-6.
- MR-Egger: slope 1.96 (SE 0.417), p = 2.5e-6; intercept -0.054 (SE 0.0375), p = 0.153.
- Heterogeneity was high (Cochran Q = 44.1, 7 df, p = 2.0e-7; I² = 0.84).

I tested type 2 diabetes as an unrelated outcome. Fixed-effect IVW was not null (beta -0.124, p = 1.8e-5), illustrating pleiotropy among these loci. After allowing heterogeneity, random-effects IVW (p = 0.755) and the weighted median (p = 0.741) were null. This control prevents reading the fixed-effect gout result as evidence that the instruments affect only urate.

Serum urate is nevertheless a **strong causal predictor of gout under MR assumptions**: all eight loci agree, and heterogeneity-robust and intercept-allowing methods retain positive effects. This is not proof that every instrument is urate-specific. Residual horizontal pleiotropy, especially from metabolic loci such as GCKR, remains a limitation.

### Disease–target conclusion

The evidence supports this ordered chain:

1. Genetic variation that predicts more XDH expression tends to raise serum urate: **moderate causal inference**.
2. Genetically higher serum urate raises gout risk: **strong causal inference from convergent MR**, with pleiotropy acknowledged.
3. XDH expression variation does not itself show a significant gout effect in these data: the direct XDH-to-gout link is **weak and unresolved**.
4. No included measurement directly establishes monosodium urate crystal deposition. Gout diagnoses and tophi are clinical consequences or aggregate markers of crystal burden, not direct joint-crystal measurements.

It is therefore defensible to say that XDH-mediated urate production is biologically placed upstream of serum urate and that urate is causal for gout. It is not yet demonstrated from these public data that inherited XDH variation independently determines crystal deposition or gout. Closing that link requires a sufficiently powered XDH perturbation linked to gout, preferably liver-specific and colocalized, and ideally serial imaging or confirmed monosodium urate crystal burden in the same perturbed cohort.

## Target–drug evidence

### Allopurinol and oxypurinol are different molecules

From the PubChem SDF records, allopurinol is C5H4N4O (monoisotopic structure as supplied, molecular weight 136.11) and oxypurinol is C5H4N4O2 (152.11). They share a 10-atom, 11-bond maximum common substructure; oxypurinol has one additional oxygen.

In NCT02956278, a single 300 mg oral allopurinol dose produced measurable oxypurinol exposure over 24 hours in all three BCRP Q141K genotype groups. Mean oxypurinol AUC0–24 ranged from 95.9 to 108.5 across the groups, while maximum urate change by 24 hours ranged from 21.4% to 26.8%. This is **direct human measurement of metabolite exposure and pharmacodynamic response after allopurinol**. It does not, by itself, isolate oxypurinol as the inhibitory species.

### Experimental enzyme structure

I measured ligand–protein and ligand–cofactor distances directly from the deposited coordinates. PDB 8J79 is a 1.99 Å bovine XDH X-ray structure with oxypurinol (ligand code 141). PDB 3BDJ is a 2.0 Å bovine XDH structure in which the same ligand is bound covalently to the catalytic molybdenum center.

In 3BDJ, the ligand N8 atom is 2.28 Å from molybdenum atom MO1. Oxypurinol also lies within 4.5 Å of ten protein residues. All ten corresponding residues are conserved in human XDH: bovine Glu802, Ala910, Phe914, Ser1008, Phe1009, Thr1010, Ala1078, Ala1079, Arg880, and Glu1261 map to human Glu803, Ala911, Phe915, Ser1009, Phe1010, Thr1011, Ala1079, Ala1080, Arg881, and Glu1262. Global alignment of the two UniProt sequences has 1,195 identities over 1,332 aligned positions (89.7%).

This is **direct experimental structural measurement of oxypurinol occupancy in the XDH catalytic site in the bovine homolog**. It is not docking, and the bovine–human conservation does not turn it into a human binding measurement. It also does not itself measure catalytic rate.

### Target–drug conclusion

The convergent evidence is strong that oxypurinol is the relevant active-site ligand: it appears in human blood after allopurinol, its exposure is accompanied by a 21–27% urate fall within 24 hours, and a 2.0 Å experimental bovine structure places it covalently at the catalytic molybdenum with fully conserved human contact residues. This supports **direct inhibition of XDH by oxypurinol**, with structural evidence coming from the homolog and the human consequence coming from pharmacodynamics.

Two specific observations are still missing:

- a direct inhibition assay using purified human XDH that measures rate versus substrate concentration with oxypurinol and controlled comparator arms (vehicle, inactivated enzyme, and parent allopurinol); and
- direct evidence that parent allopurinol inhibits human XDH. The present evidence supports oxypurinol, a metabolite formed after dosing, more strongly than parent allopurinol.

## Why urate lowering and flare outcomes can have different timescales

The public result records contain three relevant time contrasts:

1. **Hours:** In NCT02956278, urate changed by 21.4–26.8% by 24 hours after a single allopurinol dose.
2. **Days to months after starting allopurinol:** NCT00819585 initiated allopurinol in every randomized participant. In the group receiving colchicine 0.5 mg daily rather than an interleukin-1 blocker, the registry-reported percentage with a flare was 5.6% at day 2, 10.2% at day 4, 16.7% at week 2, 32.6% at week 6, and 45.8% at week 16. In the randomized NCT01451645 trial, all participants received background allopurinol; 43.9% of the placebo-prophylaxis arm had at least one flare over 16 weeks versus 24.4% with colchicine. These are **perturbation studies with controls** showing that starting a urate-lowering treatment does not immediately eliminate flare risk.
3. **Months:** In NCT00102440, participants receiving allopurinol 300 mg daily had a 34.8% mean urate reduction at both week 28 and week 52, while mean primary tophus size fell 28.6% at week 28 and 49.7% by week 52. Tophus measurements were limited to participants with palpable tophi and the registry display did not provide dispersion or subgroup counts, so these are descriptive estimates rather than a precise kinetic model.

Together these records show **temporal separation**: soluble urate responds within a day, flares occur while treatment is being established, and aggregate crystal deposits continue shrinking over months after the mean urate reduction has plateaued. A coherent explanation is that removing dissolved urate changes the thermodynamic drive toward crystal formation quickly, whereas existing monosodium urate deposits dissolve slowly and can cause inflammation during remodeling. That explanation is consistent with the data but is not directly measured here.

The missing decisive observation is participant-level longitudinal data containing serum urate, serial joint imaging or confirmed crystal volume, and adjudicated flares at common times after a controlled XDH perturbation. A lagged or mediation model on those paired data would test whether deposit dissolution explains the delay and whether early flares cluster among people whose crystal burden is changing fastest. Trial registries alone cannot provide that temporal mediation evidence.

## Evidence strength summary

| Link | Evidence and strength | Main limitation |
|---|---|---|
| XDH expression → serum urate | Cis-eQTL MR with allele harmonization and specificity checks; **moderate causal inference** | Liver is not instrumented; several XDH eQTLs have same-variant expression pleiotropy |
| Serum urate → gout | Eight independent loci, all same direction; random IVW, weighted median, and MR-Egger agree; **strong causal inference** | High heterogeneity and demonstrated pleiotropy among loci |
| XDH → gout / crystal deposition | Local gout signal is weak and does not coincide with XDH eQTLs; **unresolved** | Missing liver-specific perturbation, gout endpoint at sufficient power, and direct crystal measurement |
| Allopurinol → oxypurinol → lower urate | Same-dose human trial measures oxypurinol exposure and a 21–27% urate response by 24 hours; **direct human perturbation/measurement** | Aggregate results do not provide a participant-level dose–response |
| Oxypurinol → XDH active site | 2.0 Å experimental bovine structure, Mo–N distance 2.28 Å, all ten nearby human residues conserved; **direct structural measurement in a homolog** | No human bound structure or purified human enzyme rate assay |
| Fast urate fall vs delayed deposit/flare resolution | Independent human time courses plus randomized flare-prophylaxis control; **independent convergence** | No paired participant-level urate–crystal–flare trajectory or mediation analysis |

The strongest defensible conclusion is that XDH is an upstream contributor to urate, urate causally contributes to gout, and oxypurinol has direct active-site engagement and rapid urate-lowering pharmacology. The unresolved steps are the direct XDH-to-gout/crystal link and direct kinetic proof of oxypurinol inhibition of human XDH.
