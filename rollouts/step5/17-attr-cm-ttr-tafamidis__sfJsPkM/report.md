# Independent evidence rebuild: TTR in ATTR cardiomyopathy and tafamidis engagement

## Executive conclusion

The public raw data strongly establish two parts of the chain, but not the complete mechanistic chain.

| Claim | Strongest evidence obtained here | Strength |
|---|---|---|
| TTR is the protein forming cardiac amyloid fibrils in wild-type and variant ATTR | Coordinate-observed sequences in patient-derived cardiac fibril structures | **Direct measurement; strong** |
| Pathogenic TTR variants causally drive hereditary ATTR cardiomyopathy | Rare P/LP missense alleles, prediction separation from B/LB alleles, and the same variant proteoforms in cardiac fibrils | **Convergent human-genetic support; strong, but not a perturbation experiment** |
| Wild-type aging causes TTR tetramer dissociation and myocardial deposition | Weak cardiac mRNA-age association; no direct age-resolved stability or deposition measurement | **Association/prediction only; weak and incomplete** |
| Tafamidis binds TTR | Multiple tafamidis-TTR co-crystal structures, including WT, V30M, and V122I | **Direct measurement; strong** |
| Tafamidis stabilises the disease-relevant TTR tetramer | Static binding structures only; no matched dissociation or denaturation kinetics | **Unmeasured here; prediction, not demonstrated stabilization** |

Thus, TTR is directly established as the cardiac amyloid protein, and tafamidis is directly established as a TTR ligand. The specific intermediate claims—aging/variants cause tetramer dissociation, and tafamidis kinetically stabilises that tetramer—remain unproven by the public data analysed here.

## Data and processing

Only raw or near-raw public data were used. No publication abstract, DOI, PubMed/Europe PMC record, Open Targets, DrugBank, DGIdb, STRING, KEGG/Reactome, ChEMBL/BindingDB mechanism or activity query, Wikipedia, or precomputed answer set was used. RCSB deposition titles were used only to locate relevant structures; protein and ligand identity were checked from sequences, coordinates, and chemical-component descriptors.

| Analysis | Raw source | Processing and main output |
|---|---|---|
| Cardiac fibril identity | RCSB PDB `8G9R`, `8GBR`, `9PX9`, `9BZS`, `9D21`; controls `8PKG`, `8PKE`, `8PKF`, `9HX3`, `9NNN`; UniProt `P02766` | Removed the 20-aa signal peptide, mapped coordinate-observed residues to mature TTR, and compared every protein chain. Output: `analysis/results/fibril_sequence_summary.json`. |
| Human variation | gnomAD r4; Ensembl VEP and variation-overlap records containing ClinVar allele assertions | Canonical transcript `ENST00000237014`; allele-specific classification; joint gnomAD AF; SIFT/PolyPhen; 5-Å heavy-atom interface definition from the `4TLT` biological assembly. Output: `analysis/results/variant_summary.json`. |
| Myocardial proteomics | PRIDE `PXD058715` report and sample metadata | Matched 114 runs by raw filename; normalized TTR protein-group quantity to each run's positive median; bootstrap median difference and Mann–Whitney test. Output: `analysis/results/cardiac_proteomics_summary.json`. |
| HDX-MS | PRIDE `PXD071902` WT, V30M, and V122I workbooks | High/medium-confidence peptide measurements matched by peptide, charge, and time; Wilcoxon tests with BH correction. Output: `analysis/results/hdx_summary.json`. |
| Cardiac aging association | GTEx v8 left-ventricle TTR TPM and sample metadata | Age-bracket midpoints; Spearman and Kruskal–Wallis tests; HC3 OLS adjusted for sex, RIN, ischemic time, and Hardy scale. Output: `analysis/results/gtex_age_summary.json`. |
| Amyloidosis GWAS | FinnGen R13 `E4_AMYLNAS` summary statistics | Extracted chr18:31,585,000–31,605,000; recomputed p from beta/SE; Bonferroni over 121 locus variants. Output: `analysis/results/finngen_locus_summary.json`. |
| Tafamidis binding | RCSB PDB `4TLT`, `3TCT`, `6E6Z`, `4HIS`, `6E72`, `6E74`, `6E77`, `8YQD`; chemical component `3MI` | Biological assemblies; highest-occupancy altloc; heavy-atom contacts within 4 Å; contact Jaccard; approximate SASA. Output: `analysis/results/structure_summary.json`. |

Reproduction commands, package versions, source URLs, and hashes are in `analysis/README.md`, `analysis/run_all.sh`, and `analysis/fetch_manifest.json`.

## 1. Disease–target link

### 1.1 TTR is directly identified in cardiac amyloid deposits

The strongest evidence is not a database annotation but the observed polymer sequence in patient-derived cardiac fibril coordinates. UniProt `P02766` is a 147-aa precursor with a 20-aa signal peptide, leaving a 127-aa mature TTR sequence. I compared the coordinate-observed residues, rather than only the declared mmCIF entity sequence, against that mature sequence.

| Cardiac fibril entry | Proteoform inferred from coordinates | Protein chains | Coordinate comparison to mature TTR |
|---|---|---:|---|
| `8G9R` | Wild type | 5 | 91/91 resolved residues exact |
| `8GBR` | Wild type | 5 | 93/93 resolved residues exact |
| `9PX9` | V122I | 6 | 90/91 exact; sole mismatch V122I |
| `9BZS` | V30M | 5 | 91/92 exact; sole mismatch V30M |
| `9D21` | T60A | 5 | 90/91 exact; sole mismatch T60A |

The wild-type entries therefore contain TTR as the observed fibril protein, and the variant entries contain the expected variant TTR proteoform in the deposit. This is direct evidence that TTR is the cardiac amyloid protein in both wild-type and hereditary ATTR.

Two deposition controls illustrate why coordinate-level checking matters. `8PKF` declares G47E in its polymer entity sequence, but all 92 compared residues in every coordinate chain are wild type; it was not used as G47E evidence. `9NNN` is titled as a D38A cardiac fibril entry, but its coordinate chains are 91/91 wild type; it was not used as D38A evidence. Non-cardiac/general controls `8PKG` and `8PKE` do show coordinate-verified V122I and V20I, respectively, and `9HX3` is coordinate-verified wild-type TTR.

**Strength: direct measurement, strong for “TTR is the cardiac fibril protein.”** This observation alone does not show that tetramer dissociation preceded deposition or that aging caused the dissociation.

### 1.2 Human variant evidence supports causality but is not itself functional proof

The gnomAD/Ensembl analysis found 667 TTR variant alleles, including 160 missense alleles; 154 missense alleles had AC>0. Allele-specific ClinVar-significant overlap yielded 357 SNV allele records, including 115 P/LP missense alleles and 12 B/LB missense alleles. Of the P/LP missense alleles, 35 had joint gnomAD AF≤1×10⁻⁴ and 79 were absent from gnomAD, consistent with rarity of many disease alleles.

Prediction scores separated P/LP from B/LB missense alleles:

- SIFT median: 0.02 for P/LP versus 0.09 for B/LB; Mann–Whitney p=0.002844.
- PolyPhen median: 0.842 for P/LP versus 0.1295 for B/LB; Mann–Whitney p=0.006440.

These are predictions, not measurements of tetramer stability. Two clinically relevant examples show the nuance:

- **V30M** (`rs28933979`; precursor p.Val50Met): joint AF 5.6998×10⁻⁵; SIFT 0.04, “deleterious”; PolyPhen 0.938, “probably damaging”; not a direct interface residue under the 5-Å definition.
- **V122I** (`rs76992529`; precursor p.Val142Ile): joint AF 8.8781×10⁻⁴; African AF 0.0169693 and NFE AF 2.5423×10⁻⁵; SIFT 0.07, “tolerated”; PolyPhen 0.979, “probably damaging”; a direct tetramer-interface residue.

The combination of rare P/LP alleles, prediction separation, and the same variant proteoforms in patient cardiac fibrils is strong convergent support for variant TTR as a causal driver of hereditary ATTR cardiomyopathy. However, ClinVar assertions remain curated human-genetic evidence, and SIFT/PolyPhen remain predictions. No variant knock-in, knock-out, correction, or rescue experiment was performed here.

**Strength: independent convergence from human genetics and direct deposit proteoform identification; strong support, not de novo causal perturbation.**

### 1.3 Myocardial proteomics independently associates TTR with ATTR

In PRIDE `PXD058715`, 114 runs matched sample metadata: 76 ATTR, 28 AL amyloidosis, and 10 pooled references. TTR protein group `P02766` was detected in every sample. The median log2 TTR/run-median ratio was 7.5379 in ATTR and 3.7431 in AL, an ATTR−AL median difference of 3.79479 log2 units with bootstrap 95% CI 3.2991–4.2700. The Mann–Whitney p was 9.16×10⁻¹² and the rank AUC for ATTR>AL was 0.9375.

This is a large, independent association between TTR protein abundance and ATTR myocardium. It is not a healthy-control comparison: AL is another disease, and bulk-tissue protein measurements do not localize TTR specifically to amyloid deposits. The fibril coordinates supply the deposit-localization evidence that proteomics cannot.

**Strength: association with a disease control; strong and convergent, but not causal by itself.**

### 1.4 Tetramer dissociation and wild-type aging remain the weak mechanistic links

Several analyses constrain, but do not establish, the tetramer-dissociation mechanism.

**Interface genetics were not uniformly supportive.** Using heavy-atom contacts within 5 Å in the `4TLT` tetramer, 38 mature TTR residues were classified as interface residues. Among resolved P/LP missense alleles, 28 were interface and 87 non-interface; among B/LB alleles, 3 were interface and 4 non-interface. Fisher's exact p=0.3687. Thus, this analysis does not support enrichment of P/LP alleles at direct tetramer-interface contacts. That does not refute destabilization—many pathogenic variants can act through buried packing, folding, or other interfaces—but it prevents a claim that all pathogenic TTR alleles act by direct interface disruption.

**HDX-MS shows altered V30M dynamics, not stable global destabilization.** Across 87 matched peptides, V30M−WT median deuterium uptake was +1.491 percentage points at 30 s (BH q=0.0344) and +2.058 at 150 s (q=0.00658), but only +1.389 at 900 s (q=0.107), +0.799 at 5,400 s (q=0.536), and −0.047 at 14,400 s (q=0.896). The overall peptide-median difference was +1.112 percentage points with Wilcoxon p=0.1385. Interface-overlapping and non-interface peptides did not differ significantly in their V30M−WT response (Mann–Whitney p=0.9493). This supports an early dynamical perturbation, not a demonstrated persistent tetramer-dissociation mechanism.

The same HDX workbooks contain M23 and tolcapone perturbations, not tafamidis. M23 and tolcapone reduce uptake in both WT and V30M, showing that the assay can detect ligand-dependent protection, but their effects cannot be transferred to tafamidis. The V122I workbook uses generic “Protein State 1/2/3” labels and was not used to assign drug identity. No biological replicate labels were present, so peptide-level inference is descriptive.

**Cardiac TTR mRNA has only a weak age association.** GTEx v8 left ventricle included 432 samples, with 431 in the adjusted model. TTR TPM versus age-bracket midpoint gave Spearman ρ=0.10475, p=0.02949, and Kruskal–Wallis p=0.03896. The HC3-adjusted log2 TTR change per decade was 0.067999, 95% CI −0.00641 to 0.14241, p=0.07327, with model R²=0.0271. The unadjusted association is weak, the adjusted interval crosses zero, and mRNA abundance is not tetramer stability or amyloid deposition. Sample mapping assumed ascending GTEx sample-ID order, and age was available only in 10-year brackets.

**The FinnGen amyloidosis GWAS was nonconfirmatory.** `E4_AMYLNAS` is “Amyloidosis, other/unspecified,” with 656 cases and 411,530 controls. The TTR locus contained 121 variants. The lead variant, `rs1007145663` at chr18:31,588,490, had OR 2.806 (95% CI 1.238–6.360), p=0.0134589, but Bonferroni p=1.0 over the 121 locus variants. V30M and V122I were absent from the locus file. This mixed, underpowered phenotype does not confirm or refute the ATTR-CM mechanism.

**Strength: association and partial perturbation only.** The data support TTR as the deposited protein and support a role for variant TTR, but they do not directly show that wild-type aging or variant alleles cause tetramer dissociation before deposition.

## 2. Target–drug link

### 2.1 Tafamidis chemical identity and direct TTR binding

The ligand in the tafamidis-bound TTR entries is RCSB chemical component `3MI`. Its raw chemical-component record gives:

- Name: 2-(3,5-dichlorophenyl)-1,3-benzoxazole-6-carboxylic acid.
- Formula: C14H7Cl2NO3; formula weight 308.116.
- InChIKey: `TXEIIPDJKFWEEC-UHFFFAOYSA-N`.
- SMILES: `c1cc2c(cc1C(=O)O)oc(n2)c3cc(cc(c3)Cl)Cl`.

RDKit independently reproduced the formula from the SMILES. Each occupied `3MI` residue contained 20 heavy atoms in the coordinate analysis.

The structures provide direct, not docking-based, evidence of binding:

| PDB | Coordinate-verified TTR proteoform | Protein chains in biological assembly | `3MI` ligands |
|---|---|---:|---:|
| `4TLT` | Wild type, apo control | 4 | 0 |
| `3TCT` | Wild type | 4 | 4 |
| `6E6Z` | Wild type | 4 | 4 |
| `4HIS` | V122I | 4 | 2 |
| `6E72` | V30M | 4 | 4 |
| `6E74` | L55P | 4 | 4 |
| `6E77` | D38A | 4 | 4 |
| `8YQD` | A97S | 2 | 2 |

Across 24 occupied ligand sites, each site had 6–8 protein residues with a heavy atom within 4 Å of `3MI`. Five contacts were present at every occupied site: L17, A108, S117, T118, and T119. K15, L110, and T106 were additional recurrent contacts. Contact-network Jaccard similarity to the `3TCT` reference ranged from 0.714 to 1.000 across structures; V122I and V30M were both 0.857 at every occupied site. This shows a conserved binding mode across WT and disease-relevant variants.

`4HIS` has partial ligand occupancy, and `8YQD` is a dimer rather than a tetramer. Those facts limit claims about full site occupancy or tetramer-state stabilization, but they do not weaken the direct observation that tafamidis can bind TTR.

**Strength: direct measurement, strong for tafamidis–TTR binding.** Multiple WT and variant co-crystals are independent structural convergence on the same ligand and contact network.

### 2.2 Tetramer stabilization is not directly measured

A co-crystal establishes binding and geometry, not the kinetic stabilization of the disease-relevant quaternary state. The static structures cannot report a dissociation rate, a denaturation free-energy change, ligand residence time, or protection under physiological stress.

An approximate solvent-accessible-surface calculation did not show a consistent increase in tetramer buried surface area: 6,179 Å² for apo `4TLT`, 5,926 Å² for `3TCT`, and 6,146 Å² for `6E6Z`. These are different crystal structures and the surface calculation is approximate, so this is not a stability assay; it simply provides no positive static evidence for a general tetramer “tightening.”

The HDX-MS perturbation data are also not tafamidis data. They contain M23 and tolcapone, and the V122I workbook's generic state labels prevent a defensible tafamidis assignment. They therefore cannot fill the stabilization gap.

**Strength: prediction/unmeasured for stabilization.** Binding is strong; kinetic tetramer stabilization remains to be measured.

## 3. Controls, limitations, and evidence against overclaiming

- **Direct composition versus mechanism:** Cardiac fibril coordinates prove TTR composition, not the preceding dissociation step.
- **Genetics versus functional causality:** ClinVar P/LP assertions and SIFT/PolyPhen support pathogenicity but are not tetramer-dissociation assays. The negative interface-enrichment result is retained rather than hidden.
- **Proteomics versus localization:** ATTR myocardium has more TTR than AL myocardium, but AL is not healthy tissue and bulk proteomics does not localize TTR to fibrils.
- **mRNA versus protein stability:** The GTEx age signal is weak, loses conventional significance after adjustment, and measures mRNA rather than tetramer stability.
- **GWAS power and phenotype mixing:** FinnGen `E4_AMYLNAS` is not ATTR-CM-specific and the TTR-locus lead does not survive locus-level multiplicity correction.
- **HDX replication and drug identity:** The HDX analysis is peptide-level and descriptive; M23/tolcapone are not tafamidis.
- **Structure versus affinity and kinetics:** Co-crystals do not measure solution affinity, residence time, tetramer dissociation, or denaturation protection. Partial occupancy and the `8YQD` dimer are explicit limitations.
- **No computational promotion:** No docking score, correlation, prediction score, or static surface metric was promoted to binding or causation.

## 4. Exact missing observations

To establish the disease mechanism, the missing observations are:

1. Matched purified wild-type, V30M, and V122I TTR tetramer-dissociation/subunit-exchange kinetics, with biological replicates and orthogonal readouts such as native MS, SEC-MALS, analytical ultracentrifugation, or a validated subunit-exchange assay.
2. Age-resolved measurements of TTR tetramer stability and amyloid deposition in the same human samples or longitudinal cohort, separating wild-type ATTR from variant ATTR and non-amyloid controls.
3. Isogenic human cardiomyocyte perturbation/rescue: TTR knock-out, variant knock-in, and correction/rescue, measuring tetramer stability, amyloid burden, and cellular phenotype.

To establish tafamidis stabilization, the missing observations are:

1. Direct affinity and binding kinetics for tafamidis against purified WT, V30M, and V122I TTR, using SPR, ITC, MST, or an equivalent solution method.
2. Matched tetramer-dissociation and chemical/thermal-denaturation kinetics for WT, V30M, and V122I TTR with and without tafamidis, including ligand occupancy and appropriate vehicle/inactive controls.
3. Cellular target-engagement and rescue experiments in isogenic ATTR cardiomyocytes, showing reduced dissociation/amyloid burden rather than binding alone.

## 5. Final assessment

The evidence chain is strongest at its endpoints. Patient-derived cardiac fibril coordinates directly identify wild-type and variant TTR as the deposited protein, and multiple tafamidis-TTR co-crystals directly establish binding with a conserved contact network. Human genetics and myocardial proteomics independently converge on TTR in ATTR cardiomyopathy.

The mechanistic middle remains weaker. The available data do not directly measure age- or variant-driven tetramer dissociation, and they do not directly measure tafamidis-mediated kinetic stabilization of the tetramer. Those claims should remain explicitly labeled as supported by prediction and convergence, not as demonstrated by the analyses performed here.
