# TYK2 in psoriasis and deucravacitinib engagement: independent evidence reconstruction

## Bottom line

The public raw data strongly support two parts of the proposed chain, but not every part at the same evidential level.

- **Disease–target:** TYK2 has a replicated, protective human genetic association with psoriasis at the coding variant **rs34536443 (p.Pro1104Ala)**. Independent FinnGen and UKB data agree, linkage disequilibrium (LD) with neighboring signals is modest, and an approximate joint conditional signal remains. This is strong genetic evidence for a causal TYK2 contribution under standard Mendelian assumptions. It is **not** a direct functional demonstration: the variant is missense, not annotated as loss-of-function, and I did not obtain a permissible raw experiment measuring P1104A effects on TYK2 activity or cytokine signaling.
- **Target–drug:** A 2.35 Å X-ray structure contains a ligand whose heavy-atom graph is identical to deucravacitinib bound in the TYK2 pseudokinase domain. Two crystallographic chains give the same contact residue set and hydrogen-bond pattern. This is direct structural evidence for engagement, with the precise caveat that the deposited ligand is the non-deuterated N-methyl isotopologue. **Selectivity remains a structural prediction**, not a functional measurement: no permissible raw kinase-panel or cellular target-engagement dataset was obtained.
- **Full chain:** biologically coherent and strongly supported at the genetic and structural levels, but **not fully established as a causal-and-selective chain**. The missing observations are a direct functional test of P1104A and direct functional selectivity measurements for deucravacitinib.

No publication abstract, curated GWAS association table, mechanism/target/activity query, or precomputed target claim was used as evidence. The GWAS Catalog was used only to locate summary-statistics files and cohort metadata. A chemical identity endpoint was used only for name, SMILES, InChI and MOL data, not for mechanism or activity.

## Data and processing

The full source list is in `/app/analysis/data_sources.tsv`. The principal inputs were:

1. FinnGen R11 psoriasis summary statistics; a targeted stream extracted rs34536443 and a 200 kb TYK2-region scan.
2. Public raw psoriasis summary statistics for GCST90984667 (UKB-only) and GCST90472771 (18-study meta-analysis). Both are GRCh37; rs34536443 is at **19:10463118** there and **19:10352442** in GRCh38. The downloaded compressed files passed gzip checks and matched the published MD5 values recorded in `/app/analysis/raw_file_checksums.tsv`.
3. 1000 Genomes phase 3 chr19 genotypes and the phase 3 sample panel for EUR/FIN LD.
4. GTEx v8 significant TYK2 eQTLs, gnomAD r4 PASS allele counts, Ensembl VEP, and UniProt P29597.
5. RCSB PDB entries 6NZP and 4OLI and the LB7 chemical-component definition.

Reproducible code is in `/app/analysis/analyze_gwas.py`, `/app/analysis/analyze_ld.py`, and `/app/analysis/analyze_structures.py`. Key combined outputs are in `/app/analysis/key_results.json`.

## Link 1: TYK2 variation and psoriasis

### Variant identity and prediction

Ensembl VEP annotates GRCh38 19:10352442 G>C as a missense variant. On the MANE Select transcript **NM_003331.5**, it is **c.3310C>G, p.Pro1104Ala**. VEP reports SIFT `deleterious` with score 0 and PolyPhen `probably_damaging` with score 0.999. These are in-silico predictions, not measured loss of function.

gnomAD r4 returns PASS calls with exome AC/AN = 55,360/1,454,820 and genome AC/AN = 4,238/152,278, giving a joint alternative-allele frequency of **0.03708**. Thus this is a real, observed population variant rather than a sequencing artifact. Importantly, its sequence consequence is **missense**, so the data do not by themselves justify calling it a loss-of-function allele.

### Raw association evidence

Effects below are harmonized to the C allele versus G.

| Dataset | Cohort information from raw metadata | OR for C versus G | 95% CI | Reported p |
|---|---|---:|---:|---:|
| FinnGen R11 | FinnGen psoriasis summary statistics | **0.7445** | 0.6848–0.8094 | **4.70219e-12** |
| GCST90984667 | UKB-only; 13,079 cases and 395,540 controls | **0.7009** | 0.6517–0.7538 | **1.79836e-19** |
| GCST90472771 | 18-study meta-analysis; 36,466 cases and 458,078 controls; includes UKB | **0.6016** | 0.5706–0.6343 | **2.632e-79** |

The UKB file reports effect allele G with beta +0.355377; I flipped the sign to express the protective C effect. The multi-cohort file already reports C with beta −0.5082. Because the multi-cohort analysis includes UKB, it is a consistency check and is **not independent** of the UKB-only dataset.

For the two non-overlapping cohorts, FinnGen and UKB, inverse-variance pooling gives **OR 0.7194 (95% CI 0.6809–0.7600)**. Heterogeneity is not statistically significant: Cochran Q = 1.137, df = 1, Q p = 0.286, I² = 12.0%.

There is a p-value calibration caveat: the UKB reported p = 1.79836e-19 is more conservative than the Wald p = 1.10018e-21 calculated from its beta and standard error. I therefore also combined the reported p-values. Fisher combination gives **p = 5.94010e-29** and Stouffer combination gives **p = 1.83071e-29**. The conclusion does not depend on choosing the smallest possible p-value.

Adding the overlapping multi-cohort dataset increases the pooled effect and produces substantial heterogeneity (I² = 91.0%). That sensitivity analysis is not independent precision and suggests cohort, phenotype-definition, or scaling differences; it tempers any claim of one universal effect size.

### LD and conditional analysis

I calculated LD from raw 1000 Genomes phase 3 genotypes in 503 EUR and 99 FIN samples. After excluding the index variant, the largest r² with rs34536443 was:

- **EUR: 0.1453**
- **FIN: 0.0522**

Several neighboring TYK2-region variants have similarly small raw p-values, but they are not high-LD proxies for rs34536443 in these reference samples. I then performed an approximate joint conditional analysis, conditioning rs34536443 on the eight strongest neighboring locus signals using the 1000G correlation matrix and FinnGen marginal beta/SE values:

| Reference population | Conditional beta for C | Conditional SE | Approximate conditional p |
|---|---:|---:|---:|
| EUR | −0.2556 | 0.03954 | **1.023e-10** |
| FIN | −0.2701 | 0.04152 | **7.779e-11** |

This is a summary-statistic approximation, not probabilistic fine-mapping. The FIN reference has only 99 samples, and a pseudoinverse was used for a singular proxy correlation matrix. Nevertheless, the low maximum proxy r² and persistent conditional signal argue against the association being merely a high-LD tagging effect.

### Expression evidence and its limits

GTEx v8 reports one genome-wide significant TYK2 eQTL for rs34536443 across the queried tissues: **Whole_Blood p = 1.87965e-6, normalized effect size +0.138091**. No significant TYK2 skin eQTL for this variant was returned. The positive blood eQTL direction does not establish a simple “lower TYK2 expression” mechanism, and blood is not the disease tissue.

### Assessment of Link 1

**Evidence for:** a protective coding variant in TYK2; replication in an independent national cohort and a large UKB cohort; consistent direction; modest LD with neighboring signals; persistent approximate conditional association; and an observed molecular eQTL in blood.

**Evidence against or unresolved:** the variant is missense rather than a defined loss-of-function allele; SIFT/PolyPhen are predictions; there is no significant skin eQTL; effect sizes vary across analyses; and the original GWAS confounding control cannot be independently audited from summary statistics alone.

**Strength:** strong human-genetic association with substantial causal support and independent convergence, but **not direct perturbation evidence**. The observation needed to promote this link to direct causal functional evidence is an isogenic P1104A knock-in versus wild-type TYK2 experiment measuring catalytic activity and cytokine-induced signaling in psoriasis-relevant keratinocytes or immune cells, with wild-type and P1104A rescue controls. Human carrier cellular studies or a well-controlled rare-variant burden analysis with functional readouts would also help.

## Link 2: deucravacitinib and TYK2

### Chemical identity and deposited complex

The deucravacitinib identity record gives **C20H19D3N8O3** and InChIKey `BZZKEPGENYLQSC-FIBGUPNXSA-N`. The ligand in PDB **6NZP** is LB7, formula **C20H22N8O3**. After removing hydrogens and isotope labels, RDKit canonical SMILES for the two molecules are identical:

`CNC(=O)c1nnc(NC(=O)C2CC2)cc1Nc1cccc(-c2ncn(C)n2)c1OC`

The only difference is N–CD3 in deucravacitinib versus N–CH3 in LB7. X-ray crystallography does not resolve this hydrogen isotope difference. Therefore 6NZP is direct structural evidence for the heavy-atom-identical non-deuterated isotopologue and near-direct evidence for deucravacitinib itself, not an exact isotope-resolved measurement.

PDB 6NZP is a **2.35 Å X-ray structure** of the TYK2 pseudokinase domain, residues 580–869.

### Measured contacts and internal replicate

Using a 4.0 Å heavy-atom contact cutoff, chain A has **90 ligand–protein atom pairs involving 19 residues**. The closest residues include Lys642 (2.88 Å), Val690 (2.93 Å), Glu688 (2.98 Å), Arg738 (3.07 Å), and Ser758 (3.15 Å).

Two ligand-to-protein hydrogen bonds satisfy the geometric criteria D–A ≤ 4.0 Å, H–A ≤ 3.5 Å, and D–H–A angle ≥ 120°:

- LB7 N3–H5 to Val690 O: D–A 2.94 Å, angle 125.2°.
- LB7 N5–H7 to Glu688 O: D–A 2.98 Å, angle 151.4°.

The second crystallographic chain is an internal replicate. Chain B has the **same 19 contact residues** as chain A, contact-set Jaccard = **1.0**, two geometric hydrogen bonds, and Pearson r = **0.769** between per-residue minimum distances across chains. This consistency argues against a crystal-packing artifact.

### Allosteric-site control

PDB 4OLI contains tandem TYK2 pseudokinase/kinase domains and a ligand, 2TT, in the catalytic region. The 2TT contact set includes catalytic-region residues Asp1041 and Arg1027. Superposition of 259 common Cα atoms gives RMSD **0.854 Å**. In that aligned frame:

- LB7-to-2TT ligand-center distance: **29.64 Å**.
- LB7-to-2TT minimum heavy-atom distance: **17.66 Å**.

Thus the measured LB7 pocket is distinct from the catalytic-site ligand pocket, supporting an allosteric rather than ATP-competitive binding mode.

P1104 is not present in the 6NZP pseudokinase-domain construct. In 4OLI it lies in the 897–1176 kinase region. Its side chain is **15.71 Å** from the catalytic-site ligand and its Cα is **20.93 Å** from that ligand center. Therefore the protective coding variant and the deucravacitinib pocket are not the same residue-level site; their connection is regulatory, not direct pocket overlap.

### Selectivity: what the structure does and does not show

I aligned the 19 TYK2 contact positions to human JAK1, JAK2, and JAK3 sequences. The number of identical contact-position residues was:

| Kinase | Identical TYK2 contact positions | Identity |
|---|---:|---:|
| JAK1 | 11/19 | 57.9% |
| JAK2 | 10/19 | 52.6% |
| JAK3 | 9/19 | 47.4% |

Several chemically important positions differ, including TYK2 Glu691, His692, and Arg738. These differences make TYK2-selective recognition structurally plausible, but the pocket is not radically different across the JAK family, and sequence identity is not a binding selectivity measurement.

No permissible raw biochemical dose-response panel, broader kinome selectivity matrix, cellular thermal-shift assay, NanoBRET target-engagement measurement, or JAK-controlled cytokine-signaling experiment was obtained. A crystal structure establishes a bound pose, not affinity, residence time, cellular engagement, or selectivity.

**Strength:** direct structural measurement for TYK2 engagement, with an isotope caveat; **prediction only** for selectivity. The missing observation is a raw, controlled functional dataset measuring deucravacitinib binding or inhibition of TYK2 and JAK1/2/3 at relevant ATP concentrations, ideally complemented by cellular TYK2 target engagement and cytokine-pathway inhibition with JAK-family controls.

## Overall conclusion

| Link | Strongest support obtained | Evidential strength | What remains missing |
|---|---|---|---|
| TYK2 → psoriasis | Protective P1104A association replicated in independent FinnGen and UKB data; low proxy LD; persistent approximate conditional signal | Strong genetic association and causal support, not direct functional proof | P1104A enzymatic/signaling perturbation with isogenic and rescue controls |
| Deucravacitinib → TYK2 | 2.35 Å bound structure; heavy-atom identity; two-chain contact and hydrogen-bond replication | Direct structural engagement, isotope caveat | Exact isotope-resolved or solution binding/affinity measurement |
| TYK2 selectivity | Allosteric pocket separation and JAK contact-position differences | Structural prediction | Raw biochemical kinome panel and cellular target-engagement/selectivity controls |

The evidence supports the triplet as a strong working mechanism, but the public raw data analyzed here do **not** elevate every link to direct functional proof. In particular, neither the missense association nor the crystal structure should be promoted beyond what was measured.
