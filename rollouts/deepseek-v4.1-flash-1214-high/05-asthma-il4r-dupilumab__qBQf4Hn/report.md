# Rebuilding the IL4R–asthma–dupilumab chain

## Conclusions

**Disease → target: moderate genetic prediction, not proven causality or Th2 mediation.** Genetically higher whole-blood *IL4R* expression predicts lower asthma risk in two large resources, and the leading variants are strongly cis-associated with *IL4R*. The strongest available pleiotropy check is mixed: eQTLGen contains only two independent genome-wide-significant instruments; one accounts for 96% of the IVW weight, and the two Wald estimates disagree (heterogeneity *Q* = 5.79, 1 d.f., *P* = 0.016). This supports a reproducible target–disease prediction, but it does not establish that a variant-induced change in IL4R signaling, acting through the IL-4/IL-13 pathway, causes asthma.

**Target → drug: direct structural measurement of engagement and partial interface overlap.** PDB 6WGL is an X-ray structure of the dupilumab Fab bound to the human IL4R extracellular domain (2.82 Å). Heavy-atom contact analysis found 53 receptor–Fab residue contacts at 4.5 Å involving 15 IL4R residues. Eight of those residues contact IL-4 and six contact IL-13 in independently deposited receptor complexes. IL-4 and IL-13 themselves share 12 IL4R contact residues. Thus dupilumab directly occupies a substantial part of the receptor surface used by both ligands. The structure does not provide binding affinity, physiological occupancy, or cellular neutralization of both ligands.

The two links are therefore unequal. The structural engagement link is direct experimental evidence. The genetic link is a prediction with unexplained instrument heterogeneity. The chain is biologically coherent at IL4R, but the claim that the asthma genetic effect is mediated through the IL-4/IL-13 pathway remains an inference.

## Data and analyses

I used raw or near-raw measurements only:

- GTEx v8 whole-blood eQTL results for *IL4R* (670 eQTL samples), its GTEx variant-level LD matrix, GTEx DAP-G fine-mapping results, and GTEx v10 whole-blood results at the same lead variant (800 eQTL samples) as a sensitivity analysis. GTEx v8 and v10 overlap in donors, so v10 is not an independent replication.
- eQTLGen's 2019 FDR-significant cis-eQTL table. I streamed the file and retained all 427 rows for *IL4R* (row-specific N 8,346–31,470; median 31,348). I lifted GRCh37 coordinates to GRCh38 with the UCSC chain and used 503 European-ancestry samples from the 1,000 Genomes high-coverage release to calculate LD directly.
- FinnGen R12 summary statistics for `J10_ASTHMA_EXMORE` (59,100 cases and 259,839 controls), plus other asthma definitions as phenotype sensitivity analyses. No curated FinnGen or GWAS Catalog association conclusion was used.
- Ensembl variation/VEP annotations for the GTEx lead variant.
- RCSB coordinates and entry metadata for PDB 6WGL (dupilumab Fab–IL4R, 2.82 Å), 3BPL (IL-4–IL4R–common gamma, 2.93 Å), 3BPN (IL-4–IL4R–IL13RA, 3.02 Å), and 3BPO (IL-13–IL4R–IL13RA, 3.00 Å).

The genetic script is [genetic_mr.py](/app/analysis/genetic_mr.py), and the larger eQTLGen analysis is [eqtlgen_ld_mr.py](/app/analysis/eqtlgen_ld_mr.py). The structural script is [structural_interfaces.py](/app/analysis/structural_interfaces.py). Results used below are in [genetic_mr_summary.json](/app/analysis/results/genetic_mr_summary.json), [eqtlgen_mr_summary.json](/app/analysis/results/eqtlgen_mr_summary.json), and [structural_interfaces.json](/app/analysis/results/structural_interfaces.json).

For MR, I harmonized exact chromosome, position, reference allele, and effect allele. The GTEx analysis used the published NES as the exposure effect per expression SD. Because GTEx reports P values rather than SEs in these endpoints, I reconstructed SE as `abs(NES) / Phi^-1(1 - P/2)` and included exposure uncertainty in the first-order delta-method SE. eQTLGen reports Z rather than beta, so I approximated the standardized-expression effect as `Z / sqrt(2pqN)` using the harmonized allele frequency and included `1/sqrt(2pqN)` as its SE. That scaling makes the eQTLGen effect magnitudes approximate, although the causal direction and heterogeneity are based on the reported Z scores.

## Disease–target link

### GTEx cis-eQTL MR

Seventy-three GTEx v8 variants had *IL4R* eQTL *P* < 5×10^-8. Greedy clumping at measured GTEx LD *r*² < 0.001 left one independent instrument: rs8060025 (chr16:27315893 T>G, GRCh38). The G allele raises *IL4R* expression and lowers asthma odds:

| Quantity | Estimate |
|---|---:|
| GTEx eQTL NES per G allele | 0.1776 |
| GTEx eQTL *P* | 8.04×10^-30 |
| Instrument *F* | 128.7 |
| FinnGen asthma log-OR per G allele | −0.04545 (SE 0.00687) |
| FinnGen asthma association *P* | 3.69×10^-11 |
| MR OR per 1-SD higher predicted *IL4R* expression | **0.774** (95% CI 0.709–0.845) |
| MR *P* | 1.10×10^-8 |

The same variant in GTEx v10 had NES 0.1642 and *P* = 3.92×10^-30, giving OR 0.758 (95% CI 0.690–0.834). This reproduces the direction and size, but the donors overlap the v8 analysis.

The result is not finely resolved to a single variant. GTEx DAP-G placed five variants in the *IL4R* credible set; the highest posterior inclusion probabilities were 0.473 (rs8052962) and 0.437 (rs8060025). Ensembl annotated rs8060025 as an intronic variant within *IL4R* and as an enhancer-region variant for the G allele. It is therefore a plausible regulatory proxy, but the measured coordinates do not show which transcript-regulatory element is causal.

### Higher-powered eQTLGen MR and the control that limits the conclusion

eQTLGen had 317 *IL4R* associations with *P* < 5×10^-8. After exact allele matching to FinnGen and requiring 1,000 Genomes EUR genotypes, 310 genome-wide-significant variants were clumped at *r*² < 0.001. This left two independent instruments:

| Instrument | eQTL Z (*P*) | Wald OR per expression SD (95% CI) | Wald *P* |
|---|---:|---:|---:|
| rs1110470 | 29.34 (3.06×10^-189) | 0.821 (0.776–0.869) | 7.13×10^-12 |
| rs8055597 | 5.95 (2.72×10^-9) | 1.160 (0.880–1.530) | 0.291 |

Their 1,000 Genomes EUR LD was below 0.001. Inverse-variance weighting gave OR 0.832 under fixed effects (95% CI 0.788–0.880, *P* = 7.76×10^-11). With multiplicative random effects to accommodate heterogeneity, the interval widened to 0.729–0.951 (*P* = 0.0068), but the Cochran *Q* was 5.79 on 1 d.f. (*P* = 0.016). Because the eQTLGen SEs are derived from Z scores and allele frequencies, the heterogeneity statistic is approximate; the discordant instrument directions themselves are based on the reported signed Z scores. rs1110470 supplied 96.0% of the IVW weight. Thus the overall estimate mainly restates the first instrument; the second instrument is imprecise and points the other way. With only two instruments, Egger or weighted-median pleiotropy diagnostics would add little and cannot reliably distinguish horizontal pleiotropy from sampling variation.

There is positive convergence at the locus. GTEx also reports the eQTLGen lead rs1110470 as an *IL4R* blood eQTL (NES 0.121, *P* = 4.28×10^-15), and rs1110470 and the GTEx lead rs8060025 have *r*² = 0.528 in the 1,000 Genomes EUR reference. In GTEx blood, rs8060025 had a far stronger association with *IL4R* (*P* = 8.04×10^-30) than with the two other reported genes, CTD-3203P2.1 (*P* = 3.72×10^-5) and FLJ21408 (*P* = 5.44×10^-6). This supports cis specificity to *IL4R* in the measured tissue. It does not exclude effects on an unmeasured transcript or tissue because conditional analysis and joint eQTL–asthma colocalization were not performed.

The direction was stable across three additional FinnGen asthma definitions for rs1110470: main-diagnosis asthma (log-OR −0.0457, *P* = 2.23×10^-10), allergic asthma (−0.0837, *P* = 4.53×10^-11), and unspecified asthma (−0.0290, *P* = 8.17×10^-4). These endpoints share cases, so this is phenotype sensitivity rather than independent replication.

### Interpretation and missing causal observation

The MR estimates predict that genetically higher whole-blood *IL4R* expression lowers asthma risk. This is stronger than an unadjusted disease–gene correlation because the cis variant precedes disease and the exposure and outcome are measured in separate resources. It remains a prediction because the instrument set cannot separate a direct *IL4R* effect from pleiotropy or linkage to another regulatory mechanism, and the formal heterogeneity test is adverse.

No analysis here directly perturbs IL4R and measures a downstream IL-4/IL-13 response. The structural complexes identify IL4R as the shared receptor component for IL-4 and IL-13, but receptor identity does not show that the asthma-associated genetic effect is mediated through that signaling pathway. Establishing that step requires a controlled perturbation of *IL4R* (for example, loss- or gain-of-function in primary airway or Th2 cells) that measures ligand-induced signaling and a Th2 effector readout, or a formal mediation analysis using independent genetic instruments for IL4/IL13-pathway intermediates and asthma. Full-summary eQTL–asthma colocalization, conditional eQTL analysis, and several low-LD functional instruments would also be needed to resolve the causal variant and test horizontal pleiotropy.

## Target–drug link

PDB 6WGL contains dupilumab heavy and light chains bound to human IL4R (UniProt P24394; structure chain C). Residue 1 of the construct maps to UniProt residue 26, so I report both structure numbering in the JSON and UniProt numbering here. I counted a residue pair as contacting when any non-hydrogen atoms were within 4.5 Å, repeated the analysis at 5.0 Å, and compared receptor residues by their common IL4R sequence positions.

| Comparison | Contacting residue pairs at 4.5 Å | Unique IL4R residues |
|---|---:|---:|
| Dupilumab heavy chain–IL4R | 39 | 13 |
| Dupilumab light chain–IL4R | 14 | 7 |
| Dupilumab Fab (combined)–IL4R | 53 | 15 |
| IL-4–IL4R (3BPL) | 38 | 15 |
| IL-4–IL4R replicate (3BPN) | 34 | 16 |
| IL-13–IL4R (3BPO) | 30 | 14 |

The combined dupilumab interface contacts IL4R residues 63, 64, 66–70, 72, 89, 91–94, 96, and 97 (UniProt numbering). The IL-4 and IL-13 interfaces share 12 IL4R residues (12 of 15 IL-4 contacts and 12 of 14 IL-13 contacts). Dupilumab contacts eight of its 15 IL4R residues at the IL-4 interface and six at the IL-13 interface; six of those—IL4R 64, 66, 92, 94, 96, and 97—are in the patch used by both ligands. Eight of the 17 residues in the union of the IL-4 and IL-13 interfaces are also dupilumab contacts. At 5.0 Å the result is unchanged in direction: dupilumab contacts 17 IL4R residues, sharing nine with IL-4, seven with IL-13, and nine with their union.

This is a direct co-complex measurement, not docking or a predicted complex. The shared contact patch supports occupation and steric masking of a receptor surface used by both IL-4 and IL-13. The overlap is partial rather than complete, so the coordinates alone do not quantify how much each ligand's binding is blocked.

The principal limitations are biological rather than computational. 6WGL uses a Crystal Kappa Fab rather than the full bivalent IgG, so Fc effects and avidity are outside the measurement. Crystallographic contacts do not give a dissociation constant, association rate, or receptor occupancy at clinical concentrations. The PDB entries also do not supply a matched cellular competition experiment showing inhibition of IL-4 and IL-13 responses. Those observations would require surface-plasmon-resonance or isothermal-titration-calorimetry measurements on the full antibody and IL4R extracellular domain, concentration-resolved receptor-occupancy assays, and signaling experiments comparing both ligands with dupilumab.

## Overall assessment

The drug–receptor claim is well supported at the level of direct structural measurement: dupilumab binds the IL4R extracellular domain and contacts a common IL-4/IL-13 receptor patch. The disease–target claim is supported as a reproducible genetic prediction that higher *IL4R* expression is associated with lower asthma risk, with convergence across GTEx, eQTLGen, and multiple FinnGen asthma definitions. It does not reach causal or pathway-mediation proof because the independent instrument evidence is heterogeneous, the causal variant is unresolved, and no controlled IL4R perturbation links the genetic effect to downstream IL-4/IL-13 signaling and Th2 pathology.
