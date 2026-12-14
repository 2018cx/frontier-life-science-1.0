# IL4R–asthma–dupilumab: independent evidence assessment

## Bottom line

| Link | Strongest evidence obtained | Strength | Conclusion |
|---|---|---|---|
| Disease–target: genetic regulation of `IL4R` → asthma through Th2/IL-4/IL-13 biology | Two asthma GWAS, two independent IL4R-protein pQTL studies, 1000 Genomes LD, Mendelian randomization (MR), and two archived mouse perturbation experiments | **Strong association + MR support for a causal effect of measured IL4R; weak pathway-specific causal evidence** | The `IL4R` locus is convincingly associated with asthma, and genetically predicted measured IL4R protein probably affects asthma under MR assumptions. However, the direction is protective for higher measured IL4R, and the data do not show that the effect is mediated through cell-surface IL4Rα/IL-4/IL-13/STAT6 signaling. The full disease–target mechanism is therefore only partially established. |
| Target–drug: dupilumab → IL4Rα extracellular domain and shared IL-4/IL-13 interface | Experimental dupilumab Fab–IL4Rα crystal complex, experimental IL-4 and IL-13 receptor complexes, interface and steric analyses | **Direct experimental measurement for binding; strong structural inference for masking** | Dupilumab Fab directly contacts the IL4Rα extracellular domain. Its footprint overlaps both cytokine footprints and is sterically incompatible with simultaneous IL-4 or IL-13 occupancy in the analyzed receptor conformations. This is not docking. Affinity, kinetics, intact-IgG behavior, and cellular occupancy were not measured here. |

**Overall:** the public data strongly support dupilumab engagement of IL4Rα and provide substantial genetic support for an `IL4R`-locus effect on asthma. They do **not** establish the entire published mechanistic chain, because the causal genetic effect is directionally discordant with a simple “more receptor signaling causes more asthma” model and is not demonstrated to operate through the Th2/IL-4/IL-13 pathway.

## Data and processing

All conclusions below come from executed analyses of public raw or near-raw data. Literature abstracts, curated drug–target databases, and precomputed association conclusions were not used.

### Genetic data

- Raw harmonized GWAS summary-statistic regions were downloaded from the GWAS Catalog FTP archive:
  - `GCST90469598`: IL4R protein levels, UK Biobank, 47,745 European-ancestry participants.
  - `GCST90179336`: IL4R protein levels, 2,849 Greek participants.
  - `GCST90652530`: asthma, FinnGen + UK Biobank, 71,481 cases and 685,602 controls.
  - `GCST90476024`: asthma, U.S. MVP, 36,823 cases and 398,278 controls.
- The analyzed interval was GRCh38 chr16:26,300,000–28,300,000. Alleles were harmonized before MR. Common, non-palindromic SNPs with pQTL p < 5×10⁻⁸ were LD-clumped at EUR r² < 0.1 using 503 European samples from the 1000 Genomes phase 3 VCF.
- In this chr16 interval, the 1000 Genomes hg19 coordinate equals the GRCh38 coordinate plus 11,321 bp; that offset was used for VCF matching. Summary-statistic positions were taken from `base_pair_location`, not from the UKB `variant_id` field.
- MR used ratio estimates with first-order standard errors, fixed- and random-effects inverse-variance weighted (IVW) models, weighted median, MR-Egger, Cochran Q/I², leave-one-out analyses, single-strongest-instrument analyses, p-value thresholds, and MAF restrictions. An approximate single-signal Bayesian colocalization calculation was also run on LD-pruned sentinels; it is treated as supportive only, not as a full multi-signal coloc/SuSiE analysis.
- Outputs: `analysis/genetics_results.json`, `analysis/mr_ivw.tsv`, `analysis/mr_pairwise.tsv`, `analysis/mr_leave_one_out.tsv`, `analysis/mr_targeted_sensitivity.tsv`, `analysis/ld_lead_pairs.tsv`, `analysis/coloc_sensitivity.tsv`, and `analysis/pqtl_replication.tsv`.

### Structural data

- RCSB PDB experimental X-ray structures: `6WGL` (dupilumab Fab–human IL4Rα complex, 2.82 Å), `3BPN` (IL-4–IL4Rα–IL13Rα1, 3.02 Å), `3BPO` (IL-13–IL4Rα–IL13Rα1, 3.00 Å), and `1IAR` (independent IL-4–IL4Rα complex, 2.30 Å).
- UniProt `P24394` defines IL4Rα as 825 aa, with extracellular domain residues 26–232 and transmembrane segment 233–256.
- Heavy-atom interfaces were measured at a 4.5 Å cutoff. Buried surface area (BSA) was calculated from solvent-accessible surface areas. PDB receptor residues were mapped to UniProt by sequence alignment. Cytokine and antibody footprints were compared after receptor superposition. A random-orientation control rotated the Fab about its centroid 1,000 times.
- Outputs: `analysis/structure_results.json`, `analysis/structure_summary.txt`, and `analysis/structure_contact_residues.tsv`.

### Archived perturbation data

- ArrayExpress `E-GEOD-18010`: 29 mouse lung arrays in a 2×2 design comparing IL4R Q576 versus R576 alleles and absence versus presence of an IL-13 transgene; group sizes were 5, 5, 8, and 11.
- ArrayExpress `E-GEOD-26476`: six mouse lung arrays, two pooled samples per group, comparing wild type, global IL4R knockout, and smooth-muscle IL4R rescue on the knockout background under IL-13 treatment.
- Archive-provided sample tables, SDRFs, and the `A-AFFY-45` platform annotation were used. Values were log2-transformed where required, quantile-normalized, filtered for control probes and low expression, and analyzed by linear models with empirical-Bayes moderated statistics and Benjamini–Hochberg FDR.
- Outputs: `analysis/expression_summary.json`, `analysis/expression_18010_all_contrasts.tsv`, `analysis/expression_26476_all_contrasts.tsv`, and `analysis/candidate_gene_expression.tsv`.

## Link 1: disease–target

### Evidence for an IL4R-locus association

The FinnGen + UKB asthma region contains a lead variant, `rs3785356`, at p = 3.522×10⁻²⁵. The MVP asthma region has a lead variant, `rs3024619`, at p = 5.646×10⁻⁸; no MVP variant in the extracted region passes p < 5×10⁻⁸. Thus the asthma association is very strong in FinnGen + UKB and borderline in MVP. These values come directly from `analysis/genetics_results.json` and `analysis/ld_lead_pairs.tsv`.

The locus signals are physically coherent with the pQTL signals in European LD:

- UKB pQTL instrument `rs8056488` versus FinnGen + UKB asthma lead `rs3785356`: r² = 0.733.
- Greek pQTL instrument `rs8052962` versus `rs3785356`: r² = 0.605.
- `rs8052962` versus MVP asthma lead `rs3024619`: r² = 0.404.
- `rs8056488` versus `rs3024619`: r² = 0.403.

The two pQTL studies also replicate each other. There are 7,991 shared rsIDs with identical alleles. Among 100 variants with p < 10⁻⁵ in both studies, the beta correlation is 0.9944, sign concordance is 100%, and the median absolute beta difference is 0.01099 (`analysis/genetics_results.json`, `analysis/pqtl_replication.tsv`).

The approximate Bayesian colocalization analysis gives PP4 = 1.0 for UKB pQTL versus MVP asthma using 38 sentinels, and PP4 = 0.99999 for Greek pQTL versus FinnGen + UKB asthma using one sentinel. Greek pQTL versus MVP gives PP4 = 0.310 with one sentinel and is sensitive to priors. These results support a shared locus but are not definitive: the calculation assumes a single signal per region, the Greek comparisons have only one sentinel, and European 1000 Genomes LD is an imperfect proxy for the Greek founder-isolate cohort (`analysis/coloc_sensitivity.tsv`).

### Mendelian randomization

The two primary comparisons use non-overlapping cohorts:

| Exposure → outcome | Instruments | Fixed IVW beta | SE | p | OR per exposure unit | Random-effects p | Q p | I² |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| UKB IL4R pQTL → MVP asthma | 38 | −0.1304 | 0.02317 | 1.83×10⁻⁸ | 0.878 | 0.102 | 1.60×10⁻⁷ | 0.625 |
| Greek IL4R pQTL → FinnGen + UKB asthma | 1 | −0.1456 | 0.02346 | 5.46×10⁻¹⁰ | 0.865 | 5.46×10⁻¹⁰ | n/a | n/a |

Source: `analysis/mr_ivw.tsv`.

For the 38-instrument UKB → MVP analysis, the weighted median is −0.1492 and MR-Egger slope is −0.1202 (p = 0.00658); the Egger intercept is 0.00326 (p = 0.499), providing no clear evidence of directional pleiotropy in that analysis. The Greek result is driven by `rs8052962` alone and therefore cannot test instrument-level pleiotropy.

Additional comparisons point in the same direction:

- UKB pQTL → FinnGen + UKB asthma, acknowledging UKB cohort overlap: 33 instruments, fixed beta −0.1606 (p = 1.59×10⁻²⁷), random beta −0.0919 (p = 0.00635), I² = 0.721. The Egger intercept is significant here (p = 0.0274), so pleiotropy or cohort overlap cannot be excluded.
- Greek pQTL → MVP asthma: beta −0.07168 (p = 0.0104), OR 0.931.
- Meta-analyzed UKB + Greek pQTL → MVP asthma: fixed beta −0.1098 (p = 3.67×10⁻⁹), random p = 0.077.
- Meta-analyzed UKB + Greek pQTL → FinnGen + UKB asthma: fixed beta −0.1620 (p = 1.03×10⁻³⁹), random p = 0.00065.

Single-strongest-instrument analyses remain negative:

- `rs8056488` → FinnGen + UKB asthma: beta −0.2228, p = 1.76×10⁻¹⁵, OR 0.800.
- `rs8056488` → MVP asthma: beta −0.1492, p = 2.56×10⁻⁴, OR 0.861.
- `rs8052962` → FinnGen + UKB asthma: beta −0.1456, p = 5.46×10⁻¹⁰, OR 0.865.
- `rs8052962` → MVP asthma: beta −0.07168, p = 0.0104, OR 0.931.

Source: `analysis/mr_targeted_sensitivity.tsv`.

Leave-one-out analyses show that no single UKB instrument reverses the UKB → MVP estimate: all 38 omissions remain negative, with beta from −0.1429 to −0.1115 and maximum p = 1.60×10⁻⁵. All 33 leave-one-out UKB → FinnGen + UKB estimates also remain negative, with beta from −0.1711 to −0.1366 (`analysis/mr_leave_one_out.tsv`).

### Evidence against, and limits of, the pathway-specific causal claim

1. **Direction:** every primary and sensitivity MR estimate is negative. Higher genetically predicted measured IL4R protein is associated with lower asthma odds. This does not provide directional support for a model in which reducing IL4Rα signaling is beneficial; if anything, it points the other way for the measured protein phenotype. Because the protein species is not resolved, this is not a direct test of membrane receptor signaling.
2. **Heterogeneity:** the multi-instrument UKB analyses have significant Cochran Q and I² of 0.62–0.72. Random-effects estimates attenuate, and UKB → MVP loses conventional significance (p = 0.102). This is consistent with heterogeneity, pleiotropy, exposure-measurement differences, or a non-uniform causal effect.
3. **Exposure identity:** the pQTL trait is measured IL4R protein. The data do not establish whether the measured species is soluble IL4R, cell-surface IL4Rα, or a mixture. Consequently, the MR direction cannot be mapped cleanly onto dupilumab-mediated blockade of signaling-competent cell-surface receptor.
4. **Cohort overlap:** UKB pQTL and FinnGen + UKB asthma are not fully independent. The disjoint UKB → MVP and Greek → FinnGen comparisons reduce this concern, but the Greek comparison has only one instrument.
5. **Perturbation arrays do not rescue the pathway claim.** In `E-GEOD-18010`, the IL4R-allele × IL-13-transgene interaction has zero probes at moderated FDR < 0.05 among 45,007 tested probes; other contrasts have zero or one hit and none at FDR < 0.01. Candidate pathway genes including `Il4`, `Il13`, `Il13ra1`, `Stat6`, `Ccl11`, `Ccl24`, `Clca1`, `Arg1`, and `Tslp` do not survive multiple-testing correction. In `E-GEOD-26476`, none of the three contrasts has a moderated FDR < 0.05 hit among 44,746 probes. That study has only two pools per group, so its many nominal p < 0.05 results are exploratory. These are negative/weak perturbation results, not proof that the pathway is absent (`analysis/expression_summary.json`).

**Disease–target assessment:** strong association and MR evidence support a likely causal effect of genetically regulated measured IL4R protein on asthma. The evidence does **not** establish that this effect acts through Th2/IL-4/IL-13 signaling, and its protective direction is not the direction expected from a simple receptor-signaling model. The missing observation is a human, cell-type-resolved measurement of signaling-competent membrane IL4Rα and a mediation analysis linking IL4R-regulating variants to IL-4/IL-13-induced STAT6 activity and asthma, ideally combined with perturbation of IL4Rα in relevant airway/immune cells.

## Link 2: target–drug

### Direct dupilumab Fab–IL4Rα binding measurement

`6WGL` is an experimental 2.82 Å crystal structure containing a dupilumab Fab bound to human IL4Rα. The observed receptor spans UniProt residues 26–221, entirely within the extracellular domain 26–232, and has 99.44% sequence identity to the UniProt receptor sequence (`analysis/structure_results.json`).

At a 4.5 Å heavy-atom cutoff, the Fab–receptor interface has:

- 218 heavy-atom contact pairs;
- 13 receptor-contact residues and 18 antibody-contact residues;
- minimum heavy-atom distance 2.482 Å;
- BSA 714.31 Å²;
- 48 polar atom pairs and three candidate salt-bridge residue pairs.

The random-orientation control strengthens the interpretation that this is a specific interface rather than an incidental proximity: among 1,000 rotations about the fixed Fab centroid, 497 were sterically allowed at a minimum receptor distance ≥2.4 Å, but the largest contact count among those allowed rotations was 91, compared with 218 observed. This control is not a full six-dimensional rigid-body search, but it shows that the observed interface is unusual among the sampled allowed orientations.

### Occupation or masking of the shared IL-4/IL-13 interface

Experimental cytokine complexes define the receptor footprints:

| Interface | Heavy-atom contacts at 4.5 Å | Receptor-contact residues | BSA |
|---|---:|---:|---:|
| Dupilumab Fab–IL4Rα | 218 | 13 | 714.31 Å² |
| IL-4–IL4Rα | 258 | 16 | 1,354.13 Å² |
| IL-13–IL4Rα | 153 | 14 | 1,360.16 Å² |

Source: `analysis/structure_summary.txt`.

IL-4 and IL-13 share 12 receptor-contact residues, with Jaccard similarity 0.6667. Dupilumab overlaps the IL-4 footprint at UniProt residues 64, 66, 92, 93, and 97, and overlaps the IL-13 footprint at residues 64, 66, 92, and 97. Residues 64, 66, 92, and 97 are contacted by the Fab and by both cytokines, directly supporting the claim that dupilumab masks a shared receptor interface.

An independent IL-4–IL4Rα structure, `1IAR`, reproduces the IL-4 receptor footprint with Jaccard similarity 0.7368 versus `3BPN`. Receptor-aligned steric comparisons show that the Fab and cytokines cannot occupy the receptor simultaneously in the analyzed conformations:

- Fab versus `3BPN` IL-4: minimum heavy-atom distance 0.488 Å and 995 atom pairs within 4 Å.
- Fab versus `3BPO` IL-13: minimum heavy-atom distance 0.310 Å and 2,345 atom pairs within 4 Å.
- Fab versus `1IAR` IL-4: minimum heavy-atom distance 0.214 Å and 863 atom pairs within 4 Å.

The receptor Cα alignment RMSDs are 2.17 Å for `3BPN`, 2.04 Å for `3BPO`, and 1.75 Å for `1IAR`. The near-zero Fab–cytokine distances indicate incompatible fixed geometries, not literal distances in a simultaneous complex. Nevertheless, the result is consistent across two independent IL-4 structures and the IL-13 structure.

**Target–drug assessment:** the crystal complex is direct experimental evidence that dupilumab Fab binds the IL4Rα extracellular domain. Footprint overlap and receptor-superimposed steric clashes are strong structural evidence that the Fab occupies or masks the receptor surface used by both IL-4 and IL-13. This is substantially stronger than docking or sequence-based prediction.

The remaining limitations are explicit: `6WGL` contains a Fab, not intact IgG; the analysis does not measure affinity, association/dissociation kinetics, cell-surface receptor occupancy, patient occupancy, or a functional IL-4/IL-13 competition assay. A direct cellular competition experiment with intact dupilumab, IL-4/IL-13 stimulation, and a downstream STAT6 readout would close that gap.

## Full-chain conclusion and exact missing evidence

The full chain is **not fully established** by these public-data analyses:

- **Established strongly:** dupilumab engages the IL4Rα extracellular domain and structurally masks a receptor interface shared by IL-4 and IL-13.
- **Established strongly but with a caveat:** the `IL4R` locus is associated with asthma, and measured IL4R protein probably has a causal effect on asthma under MR assumptions.
- **Not established:** that the causal genetic effect is mediated specifically through Th2/IL-4/IL-13 signaling, and that its direction corresponds to the effect of dupilumab blocking cell-surface IL4Rα.

The decisive missing observations are:

1. A pQTL/eQTL or genetic instrument that distinguishes soluble IL4R from signaling-competent membrane IL4Rα in relevant human airway and immune cells.
2. A human mediation analysis connecting IL4R-regulating variation to IL-4/IL-13-induced STAT6 activity and asthma, rather than to measured protein and asthma alone.
3. A controlled perturbation showing that altering membrane IL4Rα changes IL-4/IL-13 signaling and an asthma-relevant phenotype in the same system.
4. For the drug link, intact-dupilumab affinity/kinetics and a cell-based IL-4/IL-13 competition/occupancy assay.

These gaps should not be filled by promoting association to causation, MR to direct pathway mediation, or structural masking to a measured functional assay.

## Reproduction

The analyses can be rerun from the cached public data with:

```sh
python /app/analysis/analyze_structure.py
python /app/analysis/analyze_genetics.py
python /app/analysis/analyze_expression.py
```

The expression rerun log is `analysis/logs/expression_rerun.log`; it completes successfully after the JSON logging fix. All quantitative statements above are present in the referenced saved outputs.
