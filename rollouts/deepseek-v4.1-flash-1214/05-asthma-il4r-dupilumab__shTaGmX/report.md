# Evidence audit: IL4R in asthma and dupilumab engagement

## Verdict and evidence levels

| Link | What the executed analyses establish | Strength |
|---|---|---|
| Genetic regulation of IL4R to asthma | A cis expression variant is strongly associated with IL4R expression and asthma, and the Wald ratio estimates a protective effect of higher normalized IL4R expression. Lung eQTLs give the same qualitative result. | Association plus causal **prediction** under Mendelian-randomization assumptions. The inability to separate expression from linked IL4R coding variants prevents a definitive expression-specific causal claim. |
| IL4R to the IL-4/IL-13/type-2 response | In a controlled HDM-asthma experiment, dupilumab versus matched IgG lowers a prespecified type-2 transcript module and individual IL-13-driven inflammatory genes. An orthogonal mouse knockout experiment shows strong IL4R dependence of several IL-13-induced markers. | **Perturbation with controls** in mouse disease models. It supports pathway mediation but does not measure human mediation or an asthma exacerbation endpoint. |
| Dupilumab to IL4Rα and the shared cytokine interface | The 2.82 Å crystal record 6WGL is a physical co-complex of a Fab explicitly annotated as dupilumab and human IL4Rα. Its receptor contacts overlap contacts seen in separate IL-4 and IL-13 receptor complexes, including six receptor residues used by both cytokines. | **Direct structural measurement** of binding geometry and interface occupancy. It is not an affinity, kinetic, cellular-occupancy, or patient-tissue measurement. |

The full chain has strong molecular and perturbation support, but it is not a fully human causal proof. The main missing human observation is an intervention or naturally occurring regulatory perturbation that changes IL4R abundance, changes downstream IL-4/IL-13 signaling, and changes asthma independently of linked coding or pleiotropic effects.

## Disease-target: human genetic evidence

I used GRCh38 coordinates for IL4R (Ensembl `ENSG00000077238`, chromosome 16:27,313,462–27,365,558) and queried the raw GTEx v8 whole-blood and lung expression-QTL tables through their tabix indices over a ±1 Mb window. The eQTL effect allele in these tables is the alternate allele. I matched each variant to the R12 FinnGen asthma summary statistics by position and ref/alt alleles; the blood and lung lead alleles matched without a strand flip. FinnGen `J10_ASTHMA_EXMORE` contains 59,100 cases and 259,839 controls. Its raw per-variant record supplied the outcome effect and standard error.

The whole-blood gene table contained one independent IL4R signal in the Catalogue's permuted results, represented by rs6498011. I used the same variant's marginal eQTL coefficients to retain its standard error and calculated the Wald ratio and first-order delta-method standard error.

| Tissue and instrument | eQTL effect on IL4R | Asthma effect | Wald MR, per normalized IL4R-expression unit | Instrument checks |
|---|---:|---:|---:|---|
| Blood, rs6498011 A→G | β=0.218465, SE=0.0340009, p=2.53×10⁻¹⁰ | β=−0.0457269, SE=0.00686936, p=2.80×10⁻¹¹ | β=−0.2093 (95% CI −0.2981 to −0.1206), OR=0.811 (0.742–0.886), p=3.78×10⁻⁶ | F=41.3; cis-expression R²=2.26%; ALT frequency=0.616 |
| Lung, rs2239348 A→G | β=−0.17669, SE=0.046228, p=1.49×10⁻⁴ | β=0.0438312, SE=0.00656656, p=2.47×10⁻¹¹ | β=−0.2481 (95% CI −0.3947 to −0.1015), OR=0.780, p=9.10×10⁻⁴ | F=14.6; cis-expression R²=1.53%; ALT frequency=0.570 |

Both rows say the same thing after allele orientation is respected: genetically higher IL4R expression predicts lower asthma log-odds. The blood estimate is well powered by its instrument, while the lung estimate is weaker (F=14.6) but is directionally concordant in the relevant organ.

These are not independent genetic replications. The two lead variants are in the same locus, and their 1000 Genomes CEU estimate is r²=0.461 with D′=0.964. The tissues also come from overlapping GTEx donors. Thus this is tissue convergence, not evidence from two independent cohorts or two independent instruments.

There are consequential limitations. One independent signal cannot support MR-Egger, a weighted median, leave-one-out, or a meaningful heterogeneity test. The instrument is inside a locus containing regulatory and coding variation, including variation that can alter receptor signaling. Without a colocalized protein QTL, fine-mapped causal-variant analysis, and conditioned instruments, the statistically causal object may be a linked IL4R variant rather than transcript abundance itself. The protective direction for higher transcript abundance is also opposite to the simplification that more receptor necessarily means more disease. This does not contradict receptor blockade: blockade reduces signaling from whatever receptor is present, whereas the eQTL can tag isoforms, cell-type expression, regulatory feedback, or coding variants. It does mean that the human MR sign should not be reinterpreted as evidence that inhibiting IL4R increases risk.

The supported human-genetic conclusion is therefore **causal prediction for the IL4R locus with a reproducible blood/lung direction**, not definitive proof that expression abundance alone causes asthma.

## Disease-target: perturbation of the type-2 response

GSE140900 provides the strongest controlled perturbation in the available data. Its GEO metadata identifies the anti-IL4Rα reagent in this experiment as dupilumab and describes humanized HDM-asthma mice treated with dupilumab or human IgG4. I used the submitted mouse Entrez-count table and sample titles rather than an expression summary. I retained genes with mean count at least 5, converted counts to log2(CPM+1) using each library's total, compared treatment with the matched control using Welch tests, and applied Benjamini-Hochberg correction across genes within each contrast.

For a prespecified type-2 module I used *Il13*, *Ccl11*, *Ccl17*, *Ccl22*, *Ccl8*, *Ccl7*, *Socs3*, *Il13ra2*, *Il6*, and *Cxcl1*. The module score is the mean of the within-gene z scores. This definition was set before the antibody contrasts. At HDM week 19, dupilumab (n=13) versus human IgG4 control (n=13) changed the score from 0.739 to −0.706, a difference of −1.445 SD (Welch p=5.08×10⁻⁶). The two sample batches gave the same direction: −1.685 SD (n=6/group, p=0.0033) and −1.238 SD (n=7/group, p=0.000375).

Individual prespecified transcripts gave concordant results:

| Transcript | Dupilumab minus IgG4 log2(CPM) | Gene-level FDR |
|---|---:|---:|
| *Il13* | −1.13 | 0.0020 |
| *Il5* | −0.60 | 0.013 |
| *Ccl11* | −2.64 | 0.00042 |
| *Ccl17* | −1.77 | 0.00052 |
| *Ccl22* | −0.86 | 0.0013 |
| *Ccl8* | −1.64 | 0.0011 |
| *Il6* | −0.90 | 0.0024 |
| *Il13ra2* | −1.08 | 0.0011 |
| *Clca1* | −2.81 | 0.022 |

The IL-4-only and IL-13-trap arms shifted the module by −0.764 SD (p=0.00079) and −0.707 SD (p=8.31×10⁻⁵), respectively. I did not test the blocker arms directly against one another, so these numbers do not establish statistical superiority of receptor blockade over either single-cytokine intervention. They do show that the transcriptional phenotype is sensitive to several perturbations of this axis.

GSE26476 is an orthogonal genetic control. It supplies normalized lung expression for two mice of each genotype, all treated with IL-13: wild type, whole-body *Il4r* knockout, and knockout with a smooth-muscle *Il4r* transgene. Using the GPL1261 probe annotation, the knockout reduced type-2 markers relative to wild type by 9.38 log2 for *Clca1* (probe 1416306_at), 8.64 for *Chil4*, and 6.98 for *Rnase2a*. This experiment lacks an IL-13-untreated group, so genotype and cytokine-response effects cannot be separated. Smooth-muscle rescue also did not restore the broad transcriptome: only 82 of the 1,455 probes with an absolute wild-type/knockout difference above 0.5 moved back by more than 0.25 log2 in the rescue direction. Whole-lung dilution and the restricted cell type can explain that result, but it makes the rescue exercise weak evidence for specificity.

Taken together, these are perturbation experiments with controls in mouse asthma models. They establish that intact IL4R is required for a substantial IL-13-inducible type-2 transcriptional response and that dupilumab treatment suppresses that response in the HDM model. They do not measure human airway mediators, human asthma symptoms, or mediation of the rs6498011 asthma association.

## Target-drug: the physical complex and interface

I parsed the atomic coordinates from three RCSB records:

- 6WGL, 2.82 Å: chains explicitly annotated as dupilumab Fab heavy, dupilumab Fab light, and human IL-4 receptor subunit alpha.
- 1IAR, 2.30 Å: the IL-4/IL4Rα complex.
- 3BPO, 3.00 Å: the IL-13/IL-13Rα1/IL4Rα ternary complex.

I selected protein heavy-atom pairs within 4.5 Å, mapped IL4Rα residues to UniProt P24394 by global sequence alignment, and compared receptor contact residue sets rather than using docking. In 6WGL the Fab contacts 15 IL4Rα residues. The shortest receptor–Fab distance was 2.43 Å. A Shrake-Rupley calculation on the deposited coordinates estimates 943 Å² of receptor surface buried by the two Fab chains; the corresponding IL-4 comparison gives an orienting estimate of 803 Å². These surface areas depend on crystal conformation and are not binding energies.

The residue overlap is direct:

| Interface comparison | Shared IL4Rα contact residues |
|---|---:|
| Dupilumab–IL4 | 9 of 17 IL-4 contact residues |
| Dupilumab–IL13 | 6 of 14 IL-13 contact residues |
| IL-4–IL13 | 11 of 14 IL-13 contact residues |
| Dupilumab coverage of the IL-4/IL-13 common site | 6 of the 11 common residues |

The six receptor residues directly contacted by dupilumab, IL-4, and IL-13 are L64, F66, D92, V94, A96, and D97 (UniProt P24394 numbering). This contact-overlap test establishes direct occupancy at those positions; it does not calculate whether the Fab sterically blocks every other common-site residue.

This is direct measurement that dupilumab forms a physical complex with the IL4Rα extracellular domain and occupies a receptor patch substantially shared by IL-4 and IL-13. It supports the “dual cytokine shared receptor” mechanism at atomic resolution. A static co-crystal does not measure solution affinity, association/dissociation rates, membrane receptor occupancy, or duration of blockade in a patient.

## Evidence against and unresolved gaps

The main contrary or limiting observations are:

1. The human MR direction says higher IL4R expression is protective, whereas the drug intervention blocks receptor function and lowers type-2 transcripts. Both signs can be biologically compatible, but they use different perturbations and do not form a simple directional cross-validation.
2. The genetic evidence rests on one correlated locus and lacks protein-QTL colocalization, conditional fine-mapping, and multiple independently associated instruments. The lung and blood results are correlated and redundant rather than an independent replication.
3. The controlled transcriptional interventions are mouse models. GSE140900 uses a humanized mouse asthma model and supplies strong treatment-versus-IgG evidence, but it has no human outcomes. GSE26476 lacks an untreated baseline and has incomplete whole-lung rescue.
4. Structural contact overlap establishes interface occupancy, not quantitative pharmacology. A picomolar affinity or a dose-dependent human receptor-occupancy claim would require biochemical or cellular measurements that these files do not contain.

Closing the human causal gap would require one or more of the following: multiple independent cis instruments with colocalization and fine-mapping that separate IL4R abundance from coding variants; a replicated pQTL with the same causal variant; or randomized human IL4R blockade with longitudinal airway and blood type-2 mediators plus an asthma outcome, analyzed as mediation with pre-specified pathway markers. Directly establishing the drug pharmacology would additionally require binding affinity/kinetics, on-cell IL4R occupancy, and demonstrated blockade of both IL-4- and IL-13-driven signaling.

## Reproducibility

Scripts and intermediate files are under `/app/analysis/`. The principal execution records are:

- `mr_il4r.py` and `gtex_blood_il4r.tsv`: blood eQTL harmonization and Wald MR.
- `gtex_lung_il4r.tsv`, `finngen_asthma_il4r_locus.tsv`, and `il4r_ld.json`: lung contrast, outcome locus, and CEU LD.
- `analyze_gse140900.py` and `GSE140900_*_all.tsv`: count normalization, module score, and gene-level contrasts.
- `analyze_gse26476.py` and `GSE26476_effects_annotated.tsv`: orthogonal knockout analysis.
- `structural_interface.py`, `compare_interfaces.py`, and `interface_*.tsv`: atomic-distance contacts and overlap.
- `results_summary.txt`: consolidated numeric output from the MR, interface comparison, and GSE140900 analyses.

