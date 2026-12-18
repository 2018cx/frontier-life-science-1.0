# ERBB2 (HER2), HER2-overexpressing breast cancer, and trastuzumab

## Scope and bottom line

This is a data-first reconstruction of the chain, not a review of conclusions supplied by a curated target database or the backing publication. I used public molecular measurements and experimental coordinates, wrote all analyses in `analysis/`, and retained the raw-file-derived per-sample or per-model results in `analysis/tables/`. An accession is cited only as the data resource queried, not as evidence that its title or annotation supplies my answer.

| Link | Execution and evidence grade | Conclusion and boundary |
|---|---|---|
| ERBB2 amplification -> ERBB2 overexpression in primary breast tumours | **Association + prediction**, measured from matched GDC DNA segmentation and RNA | Strong association in 1,098 exact primary-tumour CN/RNA matches (Pearson `r=0.825`, Spearman `rho=0.663`). The log-ratio call is not a clinical FISH/IHC label. |
| ERBB2 amplification/overexpression -> dependence on ERBB2 for cell fitness | **Inferred model-level CRISPR perturbation with negative controls**, not guide-level raw-data proof | Highly selective within breast models with absolute CN>=8: median knockout effect -1.665 versus -0.170, `p=0.000202` (Mann–Whitney). This is causal for the CRISPR-perturbed gene in these cell models, but not proof of patient tumour growth in vivo. |
| Trastuzumab -> direct HER2 binding | **Direct experimental measurement + independent-method convergence** | X-ray and cryo-EM coordinates both show extensive trastuzumab Fab–HER2 contacts and buried interface surface. This is stronger than docking; neither a model crystal nor a contact count measures affinity, exposure or efficacy. |
| Trastuzumab engagement -> antitumour activity specifically via HER2 | **Perturbation with controls in cell culture; insufficient to establish binding-specific in vivo causality** | Six-day cultured-cell treatment gives extensive transcriptional/cell-cycle perturbation controlled against untreated cells. These data lack isotype, binding-defective antibody, genetic epistasis and tumour-growth controls. Therefore this final step remains the weak link in this reconstruction. |

No causal promotion is made from the patient before/after arrays, from genomic co-occurrence, or from structure. I did not test clinical survival benefit or randomized disease response.

## Provenance, completeness and computation

- **DepMap 24Q2, Figshare article 25880521:** `CRISPRGeneEffect.csv` (419,330,454 bytes; MD5 `d10d73692672380b3792231549e97d5a`), `OmicsAbsoluteCNGene.csv` (141,912,994; `f784a67fa640d7e353a052cb3694668b`), and `OmicsExpressionProteinCodingGenesTPMLogp1.csv` (460,868,099; `f00c434db50d811544ac4d047003979f`), plus `Model.csv`, essential/nonessential gene lists and the release README. Sizes and MD5s matched the archive for the three main matrices. These are gene-effect abstractions, not guide-level counts. The Humagne raw-readcounts transfer did not complete and its log is incomplete, so there is no guide-quality or raw-LFC validation claim here.
- **GDC / TCGA-BRCA:** STAR-count TSVs with `tpm_unstranded`, unstranded counts, file/sample UUIDs and sample types. Of 1,224 downloaded files, six were excluded for structure/unique-ERBB2/size requirements; the final extraction has 1,105 primary tumours and 113 solid-tissue normals. Every included file size equalled its GDC manifest size. These tumour and normal samples are **unpaired**, not treated as paired replicates. For CN I use `Masked Copy Number Segment` DNAcopy tables (`GDC_Aliquot`, GRCh38 intervals, `Num_Probes`, `Segment_Mean`), resolved by GDC file-associated-entity and expanded sample/aliquot metadata. CN aliquot UUIDs are never forced to equal RNA aliquot UUIDs.
- **Gene definitions:** GENCODE v36 human GTF from EBI release 36 matched `MD5SUMS` (`c03931958d4572148650d62eb6dec41a`); ERBB2 = `chr17:39,687,914–39,730,426` (closed GRCh38 coordinates). This agrees with the RNA TSV's GENCODE v36 header and avoids mistaking hg19 ERBB2 positions for GRCh38 positions.
- **GEO:** GSE158969 raw RSEM expected-count workbook (10 untreated BT-474 controls and 10 Herceptin references, 6 days), GSE121105 BT-474 untreated and treatment transcript count matrix (three per group), and GSE114082 non-normalized patient pre/post signal matrix (17 pairs). GEO metadata were used to identify raw groups, not as proof of mechanism. GSE121105 is used only as a consistency check, not as independent confirmation of treatment response by itself.
- **Coordinates:** PDB 1N8Z X-ray (`2.52 A`, Fab A/B, HER2 C); 8PWH and 8Q6J electron microscopy (`3.17`, `3.30 A`) with trastuzumab A/B and HER2 E. Independent contact calculations explicitly omit the pertuzumab C/D chains.

Primary auditable scripts and logs: `tcga_analysis.py` / `.log`, `tcga_cn_expression_matched.py` and `tcga_full_cn_expression.py` / corresponding logs, `depmap_analysis.py`, `depmap_expression_analysis.py`, `depmap_controls.py` and corresponding logs, `geo_correct_tests.py` / `geo_stat_recheck.py` / their logs, `check_geo.py` / `.log`, `structure_interface.py` / `.log`, and `structure_independent_cryoem.py` / `structure_cryoem.log`. Unit conversions are shown below; the original data contain no docking scores, affinity values or proposed efficacy conclusion.

# Link 1: genomic state and tumour overexpression

## Tumour versus normal RNA (association, not subset definition)

`extract_tcga_partial.py` read the gene-model header, checked actual file length, parsed one unique versioned `ENSG00000141736` row, and retained ERBB2 TPM and unstranded count. `tcga_analysis.py` computes `log2(TPM+1)` and Welch and rank tests. In 1,105 primary tumours versus 113 normals, mean log2(TPM+1) was **7.0554 versus 5.9514** (Welch `p=2.42e-13`); median TPM was **121.69 versus 82.49**, Mann–Whitney `p=9.45e-12`, and AUC for tumour status only **0.6944**.

Using the observed normal distribution to define an operational high-expression cut point is not the same as applying a clinical assay. At the normal 95th percentile (**167.256 TPM**), 356/1,105 tumours (**32.22%**) exceed it, but so do 6/113 normals; at the normal 99th percentile (**242.166 TPM**), 188/1,105 (**17.01%**) exceed it and 2/113 normals do too. This is not highly specific per-sample cancer diagnosis; normal extremes overlap tumours and tumour RNA includes variable tissue composition.

## DNA gain and matched RNA: association, prediction and discordance

For each file, I required the associated aliquot to occur in the resolved GDC aliquot tree and the segment's own `GDC_Aliquot` to match it. One among the initial 652 records had such a mismatch (`redacted-id`, blood normal); it was excluded, not silently relabelled. I then matched CN and RNA by exact case UUID **and** exact sample UUID. Repeated DNA aliquots are never treated as independent patients. Local ERBB2 mean is overlap-base-length weighted where gene intervals cross multiple segments; naive CN `2*2**Segment_Mean` is ancillary and is not purity/ploidy-corrected clinical copy number. Neighbouring GRB7 and MIEN1 intervals and broad 17q summaries serve as co-amplicon/broad-gain checks.

The definitive available-cohort calculation begins with 1,103 primary-tumour DNA tables and produces **1,100 exact tumour-sample joins across 1,091 cases**; two RNA samples have two DNA aliquots. Choosing one aliquot per tumour deterministically by greatest supporting ERBB2-segment genomic span (UUID tie-break), with all alternatives retained, gives **1,098 distinct RNA/CN-matched tumours**. This is nearly, but not exactly, all 1,105 primary tumour RNA samples. Both duplicated alternative pairs vary in ERBB2 log-ratio by <=0.0375; their ranges were retained for audit rather than counted as replicates. All 2,223 candidate segment files had the exact GDC-specified size and MD5, and all resolved to an aliquot in the correct case metadata. Two MIEN1 gene-neighbour intervals with no data are recorded as NA, not imputed as a co-amplicon.

Across the 1,098 tumours, local ERBB2 DNA log-ratio and log2(TPM+1) correlate at **Pearson `r=0.82477`** (`p=1.28e-273`) and **Spearman `rho=0.66278`** (`p=7.50e-140`). CN predicts the de novo normal-95th-percentile expression threshold with **AUC=0.8471**. Thresholds are numerical gain contrasts, not clinical labels: at `Segment_Mean>=1.0`, 113 tumours have median log2(TPM+1) **10.6774** versus **6.7970** in 985 others (Mann–Whitney `p=2.62e-65`). Of these 113, 111 meet the TPM>=167.256 high-expression cut point; of the 985 below the DNA cut point, 124 remain high-expression (Fisher table [[742,243],[2,111]], OR **169.47**, `p=1.18e-57`). With >=2.0 log-ratio, 74/74 exceed the high-expression cut point (Fisher `p=1.39e-39`), compared to 280/1,024 below it. The two explicit counterexamples at >=1 are TCGA-C8-A138 (gain log-ratio 1.0456, TPM 133.30) and TCGA-AO-A0JL (1.6708, TPM 105.30). Low DNA gain is clearly not necessary for RNA overexpression; DNA/inherent expression alone cannot fully predict state. Neighbouring gene DNA is strongly co-amplified (ERBB2 versus GRB7 Spearman **rho=0.9924**, N=1,098). Hence tumour data support an amplification/overexpression association, but the CRISPR and neighbouring-gene knockouts—not concordant DNA alone—are needed for target-specific functional inference.

The inference boundary is explicit: tumour RNA, tumour DNA and lineage association do not establish dependence. They define the molecular subset on which perturbation must be tested.

# Link 2: loss-of-function dependence of the subset

## CRISPR intervention and stratification (causal within the scored models)

The downloaded release README documents jointly inferred Chronos scores, copy-number correction, screen quality correction and essential/nonessential scaling, not raw LFC. I joined ERBB2 effects to absolute gene CN and Oncotree lineage. Negative is greater loss of fitness. For 39 breast models with CN and effect, `CN>=8` gives **n=9 versus 30**, mean effects **-1.4028 versus -0.2444**, medians **-1.6646 versus -0.1695**, Welch `p=0.00656`, Mann–Whitney `p=0.000202`. Using a stringent dependency score `<-0.5`, 7/9 versus 2/30 were affected (Fisher OR **22.75**, `p=0.000611`). At `CN>=4`, medians are **-0.481 versus -0.146**, showing that the strong top group drives much of the effect.

In 35 matched breast models with CN, RNA and effect, ERBB2 RNA (log2[TPM+1]) predicts stronger ERBB2 dependency (Pearson `r=-0.7904`, `p=1.62e-8`; Spearman `rho=-0.5838`, `p=0.000232`). Prediction of effect `<-0.5` gives RNA AUC **0.8974** and absolute-CN AUC **0.8825**; this small matched dataset is not a validated clinical predictive model. A two-predictor linear model (N=35, R2=0.6258) gives RNA `beta=-0.1799`, `p=0.00433` and log2 CN `beta=-0.0257`, `p=0.7715`. These coefficients do not establish that RNA mediates DNA dependence; they are an adjusted association, as the small strata and model-derived outcomes require. The random-label permutation of RNA slope was below resolution at `p<1/20,001`, but real mixed cell models are not necessarily exchangeable beyond an empirical randomization interpretation.

## Controls and counterevidence

The scale has the expected physics: across 1,150 models, 1,244 common essentials have mean effect **-1.076**, median **-0.999**, while 730 nonessential controls have mean **-0.0117**, median **-0.00063**. A generic loss-of-viability shift cannot explain the selective ERBB2-high effect by itself. Breast lineage alone also does not make a subtype: 51 breast versus 1,099 others give medians **-0.226 versus -0.229** (Mann–Whitney `p=0.0987`). Importantly, high CN is not sufficient: HCC1954 has absolute CN **250.26**, RNA **11.899**, but ERBB2 effect only **-0.629**; 21NT has CN **37.69**, effect **-0.195**. These are explicit dependency counterexamples.

Same-ERBB2-stratum nearby-gene knockout tests probe the co-amplicon explanation. In CN>=8 versus <8 models, **GRB7** medians **-0.025/-0.051**, `p=0.960`; **RARA -0.032/-0.040**, `p=0.726`; **IGFBP4 -0.038/-0.037**, `p=0.960`; **NR1D1 -0.196/-0.049**, `p=0.138`. General proliferation-dependent **TOP2A** is essential in both strata (**-2.096/-2.198**, `p=0.629`); this is expected, so neither a blanket loss of fitness nor CN alone is invoked as mechanism. Conversely, **MIEN1** does shift (**-0.636/-0.124**, `p=0.000437`), and MED1 (`p=0.0597`) is not an exonerated locus: co-occurring dependencies remain. A reasonable causal reading is that some ERBB2-high models specifically need ERBB2, not that every amplified neighbour is irrelevant or all amplified tumours are addicted.

**Controlled conclusion:** acute genetic knockout supplies causal evidence of **cell-model fitness dependence in a CN/RNA-high subset**, with limited specificity against generic essentials and several neighbouring loci. It does not prove patient tumour regression, antibody sensitivity, or a universal growth requirement. It is also not a trastuzumab experiment. Guide-count retrieval and independent drug-resistance screens would strengthen but not magically create in vivo causality.

# Link 3: direct trastuzumab–HER2 engagement

`structure_interface.py` computes heavy-atom nearest-neighbour distances directly from the deposited coordinates (no docking), and Shrake–Rupley accessible surface before/after interface formation (1.4 A probe, 300 points/atom). In **1N8Z (X-ray, 2.52 A)**, light A–HER2 C has **105** atom pairs <=4.5 A, 18 <=3.5 A, minimum **2.823 A**; heavy B–C has **116**, 11 <=3.5 A, minimum **2.417 A**. The combined A+B interface buries **703.033 A2** of HER2 surface, with 22 residues above 1 A2; buried surface on A and B is **421.549 A2** and **397.028 A2**. There are 19 unique trastuzumab and 19 unique HER2 contact residues. These extensive mutually buried CDR/receptor surfaces, not just a nearest atom, favour a specific experimentally captured complex over incidental crystal proximity.

As a method-independent experimental check, `structure_independent_cryoem.py` verifies that A/B sequences in **8PWH** and **8Q6J** exactly match the 1N8Z Fab A/B sequences and that E starts with the HER2 extracellular-domain sequence. Both models have extensive E contacts with A/B (8PWH: **50/114** <=4.5-A pairs, minima **3.228/3.024 A**; 8Q6J: **50/140**, minima **3.278/2.655 A**). The large common epitope is explicitly present, while C/D pertuzumab chains are never used in the burial calculation. HER2 burial by trastuzumab A/B is **851.840** and **842.292 A2** respectively (23 and 22 HER2 residues >1 A2). Differences from 1N8Z in absolute area/contact number are expected for different deposits/resolution and are not silently interpreted as affinities. No full-length whole-cell receptor orientation, occupancy in a live tumour or Kd can be derived from this observation.

**Direct-binding strength:** direct measurement plus convergence across X-ray and cryo-EM coordinates, not a docking prediction. It does **not** by itself establish therapeutic mechanism.

# Link 4: trastuzumab antitumour activity and specificity

## In vitro treatment with an untreated control group

For GSE158969, `geo_correct_tests.py` starts from raw expected RSEM counts (rounded), retains features with total counts >=20, computes median-of-ratios scale factors from log counts complete in all samples, tests log2(normalized count+1) with Welch and rank-sum tests, and performs Benjamini–Hochberg correction separately across all **13,226** retained genes. The advantage over the discarded exploratory normalization is that ERBB2 itself cannot normalize its own response away. Ten control versus ten 6-day drug samples yield 7,461 MW-FDR <0.05 genes and 7,754 Welch-FDR <0.05 genes: the response is **broad**, so the named genes below are not HER2-specific pathway proof and no enrichment claim is attached to them.

| Gene | Drug minus control mean log2 scale | MW-FDR | Interpretation |
|---|---:|---:|---|
| MKI67 | -1.5134 | .000892 | reduced proliferation-associated RNA |
| CCNB1 | -0.9399 | .000892 | cell-cycle reduction |
| AURKA | -0.9403 | .000892 | cell-cycle reduction |
| FOXM1 | -1.2722 | .000892 | cell-cycle transcription decrease |
| CDK1 | -0.7066 | .000892 | cell-cycle reduction |
| PCNA | -0.2761 | .003649 | modest reduction |
| CCND1 | -0.3041 | .004522 | modest reduction |
| ERBB2 | +0.1688 | .000892 | not receptor elimination; cannot infer target loss |

GSE121105 (three treated, three untreated) has similar directions (CCNB1 -1.1778; MKI67 -0.8522; CDK1 -0.7830) but every gene's rank-test `p>=0.0636` and no rank-test `p<0.05` at this tiny replicate count. It therefore neither supplies independent significance nor contradicts direction; its role is strictly consistency. Six-day treatment plus proliferation transcription is coherent with antiproliferative activity in these cultured cells, but is not tumour shrinkage.

## Patient pre/post arrays are uncontrolled pharmacodynamics, not efficacy

`check_geo.py` takes the GSE114082 non-normalized signal, log2(x+1), quantile-normalizes the 34 sample columns, averages multiple probes by gene, then uses paired patient changes with gene-wide FDR. Across 17 pairs, ERBB2 mean post–pre is **-1.5727 log2**, 15/17 decrease, `q=0.00328`; AURKA **-1.8921**, 14/17 decrease, `q=0.00348`; CCNB1 **-1.0613**, 15/17 decrease, `q=0.0236`; FOXM1 **-1.6388**, 12/17 decrease, `q=0.0156`. MKI67 and PCNA are not FDR-significant (`q=.437`, `.202`), cautioning against a uniformly clean anti-proliferative response. Three-gene MKI67/CCNB1/AURKA composite change is -1.2107 log2 and `p=.00113` after arithmetic pairing, but this post hoc three-gene composite is not a clinical outcome.

Crucially, the no-quantile-normalization sensitivity analysis gives composite mean **-0.4923**, `p=0.484`, and the direction of several genes changes. With no untreated time-matched patient, biopsy location/composition/time and normalization are inadequately controlled. Gene-wide whole-transcriptome changes cannot be called HER2 signalling-specific. No patient tumour growth or survival measurement was computed or inferred.

# Missing link and exact experiments required

The public datasets here establish, separately, **(i)** RNA/DNA enrichment, **(ii)** selective ERBB2 knockout dependency in cell models, **(iii)** direct Fab–HER2 engagement, and **(iv)** transcriptional perturbation during drug exposure. They do **not** join iii to antitumour activity through controlled HER2 dependence. A binding antibody might affect proliferation because of Fc engagement, altered cell state, exposure/transport or selection; structure alone cannot rank these. Single-agent exposure cannot show that the physical target captured in a crystal mediates the response without epistasis or binding-specific controls.

The decisive missing observations are:
- matched HER2-high/-low and isogenic HER2-high/-low tumour xenograft growth curves with randomization to control IgG and trastuzumab, blinded measurement, and untreated time controls; with response/survival endpoints where in vivo inference is desired;
- equal-Fc, binding-defective trastuzumab (paratope-loss control) alongside a non-binding isotype control, to remove Fc exposure/immune mechanisms;
- ERBB2-null cells in which HER2 binding is lost and trastuzumab response disappears, with rescue and orthogonal readouts; ideally loss/re-expression of the antibody-binding epitope without wholesale transcriptional reprogramming;
- drug concentration–response, timed pharmacodynamics/proliferation and viability with matched controls, and independent corroboration in more than one complete HER2-high model; and
- raw guide-level counts and replicate-level QC for independently reconstructing the gene dependency; these would refine but not replace experimental perturbation evidence.

These experiments would have to be run with raw measurement records and appropriate intervention contrasts. Failure of any of them can disprove the specific causal claim; favourable RNA or viability changes alone cannot. This report therefore calls the **disease association strong**, the **cell-model ERBB2 dependency strong but domain-limited**, **direct drug binding strong and experimentally convergent**, and **binding-specific antitumour causality incomplete**, rather than converting a plausible chain into an unqualified full proof.

## Reproduction and no borrowed conclusions

Every key number is emitted by the script names in the provenance section, with logs and tables retained beneath `analysis/`; raw inputs beneath `data/` include file identifiers and checksum-verification records. Main working tables include matched per-tumour CN/RNA, per-model CRISPR/CN/RNA, gene treatment tests, patient deltas and JSON interface metrics. No literature abstract, DOI, PubMed/Europe PMC article, Open Targets, DrugBank, BindingDB, STRING, pathway conclusion, curated drug activity/mechanism record, or docking verdict is used as evidence for any link. Accessions provide data and technical metadata, not the conclusions here. Failed downloads and discarded normalizations are explicitly disallowed from supporting claims; raw RPPA has not been included due to unverified annotation and is not used as an unseen result.
