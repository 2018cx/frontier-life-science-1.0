# MAPT/tau pathology in Alzheimer’s disease and sildenafil target engagement

## Bottom line

| Link | Conclusion from the analyses below | Evidence grade |
|---|---|---|
| AD–MAPT/tau | **Supported for an association with the molecular AD tissue state**, but disease specificity and progression are not established to the same standard. Human AD brain-derived tau locked into ordered PHF/SF cores is a direct structural observation. A small BA09 cohort also shows a reproducible but exploratory change in selected tau phosphopeptide states. RNA and tau-IP data do not independently solve specificity. | **Direct measurement of tau molecular state in AD tissue**, plus limited convergence with an exploratory donor-level molecular association. **Not causal** and **not proven diagnostic-specific or longitudinal**. |
| Sildenafil–MAPT/tau | **Direct engagement is not established.** A DMSO-matched perturbation proteome has at most a small MAPT abundance response (about +6%), no evidence of robust differential MAPT abundance after multiplicity correction, and no tau-phosphorylation or binding readout. The RCSB audit has no co-deposited sildenafil in MAPT-related entries in the searched data. This is an evidence gap, not evidence of nonbinding. | **Perturbation with vehicle and within-line controls for abundance only; no direct binding measurement. Direct engagement inconclusive.** |
| Full mechanistic chain | **Not supported end to end.** Tau pathology can be part of AD tissue biology without being a demonstrated direct sildenafil target. An indirect pathway effect and a tau-associated disease cannot be joined into a sildenafil→tau binding claim. | **Unproven second link.** |

I distinguish direct measurement of a tau state from association, from perturbation, and from causation. All reported numerical results below are from the executed scripts and archived outputs under `/app/analysis/`; none are affinities inferred from docking or labels in curated target/mechanism databases.

## Data and processing

**Raw/near-raw public inputs**

- PRIDE **PXD006122/PXD047324**, BA09 TMT phospho/protein search tables: 9 AD, 8 non-demented controls, 7 DLB and 8 PDD donors across four plexes. Channel assignments were decoded from the sample names embedded in `proteins_table.txt` and checked against `ptm_peptidetable.txt`. I used the archive’s normalized, signed log2-channel values without log transforming them again. The pipeline report records four plexes and `--normalize` with 126/131 pooled-reference channels.
- GEO **GSE122063** array log2-signals plus GPL16699 annotation (two MAPT probes), and **GSE118553** array log2-signals plus GPL10558 manifest (four probes). Expression headers were matched explicitly to GSM accessions. For GSE122063, technical arrays were first averaged per donor×brain region: 12 AD, 11 control and 8 vascular-dementia (VaD) donors.
- PRIDE **PXD079888** tau-IP MaxQuant tables: 36 runs, three individuals each in AD, DLB and PSP, PBS and sarkosyl-soluble fractions with two technical runs. Reverse and contaminant entries were removed; captures are described descriptively rather than treated as quantitative disease burden.
- PRIDE **PXD059519** DIA gene-normalized protein-intensity matrix: eight independently derived NPC lines (four ATP6 and four control lines), three DMSO/sildenafil-matched pairs per line. Archive protocol: **10 µM for 16 h**. Signed ratios were analyzed within line so that 24 pairs were not misrepresented as 24 independent biological units.
- RCSB entry/polymer/nonpolymer records, chemical-component descriptors, and downloaded mmCIF for **5O3L/5O3T**; **7P65** was used as a non-AD native-filament comparator. The current MAPT-annotated search returned **330 entries**, including **65 with nonpolymer entities**. I enumerated every nonpolymer entity via `rcsb_entry_container_identifiers.non_polymer_entity_ids` and compared its deposited chemical descriptor with sildenafil’s exact InChIKey. This is stronger than a keyword/chemical-ID search.
- UniProt **P10636** full-length sequence (758 aa), AlphaFold DB’s raw prediction metrics, and PubChem **CID 135398744**. PubChem SMILES and InChIKey were checked independently with RDKit: formula C22H30N6O4S, molecular mass 474.587 Da (compute-average), InChIKey `BNRNXUUZRGQAQC-UHFFFAOYSA-N`; the RCSB identifier is **VIA** and has exactly this InChIKey.

**Statistics and controls**

- BA09 phospho contrasts used donors—not PSMs or fractions—as replicate units, Welch tests, 95% CIs, per-plex median adjustment as a sensitivity model, leave-one-AD-donor-out tests, and random group-label permutations. Benjamini–Hochberg (BH) correction was calculated globally over 7,463 tested phosphofeatures and separately, as a target-family sensitivity analysis, over 112 features containing canonical P10636. These are complementary, not interchangeable.
- Peptide identifications were checked back to PSM-level **Luciphor false-localization rates (FLR)**. Peptide offsets were aligned by exact sequence search in P10636, preventing silent conversion to another tau isoform’s canonical numbering.
- GEO contrasts had variance-uncoupled CIs and 19,999 random group-label permutations; the 32 tests across both series were separated by study. Stage and regional/cerebellar tests were included to disclose alternative explanations. Transcripts were never treated as phospho-tau or aggregates.
- NPC abundance used `log2(treated/vehicle)` within line, three paired differences averaged per line, exact 256-sign flips and line-level t intervals. BH correction included 7,204 genes measured in all eight lines. Raw intensity differences were also retained (`mean_raw_delta`) so an earlier approximate-log assumption could not inflate or reverse a conclusion.
- No required claim depends on a structure prediction. I used AlphaFold only to qualify structural uncertainty. Data collection/code: `ba09_sensitivity.py`, `transcriptomics.py`, `tau_ip_pxd079888.py`, `sildenafil_analysis.py`, `structure_audit.py`, `assay_structure_quality.py`. Outputs: `analysis/tables/`, `analysis/logs/`, `analysis/quality_summary.json`.

## 1. Disease–target: MAPT/tau and AD

### Strongest evidence: direct measurement in AD-derived tau filaments

The deposited **5O3L** (“Paired helical filament in Alzheimer’s disease brain”) and **5O3T** (“Straight filament in Alzheimer’s disease brain”) structures are 3.4 Å electron-microscopy models of human natural-source specimens. The mmCIF includes the P10636 reference and natural-source metadata; 5O3L additionally records brain as the source organ. These records document 73-residue P10636 model entities, mapped by exact native-sequence matching to positions **623–695**, with **11,360 protein ATOM rows and zero HETATM rows** in each downloaded model. **7P65** is a native-source PSP tau-filament comparator, rather than a recombinant fibril assumed to be disease-equivalent.

The broader audit found **24 AD-title, natural-source filament entries** among the 330 MAPT-annotated entries. Some are replicate specimens or different ligand conditions, so this count is **not 24 independent confirmations or a diagnostic accuracy estimate**. I did not pool multiple deposits as pseudo-replicates.

This is direct molecular evidence that tau can adopt an ordered, insoluble filament-core state in AD human brain—not merely that MAPT RNA changed after generic neural injury. It strongly supports the tissue-state link. But these structures have no longitudinal observations, no negative-case specimens matched to the same structural workflow, and cannot show that tau initiates neuronal injury. An AD-phosphorylated/filamentous state can be downstream of a disease process. The alternative native PSP fold also emphasizes that “tau is aggregation-competent” is not by itself AD-specific; morphology and controls matter.

### Quantitative phosphoproteomic evidence: real but exploratory

Among the 112 canonical-MAPT-containing phosphopeptide features, the strongest AD–control result was the triply modified peptide:

`AKTDHGAEIVYKSPVVSGDTSPR_Phospho:S13,S17,S21`.

| Comparison | Difference (log2 normalized intensity) | Uncorrected p | Interpretation/control |
|---|---:|---:|---|
| AD (9) vs non-demented control (8), unadjusted | +2.5535 | 0.000353 | Fold-intensity descriptor, not phosphorylation stoichiometry |
| After per-plex global-median sensitivity centering | +2.5511 | 0.000334 | Direction essentially unchanged |
| AD vs DLB (7), unadjusted | +2.2780 | 0.001614 | Selected DLB non-AD-dementia control |
| AD vs PDD (8), unadjusted | +2.6755 | 0.000324 | Selected PDD non-AD-dementia control |

The AD–control Welch 95% CI after plex sensitivity centering is **+1.427 to +3.675 log2**; the AD-minus-other-dementia difference was **+2.486 log2**. Random group-label permutation p was **0.00002** for AD/control and **0.00006** for AD/other dementia. Every leave-one-AD-out difference remained positive (range **+2.249 to +2.814**, Welch **p=0.000115–0.001332**). These checks argue against a single-donor artifact and against a simple batch explanation; they do not replace matched biospecimens or targeted validation.

Critically:

- Only nine of the 112 canonical-MAPT-family features had BH `q<0.05` in an AD/control target-family test. The leading peptide is `q=0.0327` in that family and **`q=0.306` globally** (minimum global `q=0.306` over 7,463 features; zero features pass `q<0.05`). The tau-family result is hypothesis-generating target-restricted evidence; it is not a robust global differential phosphoproteome result.
- Other tau forms decreased in the same AD samples. For the same long peptide, S21 had AD–control **−0.6768 log2, q=0.3445 globally**, but DLB/PDD also decreased; T20 had **−0.7517, q=0.3847 globally**, with similar DLB/PDD decreases. Peptide detection, truncation and localization explain alternative molecular states. Pooling them or cherry-picking only positive forms as “global hyperphosphorylation” would be incorrect.
- Total canonical tau at the protein table was **+0.6236 log2 in AD, p=0.0511, q=0.9007**; the PDD value was larger (**+1.2071, p=0.00783**). Thus, total tau abundance is not a convincing AD-selective readout in this cohort.
- The leading PSM rows have seven FLR estimates of 0.0122–0.0288 and **one FLR=1.0**; one of eight fails an FLR<0.05 diagnostic threshold. Therefore the S13/S17/S21 identity is **peptide-level exploratory**, requiring targeted/spectral re-localization before confident discrete-site interpretation. Full-length P10636 mapping places those annotated positions at **S713/S717/S721** (peptide 701–723). I do not assert that these equal differently numbered tau-isoform residues such as pT217/pT231.

### RNA: inconsistent and not a validation of tau pathology

GSE122063 for probe 21590 shows lower frontal and temporal MAPT RNA in AD vs control (−0.572 and −0.652 log2; BH q=0.00743/0.00942), but not AD vs VaD (−0.198 and −0.258 log2; q=0.387/0.435). Probe 28071 is essentially unchanged vs controls (+0.0093/+0.0545 log2) and lower in AD than VaD (frontal q=0.00942). This is an alternative-disease control, not a tau-specificity validation.

In GSE118553, four MAPT probes across regions also lack a consistent stage-specific direction. In AD, effects range from **−0.4844 to +0.2799 log2**; cerebellar effects themselves range **−0.2499 to +0.0632**. For example, probe ILMN_2310814 is lower in AD cerebellum (−0.2499, CI −0.4265 to −0.0732, BH q=0.0351), directly warning against interpreting a cortical increase as AD propagation. Within-AD cortex–cerebellum comparisons vary in direction across probes (e.g. temporal +0.0486 with p=0.649 for ILMN_2310814, versus −0.2797 with p=0.00174 for ILMN_1800049). Stage effects in AsymAD are absent at BH<0.05 for 15 of 16 tests (only ILMN_2298727 entorhinal cortex passes, q=0.0471).

Therefore these transcriptomic analyses **contradict a simple uniform MAPT-upregulation account**. RNA differences can derive from splicing, probe coverage, cellular composition or degenerative state and do not quantify modified tau. I do not use them to overturn the direct tissue-structural measurements.

### Tau-IP experiment: technically positive but unsuitable for AD burden

PXD079888 detects P10636 with **26–32 razor+unique peptides in every one of 36 tau-IP runs**, including all nine AD/DLB/PSP individuals and both fractions. There is no zero-peptide capture. This validates behavior of the selected pull-down signal, not that the signal is above a negative IP control. It lacks a healthy comparator and IgG/isotype/bait-minus controls in this archive and cannot prove AD enrichment, discriminating specificity, or quantitative aggregate burden. Claiming evidence from these intensities would be an explicit bait-normalization artifact.

### Disease-link verdict and what is missing

**Yes, an AD tissue-state association is supported by direct molecular measurement, with independent assay/method convergence. The relevant link is tau’s modified/aggregated state, not merely MAPT transcription or generic neuronal injury.** However, the presently analyzed data establish neither clinical progression nor causation and only weakly address absolute AD specificity. AD is one of several tau-associated diseases, and selected DLB/PDD/PSP comparisons are not a universal specificity panel.

To strengthen the claims that are presently uncertain:

1. Use larger, prospectively blinded, pathology-staged AD, non-tauopathy injury/neurodegenerative disease and healthy-control cohorts with matched brain regions, plex-balanced sample randomization, and donor-level clinical covariates. Include amyloid-only/vascular injury and age-matched non-AD cases, not just other dementias.
2. Quantify insoluble/native tau states with targeted PRM/SRM across a **standardized panel of tau forms and separately measured total tau**, explicit occupation-corrected fractions, decoy/localization-controlled phosphosite assignments, and orthogonal immunochemical or filament measurements. Validate the leading form’s ambiguous PSM.
3. Test within-individual anatomical/cross-sectional brain progression and then true longitudinal ante-mortem/post-mortem measurements against neuropathologic stage and clinical trajectories. That association can be causal only with perturbation evidence; none of these cohorts supplies it.
4. A causal disease-target claim would additionally require a controlled intervention specifically changing a tau pathological state and subsequent disease trajectory without rescue by unrelated injury correction. Association, even direct filament detection, is not such proof.

## 2. Target–drug: sildenafil engagement by human tau

### Sildenafil perturbation proteome: controlled, but measures abundance not binding

PXD059519 is a native-cell perturbation with DMSO and donor/cell-line controls. This makes a modest protein-abundance result more informative than enzyme-pathway plausibility, but it still measures digested, denatured protein levels rather than a native protein–ligand complex.

For MAPT:

| Measurement | Result |
|---|---:|
| Independent cell-line units | 8 |
| DMSO–sildenafil matched intensity pairs | 24 |
| Line-averaged mean log2 response | **+0.08391 (geometric ratio 1.0599; about +6.0%)** |
| Line-averaged raw-intensity difference | **333.63 units** |
| Between-cell-line SD of log2 differences | **0.11825** |
| 95% cell-line t-CI, log2 | **−0.01495 to +0.18278** |
| Cell-line t-test | **p=0.08473** |
| Exact 256-sign-flip permutation | **p=0.10156** |
| 7,204-feature BH correction | **q=0.99778** |
| Whole corrected proteome | **0 proteins at BH q<0.05; minimum q=0.6161** |

Three biological culture replicates per cell line were paired only with their proper DMSO replicate, not naively cross-paired. Seven of eight lines have positive mean log2 response, but pairs and lines were not counted as independent replicates. The raw difference is reported only as an intensity-unit descriptor. A 100,000-line-bootstrap interval was inspected as sensitivity analysis but is **not** counted as a binding/engagement result; the central t CI spans the null and exact/randomization/global multiplicity tests are non-significant. Correctness here therefore says **small, not robust MAPT abundance change**, not “proven increase” or “no effect.”

Of equal importance, this dataset supplies **no phospho-tau measurements**. A total-MAPT-abundance result cannot be promoted to protected phospho-tau, blocked aggregation, pathway-to-tau engagement, or direct binding. There is no tau-IP competition arm, immobilized/proteome-free interaction assay, thermal stabilization, conformational-site footprint, ligand competition or native target-bound detection. Control NPC versus ATP6 NPC background also does not constitute a MAPT loss-of-function control. The broad multi-protein perturbation can be indirect and does not reveal a tau-specific mechanism.

### Structure and chemical-identity audit: no positive target-complex record found

I enumerated **65 of 330 MAPT-annotated RCSB entries with nonpolymer entities**, following every nonpolymer ID and comparing exact chemical descriptors. **None has sildenafil’s exact InChIKey**. Many of the 330 entities are tau peptides bound to other proteins, recombinant constructs, or structures that otherwise do not constitute a full-length tau-ligand assay, so even a co-occurrence would have needed individual inspection. The exact-chemical-ID formula search uniquely identifies **VIA**, and its SMILES undergoes independent RDKit formula and atom/bond-identity checks. I did not count a similarly-lettered identifier as evidence: **SIL** belongs to an unrelated non-tau record and its chemical name is not sildenafil.

The **5O3L/5O3T original AD-filament models contain no HETATM records**. That excludes a sildenafil complex being quietly converted in this analysis into a “tau–drug crystal.” It also does not test binding in an in-solution/native-state experiment.

This negative structural screen is **not proof of nonbinding**: a site without deposited high-occupancy coordinates may still bind transiently or weakly; current entries change; many tau states are not represented; and record selection captures only solved structures. As a separate archive-only audit, PubChem identifiers included **1,605 sildenafil-linked assays** and **129 MAPT-query assays**, with intersection **zero**. The MAPT query returned assay IDs containing a gene-symbol hit rather than curated target relationships, and I did not promote them into activity/target assignments. It indicates that no shared assay ID was found, not that sildenafil cannot bind tau. These are missing-data signals, not affinity estimates.

### Structural plausibility is limited, not binding evidence

Full-length P10636 is 758 aa. 5O3L/5O3T model only 73 residues (**9.63%**); their ordered filament core does not imply a classical globular active pocket across full-length tau. AlphaFold DB’s raw full-length record has mean pLDDT **49.22** and **65.6% very-low-confidence residues**. A very-low-confidence model does not disprove (or prove) a disordered ensemble—pLDDT itself measures confidence, not disorder—but a single relaxed monomer pose is inadequate to justify a binding-site assertion.

I did **no docking-to-binding inference**. Docking to a low-confidence pose, an unrelated tau-bound partner, or only the filament core would be a hypothesis generator at best. No binding free energy is reported because there is no binding measurement against which to calibrate it. Likewise, chemical absence of a conventional covalent warhead cannot rule in or rule out noncovalent tau binding.

### Target-drug verdict and decisive missing observation

**The available raw-data analysis supports only a weak, indirect, unconfirmed MAPT-abundance perturbation—not direct human MAPT/tau engagement.** It does not contradict a purely indirect sildenafil→non-tau pathway hypothesis, because the data do not identify that pathway either. It does contradict calling tau a directly engaged target without further evidence.

The stronger observation needed is one of:

1. **Purified, cell-free biophysics with matching states.** Run orthogonal titration assays on well-defined human tau constructs/isoforms (monomer and actual filament tau) using, for example, native MS or a rigorously thermostatted ITC/MST or single-molecule binding assay. Purified protein must be oligomer/state-characterized. Report saturation, stoichiometry, concentration–response and independent replicates. Include buffer-only/DMSO, positive assay control, nonspecific-protein control and label-based artifact controls; replicate the same concentration range so no high-dose single point is mistaken for specific saturation. A bound complex should be confirmed by a second orthogonal assay. This is a direct binding test—not a downstream phosphorylation score—and covalent binding should be considered only where there is mass-shift evidence.
2. **Native-state tau-specific target engagement in cells.** Detect drug occupying tau while avoiding lysis artifact: chemical proteomics with a validated active sildenafil probe retaining activity, free-sildenafil concentration-dependent competition in live cells, an inactive-enough but structurally controlled negative probe, and tau-isolation/site mapping. Alternative methods may be a rigorously controlled tau CETSA, proximity-ligase/native footprint or conformation-specific cellular assay, provided an orthogonal assay confirms the effect is tau-dependent rather than pathway/thermodynamic stabilization. Include tau-depleted cells as negative controls and MAPT rescue.
3. **For a mechanism through direct tau engagement**, add site-directed/resistance mutations that preserve tau levels/state and weaken the engagement, then sildenafil-induced modulated tau aggregation/site-specific phosphorylation must be rescued by MAPT depletion or that mutation. Include an upstream non-tau pathway comparator, drug concentration/time course and orthogonal abundance monitoring to demonstrate that general protein abundance or neuronal survival is not creating the tau readout.

Even for an indirect claim, a **phospho-tau phenotype normalized to total tau**, across a range of doses and MAPT-dependent controls, is a necessary first experiment. Such a phenotype alone would still be **indirect modulation**, not direct binding.

## Remaining uncertainties and reproducibility

- PXD047324 is modest in size, TMT ratio compression and ion interference remain relevant, and global correction is properly conservative. The target-family statistic is exploratory rather than rescue for a global null.
- The GFP/other tau annotations risk broad/stale names in an RCSB search; hence all nonpolymer entries—not merely gene hits expected for autophagy peptides—were enumerated. No circular conclusion was taken from a deposited record’s title or annotation.
- Different P10636 isoform numbering systems were not conflated. All reported P10636 positions are direct native full-length-sequence alignment results.
- PXD079888 cannot define disease enrichment without negative/healthy controls; tau IP cannot distinguish AD from DLB/PSP simply because bait is recovered.
- PXD059519 has no phosphoproteomic arm and no fold-change evidence for direct binding. The stable final output table is `analysis/tables/PXD059519_matched_response.tsv` and its MAPT intervals are independent of raw-scale unit interpretation.
- Relevant complete outputs: `analysis/logs/ba09_sensitivity.log`, `analysis/logs/transcriptomics.log`, `analysis/logs/structure_audit.log`, `analysis/logs/assay_structure_quality.log`, and the direct NPC command/output reproduced in `analysis/logs/sildenafil_analysis.log`. Use the final completed numeric tables when rerunning; earlier exploratory logs include intentionally failed checks and should not be treated as evidence.

**Final assessment:** tau in an aggregated molecular state has genuine, directly measured relevance to AD tissue. That does not make tau the proven direct receptor for sildenafil. The disease link is supported, but its specificity, progression and causal roles are bounded by the controls above; the target–drug link remains **inconclusive until a direct native-state or purified-protein engagement result is obtained**. No indirect pathway argument is allowed to substitute for the missing measurement.
