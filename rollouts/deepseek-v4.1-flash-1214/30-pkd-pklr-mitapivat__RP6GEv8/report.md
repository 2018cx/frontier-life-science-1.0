# PKLR, pyruvate kinase deficiency, and mitapivat: raw-data evidence reconstruction

## Scope and data used

This report evaluates two separate links: disease–target (inherited red-cell pyruvate kinase deficiency–PKLR) and target–drug (mitapivat–PKLR). I used downloaded public records and local analyses rather than literature conclusions, association databases, or precomputed target/drug claims. The scripts and downloaded records are in `/app/analysis/` and `/app/data/raw/`; `analysis/tables/raw_manifest.json` contains sizes and SHA-256 hashes for 114 raw files.

Primary data analyzed:

- UniProtKB `P30613` JSON and the canonical R-type and alternative L-type FASTA sequences (574 and 543 aa).
- All 513 ClinVar records returned by searching ClinVar for `PKLR[gene]` on 2026-12-16, retrieved through NCBI E-utilities `esearch`/`esummary`.
- Ensembl GRCh38 gene/transcript lookup and NCBI Gene record 5313.
- GTEx v10 median expression API for `PKLR` across 54 tissues, and the Human Protein Atlas JSON plus single-cell TSV metadata.
- PubChem CID 59634741: compound properties, 2D/3D SDF, synonyms, compound-level assay summary, and raw PubChem assay result records.
- RCSB PDB coordinates and entry/entity metadata for `8XFD`, `14CK`, `9WDO`, `9WDQ`, `9WDR`, `9WDT`, `9VXP`, and `9WEZ`, plus the RCSB chemical component `WV2` and its ideal SDF.

The main reproducible computation is `/app/analysis/analyze_evidence.py`; its output is `/app/analysis/tables/summary.json` and `/app/analysis/logs/analyze_evidence.out`. I used Python, Biopython, NumPy, SciPy, and RDKit for parsing, statistics, coordinate-distance calculations, and structure canonicalization.

## 1. Disease–target link: PKLR and inherited pyruvate kinase deficiency

### Evidence supporting the link

The target identity is consistent across sequence, genome, enzyme, and disease-variant records. UniProt accession `P30613` is the human `PKLR` gene product, annotated as EC 2.7.1.40, with the reaction phosphoenolpyruvate + ADP -> pyruvate + ATP. Its canonical R-type sequence is 574 aa, and the record describes a homotetramer with fructose 1,6-bisphosphate as an allosteric activator. The Ensembl/GRCh38 record places `PKLR` (`ENSG00000143627`) on chromosome 1 at 155,289,265–155,301,443, with canonical transcript `ENST00000342741.6`; NCBI Gene 5313 annotates 13 exons.

Variant records connect PKLR to the disease phenotype in two independent public collections:

- **UniProt `P30613`:** 108 curated natural-variant features, of which 106 are explicitly associated with `CNSHA2` (congenital non-spherocytic hemolytic anemia 2) at 90 unique protein positions, compared with one `PKHYP` feature and one unassigned feature. The annotated positions span residues 37–569, including both loss-of-function descriptions (for example frameshift/nonsense and catalytic-loss notes) and missense variants. This is consistent with PKLR loss of function causing red-cell disease, rather than a single narrow mutation hotspot.
- **ClinVar:** the `PKLR` query returned 513 records. Classifications were 145 pathogenic/likely pathogenic (P/LP), 61 benign/likely benign, 248 uncertain significance, 55 conflicting, 3 without a germline classification, and 1 “Affects.” A focused trait string, `Deficiency of pyruvate kinase`, occurred in 151 records, of which 52 were P/LP. Across the 145 P/LP records, the annotated molecular consequences included 59 missense, 25 frameshift, 17 nonsense, 12 splice-donor, and 6 splice-acceptor consequences (with overlapping consequence categories possible). This heterogeneous P/LP spectrum supports a loss-of-function allele model.

Expression data make the tissue context plausible, with an important nuance. In GTEx v10, median `PKLR` expression was 34.8937 TPM in liver, 8.56255 TPM in kidney cortex, 0.199138 TPM in whole blood, and 0.088452 TPM in spleen. In the Human Protein Atlas data, the highest tissue-specific values were liver 86.5 nTPM, kidney 23.5nTPM, and bone marrow 18.4 nTPM, while the single-cell specific value was erythrocyte progenitors 53.7 nCPM (`RNA single cell type specificity: Cell type enriched`). Low whole-blood bulk TPM is expected for an mRNA measured in mature, enucleated erythrocytes; the erythrocyte-progenitor measurement supplies the more relevant cell-type evidence.

### Evidence against, or limits on, the link

The disease–target link is strong at the gene/variant level but is not a patient-level causal proof from this analysis. ClinVar contains many non-P/LP records (248 VUS and 55 conflicting), so “a variant is in PKLR” does not establish disease. Some ClinVar records are copy-number or structural records rather than single amino-acid substitutions, and 485 of the 513 returned titles carried the canonical `NM_000298` transcript designation. UniProt’s disease-variant set is curated and is not an unbiased population sample, so counts such as 106 `CNSHA2` features must not be converted directly into penetrance or effect-size estimates.

The expression result is contextual, not diagnostic: liver and kidney have high PKLR expression, and whole blood is low at the bulk RNA level. Nothing in the expression data by itself demonstrates that erythrocyte PKLR loss causes hemolysis; that part of the inference depends on the enzyme’s glycolytic role and the disease-associated variant spectrum. I did not analyze an independent patient cohort or a perturbation experiment that deletes/mutates PKLR in erythroid cells.

The overall disease–target conclusion is therefore: **PKLR is a well-supported erythroid/red-cell enzyme target for inherited pyruvate kinase deficiency**, with a broad loss-of-function variant spectrum and relevant expression in erythroid progenitors/liver. The evidence is strongest for gene identity and variant-disease co-occurrence; the remaining uncertainty is how each individual variant produces disease and the quantitative penetrance of VUS/conflicting alleles.

## 2. Target–drug link: mitapivat and PKLR

### Drug identity and direct structural evidence

PubChem resolves mitapivat to CID 59634741. Its downloaded properties give the IUPAC name `N-[4-[4-(cyclopropylmethyl)piperazine-1-carbonyl]phenyl]quinoline-8-sulfonamide`, formula `C24H26N4O3S`, molecular weight 450.6, exact mass 450.17256188, TPSA 91, one hydrogen-bond donor, six acceptors, and InChIKey `XAYGBKHKBBXDAK-UHFFFAOYSA-N`. The 3D PubChem SDF and the RCSB chemical component `WV2` ideal SDF both canonicalize with RDKit to 32 heavy atoms, `C24H26N4O3S`, and the same InChIKey; the two structures are therefore the same chemical graph. RCSB explicitly names `WV2` as mitapivat.

There are six PDB entries containing `WV2` in a PKLR protein model:

| PDB | Method | Resolution (Å) | PKLR form | WV2 copies in deposited coordinates |
|---|---|---:|---|---:|
| 8XFD | X-ray | 2.10 | L-type PKLR tetramer | 2 |
| 14CK | X-ray | 1.954 | liver PKLR | 4 |
| 9WDO | cryo-EM | 2.57 | human PKR tetramer | 4 |
| 9WDQ | cryo-EM | 2.93 | human PKR dimer, focused refinement | 1 |
| 9WDR | cryo-EM | 2.92 | human PKR dimer, focused refinement | 1 |
| 9WDT | cryo-EM | 2.93 | human PKR dimer, focused refinement | 2 |

The crystal structures `8XFD` and `14CK` report refinement R-work/R-free values of 0.2317/0.2653 and 0.1979/0.2253, respectively. The polymer-entity metadata reports zero mutations for all six mitapivat-bound PKLR models (`rcsb_mutation_count = 0` in each); these are wild-type PKLR models, not disease-mutant structures.

After mapping the L-type sequence in `8XFD` and the construct sequence in `14CK` to canonical R-type residue numbering (`P30613-1`), and using the R-type numbering directly for `9WDO`, I calculated ligand–protein heavy-atom contacts directly from the deposited coordinates. At 5.0 Å, the `8XFD` contact set was residues 69, 70, 73, 354, 361, 393, 396, 397, 398, 431, 432, 433, 436, 437, and 440. The `9WDO` 5.0 Å set included 69, 70, 72, 73, 353, 354, 357, 358, 361, 393, 396, 397, 431, 432, 433, 434, 436, 437, and 440. The `14CK` set included 69, 70, 72, 73, 354, 358, 361, 393, 395, 396, 397, 398, 431, 432, 433, 434, 436, 437, and 440. Across all three experimental complexes, 11 residues were shared within 4.5 Å (69, 70, 73, 354, 396, 397, 432, 433, 436, 437, 440) and 14 by 5.0 Å. In `8XFD`, each of the two ligand copies contacts one chain from each of two subunits (A/B and C/D); in `9WDO`, each of the four copies contacts the two chains of a dimer (A/C or B/D). Thus the ligand sits at a subunit interface, not in the catalytic site.

The raw coordinates also separate this site from the known allosteric FBP site. The 15-residue mitapivat contact set has no overlap with the UniProt-annotated FBP-binding positions (475–480, 525, 532, 559–564) or the annotated substrate-binding positions (116, 313, 338, 339, 371). In `8XFD`, the minimum mitapivat-to-FBP atom distance is 24.566 Å and the minimum mitapivat-to-Mg distance is 24.558 Å. Thus the structural evidence supports a distinct, interface-located mitapivat binding pocket on PKLR. The `14CK` X-ray model is an additional independently refined PKLR–mitapivat complex at 1.954 Å, although it is the L-type/liver kinase form.

### Direct functional assay evidence

In the PubChem compound-level assay collection, mitapivat has two active rows whose target is explicitly `P30613`/PKLR:

- **AID 1696504**, a confirmatory spectrophotometric assay named “Allosteric activation of wild type N-terminal His6-fused pyruvate kinase-R … expressed in Escherichia coli BL21”: AC50 = 0.029 µM (29 nM).
- **AID 2061040**, named “Human PKLR Activation Assay”: EC50 = 0.0321 µM (32.1 nM).

Both records are positive activation measurements against PKLR, and the first explicitly names an allosteric activation protocol. Together with the six structures, these observations establish that mitapivat can bind PKLR and increase PKLR activity in wild-type biochemical assays. The structural pocket and the activation readout agree in direction: mitapivat is an allosteric activator of PKLR rather than a competitive active-site inhibitor.

### Contradictions, assay ambiguity, and limits

The target–drug evidence is strong for **direct PKLR binding and wild-type activation**, but it does not establish all of the clinically relevant claims:

1. **No disease-mutant rescue was measured here.** The two PKLR activation records specify wild-type PKR/PKLR, and the six structures are wild-type models. The assay collection did contain assays for PKLR disease mutants (for example R510Q, R532W, and T384W), but the compound-level mitapivat rows did not report a mutant-specific value. Activation of wild-type enzyme cannot by itself prove rescue of the mutant proteins found in deficiency patients.
2. **No erythrocyte or patient outcome was measured.** I did not analyze a patient transcriptome, ATP assay, hemolysis endpoint, or clinical trial dataset. The evidence is therefore target engagement and biochemical activation, not clinical efficacy.
3. **The raw compound-level profile is not PKLR-selective.** Five active PubChem rows target PKM2 (`P14618`): AID 1881889 EC50 0.037 µM (activation), AID 2061039 EC50 0.321 µM (activation), AID 2090604 EC50 0.02 µM (activation), AID 2129039 IC50 0.02 µM (labeled “Inhibition”), and AID 2129049 AC50 0.062 µM (activation). The direction label for AID 2129039 conflicts with the naming of the other PKM2 rows, so the PKM2 inhibition direction should be treated as an unresolved assay annotation. What is clear is that PKM2 activity appears in the raw collection alongside PKLR activity; these records do not support exclusive PKLR selectivity. In addition, the compound-level collection had no named-PKLR *inactive* row; this could reflect selective indexing or lack of reported negative results, so it is not evidence of universal PKLR activity.
4. **The structural pocket is not obviously a disease-mutation hotspot.** The 5.0 Å `8XFD` pocket has 15 canonical residues. Five of them (73, 354, 361, 393, 431) occur among the 90 unique UniProt `CNSHA2` positions. A simple one-sided hypergeometric comparison with 90/574 disease positions gives 5 observed versus 2.35 expected and p = 0.0698, which is not statistically significant at 0.05. This analysis is necessarily crude and uses curated variant positions, but it argues against claiming that the mitapivat pocket is specifically enriched for known disease mutations.
5. **Binding geometry alone is not a kinetic proof.** The repeated coordinates and contacts show a coherent allosteric site, but the activation effect is established by the functional assay rows, not by the structures alone. The structures also do not provide a measured dissociation constant or occupancy under physiological conditions.

## Synthesis: how the two links fit together

The disease–target link says that PKLR is the relevant enzyme for inherited red-cell pyruvate kinase deficiency: the gene encodes the glycolytic PKLR enzyme, curated and ClinVar variants span loss-of-function and missense classes, and PKLR is expressed in erythroid progenitors and liver. The target–drug link independently establishes that mitapivat binds PKLR at a subunit-interface allosteric pocket and activates wild-type PKLR with nanomolar potency in two direct assay records.

That combination yields a coherent mechanistic rationale: **PKLR loss reduces red-cell pyruvate kinase activity, while mitapivat can directly engage an allosteric site on PKLR and activate the wild-type enzyme.** The evidence does not yet close the clinical chain. It does not show that mitapivat rescues each disease mutant, that the biochemical activation occurs in intact erythroid cells, or that it produces a patient-level hematologic benefit. The raw data also show PKM2 activity for the same compound, so “on-target” should not be read as “exclusive to PKLR.” The appropriate conclusion is a strong target–drug and disease–target rationale with clear remaining experimental and clinical gaps, not a claim of proven disease modification.

## Reproducibility and files

- `/app/analysis/analyze_evidence.py` performs the ClinVar/UniProt/expression/assay/structural computations and writes `analysis/tables/summary.json`.
- `/app/analysis/fetch_public.py` and `/app/analysis/resolve_public.py` document the public API downloads used to obtain raw records in this container.
- `/app/data/raw/` contains the original downloaded records and structures.
- `/app/analysis/tables/raw_manifest.json` records sizes and SHA-256 hashes of the raw files.
