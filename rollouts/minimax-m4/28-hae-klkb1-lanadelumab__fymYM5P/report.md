# Plasma kallikrein (KLKB1) in hereditary angioedema and lanadelumab engagement

## Executive assessment

| Link | Conclusion | Strongest evidence level | Main limitation |
|---|---|---|---|
| **Disease → KLKB1** | KLKB1 is strongly supported as a bradykinin-generating node in the HAE pathway, but the public data do **not** establish KLKB1 itself as a human HAE gene or show that it is uniquely required. | Independent convergence: causal HAE genetics at `SERPING1`, curated cleavage records for KLKB1 on KNG1, and an experimental KLKB1–KNG1 structure. | No KLKB1 variant in the downloaded ClinVar release is linked to angioedema; C1-INH→KLKB1 inhibition was not recovered as raw kinetics; plasmin has the same two KNG1 cleavage records; factor XI also binds KNG1. |
| **Lanadelumab → KLKB1** | Lanadelumab directly engages the active KLKB1 protease domain. The structure strongly supports steric blockade of the catalytic cleft. | **Direct measurement** by X-ray crystallography in two crystal forms, including two noncrystallographic complexes in one form. | The structures contain a Fab and an engineered KLKB1 protease fragment, not full IgG/full-length native protein; no independently analyzed binding affinity or enzyme-inhibition measurement was found. |
| **Lanadelumab mechanism** | CDR-H3 occupies the active-site region and overlaps the binding volume of three substrate-mimetic peptide inhibitors. | Strong structural inference with internal peptide-inhibitor controls. | This is not a functional enzymatic assay. Catalytic Ser578 is near the antibody but is not a consensus contact. |
| **Lanadelumab selectivity** | Selectivity is **not established by the analyses here**. The epitope is substantially conserved and a transferred pose remains compatible with factor XIa. | Prediction only, with explicit negative controls. | A matched purified-protease concentration-response panel is the missing observation. |

The overall disease-target link is therefore **strong for pathway membership and biochemical plausibility, moderate for causal necessity, and weak for direct human-genetic causality or strict specificity**. The target-drug link is **strong for direct engagement and moderate-to-strong for the structural mechanism, but unresolved for measured selectivity**.

## Data and processing

All code and derived tables are under `/app/analysis/`. The most useful outputs are in `/app/analysis/tables/`; URLs, byte counts, and MD5 checksums for downloaded files are in `tables/data_manifest.tsv`.

### Human genetics

1. **ClinVar.** I downloaded the GRCh38 VCF dated 2026-12-08 (`clinvar_20261208.vcf.gz`, MD5 `9ffe0ba7ba1cfcd6081e6c8afebdc994`), filtered records annotated to `KLKB1`, `SERPING1`, `F12`, `PLG`, `KNG1`, `ANGPT1`, `MYOF`, or `HS3ST6`, and parsed disease, aggregate classification, review status, molecular consequence, and HGVS fields. Scripts: `filter_clinvar.py`, `summarize_clinvar.py`. ClinVar classifications are curated evidence, not de novo causal estimates.
2. **gnomAD.** I queried the public GraphQL API for v4 variants in `KLKB1` and `SERPING1` and for gene constraint. A high-confidence pLoF was defined by gnomAD's `lof == "HC"` field; the pass-filter summary retained a variant when exome or genome data were present with no filters. Constraint fields are the gnomAD constraint values exposed by the API and should not be confused with the v4 allele counts. Script: `gnomad_summary.py`.
3. **FinnGen.** I downloaded FinnGen R11 `I9_ANGIO` summary statistics and its tabix index. I queried the five pathway genes with `pysam`, calculated the minimum variant p-value and a conservative within-gene Bonferroni value, and estimated the case fraction from `af_alt`, `af_alt_cases`, and `af_alt_controls`. Script: `finngen_angio.py`. `I9_ANGIO` is an angioedema endpoint, not an HAE-specific endpoint, so it is auxiliary evidence only.
4. **Raw archive search.** NCBI SRA returned one public HAE targeted-capture sample (`SAMN19291392`) and no controls. I did not use it for causal inference. GEO returned one HAE miRNA study, also not relevant to KLKB1 causality.
5. **Excluded curated mirrors.** A PubChem lookup returned only an IUPHAR-curated aggregation of published affinity data. I excluded it because it was neither raw assay data nor an independent analysis, and none of its values is used in this report.

### Protease cascade

1. **MEROPS.** I downloaded the KLKB1, factor XIa, factor XIIa, plasmin, thrombin, factor Xa, factor IXa, and factor VIIa summary/substrate pages, parsed the P4–P4′ count matrices and substrate rows, and mapped each KNG1 cleavage motif back to the UniProt sequence. Scripts: `parse_merops.py`. These are curated cleavage records, not raw chromatograms.
2. **Experimental structures.** I analyzed PDB 7QOX (KLKB1 apple domains bound to KNG1 light chain) and 7QOT (factor XIa apple domains bound to KNG1). Contacts were defined by any heavy-atom distance ≤4.5 Å; buried surface was calculated as the two-sided Shrake–Rupley ΔSASA. Script: `structure_interface.py`.
3. **C1-inhibitor.** I transferred the C1-INH reactive loop from the experimental C1s–C1-INH complex (8W18) onto the KLKB1 active-site core. This is explicitly a pose-transfer prediction. Script: `c1inh_transfer.py`.

### Lanadelumab

1. **Identity.** I used only the identity fields in IMGT/mAb-DB record 607: INN `lanadelumab`, common name `DX-2930`, and its links to 4OGX, 4OGY, and 4PUB. I did not use the card's target, indication, or mechanism fields. SAbDab groups all four antibody instances under canonical antibody `sabdab2_H00V1L00QZ`; the deposited heavy- and light-chain sequences are exactly identical across 4OGX, 4OGY, and 4PUB (`tables/lanadelumab_identity_evidence.json`).
2. **Coordinates and controls.** I analyzed 4OGY (2.10 Å; complexes A/H/L and B/M/N), 4OGX (2.40 Å; A/H/L), and free Fab 4PUB (1.75 Å). I mapped contacts to SAbDab IMGT CDRs, calculated two-sided ΔSASA, checked cutoff sensitivity, compared bound and free Fab conformations, and superposed three KLKB1 peptide-inhibitor complexes. Scripts: `structure_interface.py`, `fab_conformation.py`, `peptide_overlap.py`.
3. **Selectivity.** I aligned the KLKB1 protease domain to all 142 reviewed human EC 3.4.21 proteins and compared the consensus epitope. I then transferred the crystallographic antibody pose onto experimental factor XIa and factor XIIa active-site cores. Scripts: `protease_selectivity.py`, `selectivity_pose_transfer.py`.

## Disease-target evidence

### Human genetics: the causal signal is at SERPING1, not KLKB1

The ClinVar summary is:

| Gene | All records | Angioedema records | P/LP angioedema records | P/LP with criteria | P/LP, multiple submitters/no conflict |
|---|---:|---:|---:|---:|---:|
| KLKB1 | 234 | 0 | 0 | 0 | 0 |
| SERPING1 | 913 | 376 | 269 | 226 | 40 |
| F12 | 278 | 57 | 6 | 5 | 2 |
| PLG | 647 | 139 | 7 | 6 | 2 |
| KNG1 | 158 | 6 | 2 | 0 | 0 |
| ANGPT1 | 333 | 3 | 0 | 0 | 0 |
| MYOF | 464 | 6 | 1 | 0 | 0 |
| HS3ST6 | 88 | 2 | 1 | 0 | 0 |

Among the 269 pathogenic/likely pathogenic `SERPING1` angioedema records, 169 have a predicted loss-of-function consequence (frameshift, nonsense, splice donor/acceptor, or start loss), 80 are missense, 7 are in-frame, and 13 are other consequences. This is strong variant-level evidence that loss of C1 inhibitor is a causal HAE mechanism. The smaller `F12`, `PLG`, and `KNG1` sets provide independent genetic convergence on the contact/kallikrein/kinin system, but their review status is weaker and they do not directly implicate KLKB1.

The negative KLKB1 result is important but not definitive: ClinVar is submission-biased, and absence from ClinVar does not prove that no HAE-associated KLKB1 variant exists. In the same release, KLKB1 has 21 prekallikrein-deficiency records, 11 of them P/LP. Thus the direct human genetic phenotype attached to KLKB1 loss is prekallikrein deficiency, not HAE.

The population data reinforce the contrast:

- gnomAD v4 contains 154 pass-filter, high-confidence KLKB1 pLoF variants totaling 2,516 alleles and seven homozygotes. The largest is `c.451dup` (`p.Ser151PhefsTer34`), with 1,346 alleles and five homozygotes. Its aggregate ClinVar classification is conflicting, so it should not be treated as a perfectly clean natural knockout, but the population data demonstrate that KLKB1 loss is viable.
- `SERPING1` has 35 pass-filter high-confidence pLoF variants, 90 alleles, and no homozygotes. Its exposed constraint values are much stronger: KLKB1 pLoF observed/expected 0.788 (90% interval 0.638–0.980; pLI 5.6×10⁻¹⁶), versus SERPING1 0.147 (0.0766–0.308; pLI 0.99996).

These data support **target tolerability**, not HAE protection, because gnomAD supplies no HAE phenotype for the carriers.

The FinnGen `I9_ANGIO` check also points away from a common KLKB1 signal:

| Gene | Variants in region | Minimum p | Within-gene Bonferroni | Genome-wide significant variants |
|---|---:|---:|---:|---:|
| KLKB1 | 402 | 2.08×10⁻³ | 0.838 | 0 |
| SERPING1 | 113 | 7.97×10⁻⁴ | 0.0901 | 0 |
| F12 | 60 | 5.10×10⁻³ | 0.306 | 0 |
| PLG | 408 | 1.27×10⁻¹⁶ | 5.17×10⁻¹⁴ | 1 |
| KNG1 | 252 | 1.84×10⁻³ | 0.463 | 0 |

The lead `PLG` variant is `rs4252185` (`p=1.27×10⁻¹⁶`, beta 0.204). This is an association, not a causal estimate, and the endpoint is not HAE-specific. It nevertheless provides independent human-genetic support for the plasminogen arm of angioedema and no analogous KLKB1 signal.

### Protease cascade: KLKB1 can release bradykinin, but it is not unique

MEROPS contains 40 KLKB1 cleavage records. All 40 have Arg or Lys at P1: 29 Arg and 11 Lys. That is consistent with the UniProt catalytic annotation, but it is not distinctive: factor XIa has 11 Arg/1 Lys, factor Xa 56 Arg/8 Lys, thrombin 167 Arg/25 Lys, and plasmin 71 Arg/61 Lys. P1 specificity therefore does not separate KLKB1 from generic trypsin-like coagulation proteases.

The substrate records are more informative. For human KNG1 (`P01042`), KLKB1 has physiological cleavage records with motifs `SLMK|PPG` and `SPFR|SSRI`. I mapped those motifs to UniProt positions 377–384 and 386–393, placing the scissile bonds at K380|R381 and R389|S390. The intervening sequence is exactly `RPPGFSPFR`, the annotated bradykinin peptide. A third KLKB1 KNG1 site is R427|R428. Thus the cleavage records directly support KLKB1-mediated bradykinin release.

The same two bradykinin-boundary cleavages are also recorded for plasmin, with a mass-spectrometry evidence code in MEROPS. This is evidence **against strict KLKB1 uniqueness** and is concordant with the `PLG` angioedema genetics.

The structural data show the same substrate-recognition logic:

- 7QOX directly places the KNG1 light-chain segment `ISDFPD` (UniProt 603–608) against KLKB1 apple-domain residues. The more complete copy has 40 KLKB1 and 21 KNG1 contact residues and a two-sided ΔSASA of 2,611 Å². The consensus KNG1 contact is `ISDFPD`.
- 7QOT shows factor XIa bound to an overlapping KNG1 segment. Thirteen of the 18 consensus factor XIa contact positions align to KLKB1 consensus contact positions (Jaccard 0.565). KNG1 binding is therefore shared with the closest coagulation homolog.

The missing edge is direct C1-INH→KLKB1 inhibition. No PDB entry containing both `P03952` and `P05155` was found among 22 KLKB1 structures. SABIO-RK contained only one human KLKB1 kinetic entry, measuring protein C inhibitor rather than C1-INH. UniProt annotates C1-INH as a kallikrein inhibitor, but I did not count that annotation as an independent measurement.

As a structural plausibility check only, I transferred the C1-INH reactive loop from the C1s complex. A 23-residue active-site-core fit had Cα RMSD 0.73 Å; the transferred P1 Arg466 was 2.81 Å from KLKB1 S1-pocket Asp572 and Thr467 was 3.01 Å from catalytic Ser578. The source C1s–C1-INH structure is only 3.94 Å resolution, so this supports compatibility but is not a measured KLKB1–C1-INH complex or inhibition constant.

**Disease-target conclusion.** The evidence forms a coherent chain: HAE-causing `SERPING1` loss, a kallikrein/kinin pathway, direct KNG1 cleavage records, and an experimental KLKB1–KNG1 complex. That is strong independent convergence. However, direct human KLKB1 causality is not present in the public genetic data, and neither KNG1 cleavage nor KNG1 binding is unique to KLKB1. The correct strength is **pathway-level causal convergence with incomplete target specificity**, not a direct human-genetic KLKB1 proof.

## Target-drug evidence

### Direct engagement is experimentally observed

The two complete antibody complexes are highly reproducible:

| Complex | Resolution | Antigen contact residues | Antibody contact residues | Heavy-atom pairs ≤4.5 Å | Two-sided ΔSASA |
|---|---:|---:|---:|---:|---:|
| 4OGY A/H/L | 2.10 Å | 37 | 21 | 418 | 2,422 Å² |
| 4OGY B/M/N | 2.10 Å | 25 | 17 | 300 | 1,662 Å² |
| 4OGX A/H/L | 2.40 Å | 35 | 20 | 375 | 2,338 Å² |

The second 4OGY copy is less complete because CDR-H1 residues 27–30 and several constant-region residues are unresolved. The two complete complexes from different crystal forms agree much more closely: antigen-contact Jaccard 0.946 and paratope-contact Jaccard 0.864. At a 4.5 Å cutoff, the three complexes share 23 antigen and 16 antibody residues. The key H434, D483, and D572 antigen contacts remain consensus contacts even at 3.5 Å; S578 does not. These structures are internal reproducibility controls from the same construct and deposition effort, not independent replication by another laboratory.

Coordinate quality is adequate for the interface: 4OGY has Rwork/Rfree 0.183/0.221, clashscore 1.17, no Ramachandran outliers, and 99.81% completeness; 4OGX has 0.185/0.236, clashscore 2.43, no Ramachandran outliers, and 99.88% completeness.

The KLKB1 construct carries four engineered substitutions, N396E, N453E, N494E, and C503S. None is in the antibody-contact union, so the observed interface is not directly created by an engineered epitope residue. The antigen is nevertheless a protease-domain fragment (residues 391–631), not full-length native KLKB1.

The 16-residue consensus paratope contains eight CDR-H3 residues (I101–E108), CDR-H1 H31, and seven light-chain residues (Y49, K50, and T53–G57), including CDR-L2 K50. This is a direct coordinate-level antibody-antigen interface, not an epitope prediction. The primary citation/title embedded in the PDB metadata was not used as evidence; the interface and mechanism claims come from the deposited coordinates and the controls described here.

### The structural mechanism is active-site occlusion

The antigen is in an active protease geometry. In 4OGY and 4OGX, Ser578 OG–His434 NE2 distances are 2.86 and 2.77 Å, and His434 ND1–Asp483 OD2 distances are 2.78 and 2.62 Å, comparable to the peptide-inhibited KLKB1 structure 5F8T.

The repeated contacts are mechanistically informative:

- CDR-H3 Arg105 contacts catalytic His434 and forms a candidate salt bridge to catalytic Asp483 in all three complexes (2.91–3.33 Å).
- CDR-H3 Arg106 forms a candidate salt bridge to Asp572 in all three complexes (closest heavy-atom distances 2.74–3.00 Å).
- A sequence alignment maps KLKB1 Asp572 to bovine trypsin Asp194, the annotated S1-pocket Asp, and KLKB1 catalytic Ser578 to trypsin Ser200.
- Antibody binding reduces His434 solvent accessibility by 23–48 Å² in the three complexes, while the Ser578 change is smaller and variable (0.6–12 Å²). Ser578 is 3.68–3.90 Å from the antibody in the two complete complexes but 6.16 Å away in the incomplete second 4OGY copy.

The substrate-mimetic control is decisive. I superposed three KLKB1 peptide-inhibitor structures (5F8T, 5F8X, 5F8Z; antigen Cα RMSD 0.78–1.12 Å) onto each antibody complex. Across all nine comparisons, 8–10 of 10 peptide residues and 60–76 of 75–79 peptide heavy atoms lie within 4.5 Å of lanadelumab; 75–127 antibody–peptide atom pairs are closer than 2 Å. These two ligands cannot occupy the same site simultaneously. This is strong structural evidence for competitive steric blockade.

The free Fab provides a conformational control. Relative to 4PUB, bound CDR-H3 changes by about 1.0 Å Cα RMSD after framework superposition, while CDR-H3 in the two complete bound structures differs by only 0.135 Å. The active-site-inserting loop is therefore mostly preorganized, with a small reproducible adjustment.

Full-length accessibility is plausible but not directly measured. When the crystallographic antibody pose is superposed onto full-length active KLKB1 (6O1G) or prekallikrein (6I44), the apple domains remain more than 22 Å from the antibody and make no contacts. This is a prediction from different structures, not a full-length lanadelumab complex.

**Mechanism conclusion.** The coordinates directly establish engagement and strongly support active-site occlusion: CDR-H3 contacts the catalytic His/Asp, occupies the S1-pocket Asp, and excludes substrate-mimetic peptides. The missing observation is an independently analyzed enzyme-activity measurement showing the functional inhibition constant.

### Selectivity is not established by sequence or pose transfer

The closest human serine protease is factor XI. Across the 248-residue KLKB1 protease domain, factor XI has 67.9% identity and 82.3% BLOSUM62 similarity. Its 23-residue consensus epitope is also 69.6% identical and 87.0% similar to KLKB1. Factor XII is more divergent globally (38.2% identity), but its epitope remains 56.5% identical and 65.2% similar. Several other proteases retain the key acidic residues. Epitope conservation therefore does not support a strong sequence-only selectivity claim.

The pose-transfer control gives the same caution. A local active-site-core superposition onto two factor XIa chains in 1XX9 gave Cα RMSD 1.14–1.15 Å. The transferred antibody retained 584–636 atom contacts within 4.5 Å and the two key electrostatic contacts: Arg105–factor XIa Asp102 at 2.87–2.90 Å and Arg106–factor XIa Asp189 at 1.96–1.97 Å. It also produced 41–43 severe clashes below 2 Å, indicating that rearrangement would be required. Factor XIIa (4XDE; core RMSD 1.39 Å) produced 528 contacts, 29 severe clashes, and a weaker Arg106–Asp538 distance of 4.02 Å.

This calculation neither predicts binding nor proves nonbinding. It does show why docking or epitope conservation cannot be promoted to measured selectivity: factor XIa is structurally compatible enough that a direct assay is essential. No off-target lanadelumab complex or matched raw inhibition panel was found in the public coordinate/kinetic resources used here.

**Target-drug conclusion.** Lanadelumab engagement of KLKB1 is a **direct structural measurement**. Active-site blockade is a **strong structural mechanism**, supported by catalytic-core contacts and mutually exclusive overlap with three substrate-mimetic peptides. Selectivity against factor XIa, factor XIIa, plasmin, and other human serine proteases remains **unresolved** in this analysis.

## What remains uncertain

The public data do not provide the following observations:

1. An HAE-specific, individual-level exome or genome case-control dataset with enough KLKB1 pLoF carriers to test protection or causality.
2. A direct, independently analyzed C1-INH–KLKB1 inhibition measurement under comparable physiological conditions.
3. A lanadelumab full-IgG binding affinity measurement and a matched active-KLKB1 enzyme inhibition constant.
4. A concentration-response selectivity panel using the same lanadelumab preparation against KLKB1, factor XIa, factor XIIa, plasmin, thrombin, factor Xa, and related kallikreins.
5. A full-length or zymogen lanadelumab–KLKB1 complex. The full-length compatibility result above is a superposition prediction.
6. Raw chromatograms or mass spectra for every MEROPS cleavage record. MEROPS was used as near-raw curated evidence, and the sequence motifs were independently mapped and compared.

## Reproducibility

Key commands, in order:

```bash
python /app/analysis/filter_clinvar.py
python /app/analysis/summarize_clinvar.py
python /app/analysis/gnomad_summary.py
python /app/analysis/finngen_angio.py
python /app/analysis/parse_merops.py
python /app/analysis/structure_interface.py
python /app/analysis/structure_validation.py
python /app/analysis/map_s1_pocket.py
python /app/analysis/peptide_overlap.py
python /app/analysis/fab_conformation.py
python /app/analysis/c1inh_transfer.py
python /app/analysis/full_length_accessibility.py
python /app/analysis/protease_selectivity.py
python /app/analysis/selectivity_pose_transfer.py
```

The principal result tables are `clinvar_summary.tsv`, `gnomad_plof_summary.tsv`, `finngen_I9_ANGIO_gene_summary.tsv`, `merops_kininogen_cleavages.tsv`, `interface_summary.tsv`, `interface_cutoff_sensitivity.tsv`, `peptide_inhibitor_overlap.tsv`, `protease_selectivity_sequence.tsv`, and `selectivity_pose_transfer.tsv`, all under `/app/analysis/tables/`.
