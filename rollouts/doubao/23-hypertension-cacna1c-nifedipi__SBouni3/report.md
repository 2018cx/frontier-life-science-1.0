# Cav1.2 (CACNA1C) in hypertension and nifedipine engagement — evidence rebuilt from raw data

Analysis date: 2026-12-13. All numbers below were produced by commands run in this workspace;
scripts are in `/app/analysis/scripts/`, intermediate tables in `/app/analysis/tables/`,
raw/derived data under `/app/analysis/{gtex,eqtl,finngen,gnomad,struct,pubchem}`.
No curated drug-target database, review, label, or precomputed mechanism conclusion was used.

## 1. Question and evidence grading used

- **Association** — co-occurrence/co-variation in measured data, no intervention.
- **Prediction** — model-derived estimate (e.g., docking, Mendelian-randomization estimate with weak instruments).
- **Perturbation with controls** — a manipulated variable with matched controls.
- **Direct measurement** — the physical event itself observed in raw data (co-structure coordinates, raw genotype-phenotype association).
- **Independent convergence** — qualitatively different data types pointing to the same object/claim.
A weak link is reported as weak; nothing below is promoted across grades.

## 2. Data used and processing

| Layer | Raw source (version) | What was pulled | Processing |
|---|---|---|---|
| Tissue expression | GTEx v8 median gene TPM (GCT, 54 tissues; Google Cloud `adult-gtex`) | all genes, 54 tissues | pandas; ranks, shares, Mann-Whitney, Spearman (`scripts/01_gtex_expression.py`) |
| Artery eQTL | GTEx v8 all-pairs statistics re-hosted by EBI eQTL Catalogue (`imported/GTEx_V8/ge`, tissue-named tabix files) | CACNA1C cis window chr12:1.95–2.45 Mb, Artery Tibial + Aorta | custom remote tabix/range reader (`scripts/remotetabix.py`); exact-allele joins |
| eQTL lead signals | GTEx v8 `independent_eqtls` tar (42 MB) | all artery/heart tissues | grep of ENSG00000151067; used to define instruments and cross-check the remote pull |
| Disease GWAS | FinnGen R12 public summary statistics (GRCh38, bgzip+TBI) | chr12:1.72–2.95 Mb for `I9_HYPTENS` (154,630 cases), `I9_HYPTENSESS` (132,515), `RX_ANTIHYP` (273,281 medication proxy), plus `I9_HYPTENC` (124 cases, pre-registered low-power control); one full endpoint downloaded whole, the rest fetched by genomic range | field-level QC, Wakefield ABF colocalization, Wald/IVW cis-MR (`scripts/08`, `09`) |
| Constraint/variation | gnomAD v4 GraphQL gene API; NCBI ClinVar e-utilities | CACNA1C constraint metrics; ClinVar counts and specific VCV records | saved under `/app/analysis/gnomad/` |
| Structures | RCSB/PDBe (PDB entries 6jp5, 8we6, 8we8, 8hmb; mmCIF) | full cryo-EM coordinates and CCD chemistry | gemmi/Biopython: contacts, alignments, Kabsch, ring detection, gate geometry (`scripts/02`–`07`) |
| Drug identity | PubChem PUG-REST, CID 4485 (nifedipine), 2162 (amlodipine), 656668 (benidipine) | raw SDF (2D/3D) and properties | RDKit descriptors, fingerprints, substructure checks |

Engineering note: no system `tabix`/htslib HTTPS support and no aarch64 AutoDock-Vina wheel were
available, so I wrote and **validated** a pure-Python remote TBI reader (HTTP Range + bgzip
inflate). Validation against the fully downloaded FinnGen endpoint: remote and local queries
returned identical row sets over a test region (1,310 raw vs 515 unique lines pre-dedup;
identical unique sets). Tabix edge artifacts (truncated lines) were then eliminated by a
field-count check (13 columns); all endpoint files were re-pulled cleanly.

---

# LINK 1 — Disease → target: does Cav1.2 calcium influx determine vascular tone / peripheral resistance?

## 3. Where CACNA1C is expressed (association)

GTEx v8 median TPM, all 54 tissues (`tables/gtex_cacna1c_all_tissues.tsv`,
`tables/gtex_alpha1_panel.tsv`):

- Arteries are among the highest-expressing tissues: coronary 26.33, tibial 23.21, aorta 23.03 TPM;
  heart (atrial 11.04, LV 10.65); skeletal muscle only 0.51; whole blood 0.025.
- Within the ten pore-forming alpha-1 calcium-channel genes, **CACNA1C is the #1 subunit in aorta**
  and contributes 60.0% of all alpha-1 TPM in aorta (28.1% coronary, 16.5% tibial; 53.6–65.9% in heart).
  Skeletal muscle is instead dominated by CACNA1S (108.3 TPM; CACNA1C share 0.45%).
- Across 54 tissues, artery median CACNA1C TPM (23.21) exceeds the other-tissue median (3.03),
  one-sided Mann-Whitney p = 1.65e-3.

Cell-type coherence (`tables/gtex_coexpression.tsv`): CACNA1C across-tissue Spearman correlation
with five independent vascular smooth-muscle contractile markers is uniformly positive and strong —
CNN1 rho=0.636 (p=2.4e-7), TAGLN 0.599 (1.7e-6), MYH11 0.579 (4.6e-6), ACTA2 0.570 (6.7e-6),
MYLK 0.545 (2.0e-5) — while it does **not** track immune (PTPRC rho=0.025, p=0.86),
cardiac-muscle (TNNI3 0.014, p=0.92), housekeeping (GAPDH 0.199, p=0.15) or beta-cell (INS -0.026) controls.
This is association-level evidence that bulk arterial CACNA1C signal is smooth-muscle-linked,
not a generic high-expression artifact. Caveat: GTEx is bulk tissue; transcript abundance is not
protein/channel density, and mixed cell types are not deconvolved here.

## 4. Genetic constraint and human channelopathies (association; functional essentiality)

gnomAD v4 (`gnomad/cacna1c_constraint.json`): CACNA1C is strongly intolerant to loss of function —
229.0 expected vs 30 observed LoF variants, oe_LoF = 0.131 (90% CI 0.098–0.178, well under the 0.35
constrained threshold), LoF z = 11.15, missense z = 9.49; synonymous z ~0.3 (no general mutation deficit).
ClinVar (raw e-utilities, `gnomad/clinvar_cacna1c_summary.tsv`): 4,034 submitted CACNA1C variants,
684 records linked to Timothy syndrome; the canonical Timothy-1 germline gain-of-function variant
p.Gly402Arg (c.1204G>C, VCV 806770) is present, as is a likely-pathogenic nonsense p.Gly250Ter
(VCV 5043463). These establish that the human channel is dosage- and mutation-sensitive, but they
do not themselves measure blood pressure, so they support plausibility rather than the BP claim.

## 5. Hypertension genetics at the CACNA1C locus (direct measurement of association; honest negative)

FinnGen R12 regional scan, 9,300–9,303 valid variants spanning the gene and flanks (chr12
1.72–2.95 Mb; `tables/finngen_endpoint_summary.tsv`):

| Endpoint (cases) | lead variant (nearest gene) | min p | lead beta (log-OR) | p<5e-8 | p<1e-3 |
|---|---|---|---|---|---|
| Hypertension I9_HYPTENS (154,630) | rs4370987 (CACNA1C), MAF 0.375 | 3.44e-05 | +0.0216 | 0 | 75 |
| Essential hypertension I9_HYPTENSESS (132,515) | rs2239015 (CACNA1C) | 2.10e-05 | +0.0243 | 0 | 75 |
| Antihypertensive medication RX_ANTIHYP (273,281) | rs185920827 (FOXM1) | 1.17e-04 | -0.0742 | 0 | 19 |
| Hypertensive encephalopathy I9_HYPTENC (124, control) | rare-variant noise | 7.3e-05 | unstable | 0 | 17 |

No genome-wide significant hypertension association exists at CACNA1C in any accessible endpoint;
the best common-variant signals are sub-threshold (p ~2–3e-5) with small effects (OR ~1.02 per allele).
The 124-case endpoint behaves as a null/noise control, as expected from power, not as a contradiction.
So the accessible raw GWAS do **not** turn CACNA1C into a genome-wide hypertension locus on their own.

## 6. Artery eQTL, colocalization, and cis-MR

### 6.1 Strong, reproducible artery expression QTLs (direct measurement)

Remote all-pairs GTEx v8 statistics (`eqtl/`), cross-validated against GTEx's own
independent-eQTL tar:

- Artery Tibial: lead rs2283275 (chr12:2,075,394 C>T), beta -0.1895, SE 0.0286, p = 8.35e-11
  (tar: slope -0.1919, p = 1.73e-11); second independent signal rs11062078 (2,026,321), beta -0.1304.
- Artery Aorta: lead rs1544502 (2,329,644 G>A), beta +0.1747, SE 0.0365, p = 2.61e-6
  (tar: +0.1747, q = 0.0083).
- Coronary artery and left ventricle had no genome-wide significant independent CACNA1C eQTL in the GTEx tar.

### 6.2 Formal colocalization: not supported with current GWAS power

I implemented the Wakefield approximate Bayes factor colocalization (p1=p2=1e-4, p12=1e-5,
W=0.15^2; sensitivity W=0.1^2 and 0.2^2) on 1,594 exact-allele-matched SNPs per tissue-endpoint
pair (`tables/coloc_results.tsv`). Every pair gives PP.H4 ≈ 0.0000 and PP.H0 ≈ 0.97–0.998,
unchanged across W. Interpretation: with no detectable GWAS association in the region, the data
support "no shared signal detected" (H0), not evidence for or against a shared causal variant;
absence of H4 is a power statement, not proof of independence.

### 6.3 cis-Mendelian randomization: one nominally significant, directionally coherent estimate

Wald ratios at the independent eQTL instruments (`tables/cis_mr_wald.tsv`):

| Tissue / instrument | eQTL beta | Hypertension beta | Wald ratio (log-OR per expression unit) | p |
|---|---|---|---|---|
| Aorta rs1544502 | +0.1747 | +0.0160 | **+0.0918** | **0.0016** (essential HT p=0.0034; medication proxy p=0.11) |
| Tibial rs2283275 | -0.1895 | -0.0042 | +0.0221 | 0.46 |
| Tibial rs11062078 | -0.1304 | -0.0073 | +0.0561 | 0.18 |
| Tibial two-SNP IVW | — | — | +0.0333 (SE 0.0242) | 0.17 |

All ratios are positive: alleles raising CACNA1C expression raise hypertension odds (and alleles
lowering expression lower them), matching the channel's mechanistic direction. The aorta estimate
survives Bonferroni over the 12 instrument×endpoint tests (0.05/12 = 0.0042). This remains a
**prediction-grade** result, not causal proof: one principal instrument, no LD reference for formal
clumping, no horizontal-pleiotropy test possible with 1–2 SNPs, and the underlying GWAS signal is
sub-threshold (the MR estimate borrows precision from the strong eQTL).

## 7. Link-1 verdict and what is missing

Grade: **association, strengthened by independent convergence but not reaching a causal claim.**
- For: dominant smooth-muscle-coherent arterial expression (association), strong LoF constraint and
  germline channelopathies (essentiality), strong artery cis-eQTLs, and a direction-consistent
  nominally significant cis-MR estimate replicated across two hypertension definitions.
- Against/weakness: no genome-wide significant hypertension signal at the locus in ~500k FinnGen
  participants, PP.H4 ≈ 0, bulk-tissue (not cell-resolved) expression, and no perturbation of
  CACNA1C with a matched control that ends in a blood-pressure readout in my own data.
- Missing observations needed to upgrade: (i) a larger continuous SBP/DBP GWAS (N >1M) with a
  regionally significant CACNA1C signal plus LD-aware colocalization/fine-mapping; (ii) raw wire
  myography or patch-clamp of resistance arteries with CACNA1C perturbation (CRISPR/isoform-selective
  blocker) vs vehicle, reporting tension and calcium currents; (iii) individual-participant randomized
  BP response data. Blood pressure is highly polygenic, and nothing here makes one channel "the" cause;
  the defensible statement is that CACNA1C is a quantitatively prominent, genetically constrained,
  smooth-muscle-expressed channel with weak-but-directional human genetic support for a BP role.

---

# LINK 2 — Target → drug: does nifedipine directly inhibit Cav1.2?

## 8. Drug identity chain (raw chemistry)

PubChem CID 4485 (`pubchem/nifedipine_props.json`, raw SDF): C17H18N2O6, MW 346.3, XlogP 2.2,
TPSA 110, HBD 1/HBA 7 — nifedipine. The nifedipine molecule observed in the channel structure
(PDB 6jp5, CCD code **C5U**) has identical raw chemistry: formula C17H18N2O6, weight 346.335,
25 heavy atoms, IUPAC name "dimethyl 2,6-dimethyl-4-(2-nitrophenyl)-1,4-dihydropyridine-3,5-dicarboxylate".
An element-matched Kabsch overlay of deposited C5U coordinates onto the PubChem 3D conformer gives
heavy-atom RMSD 1.18 Å (conformer-level difference, same molecule; `scripts/07`).

## 9. What the structural archive actually contains (direct measurement vs extrapolation)

PDBe query on UniProt Q13936 returns 33 CACNA1C entries; full-length human Cav1.2 cryo-EM maps include
apo 8we6/8hlp and drug complexes 8we8 (amlodipine) and 8hmb (benidipine). A full-text ligand query
for nifedipine across the entire PDB returns **one** calcium-channel co-structure: **6jp5, rabbit
Cav1.1 (CACNA1S)–nifedipine, 2.9 Å cryo-EM** (`struct/nif_entries.json`, `struct/6jp5.cif.gz`).
There is currently no deposited nifedipine-bound human Cav1.2 structure; that boundary is respected
in the grading below.

## 10. Direct binding in an L-type channel, and a near-identical Cav1.2 pocket

Direct measurement (6jp5, `tables/structure_pocket_contacts.tsv`): nifedipine sits in a defined
pocket with 15 protein residues within 4.5 Å, closest contact Ser1011 (2.34 Å), including Tyr1048,
Phe1008, Met1057, Gln939, Tyr1365, Met1366, Ala1369 — a mixed hydrophobic/polar site between
repeats III and IV.

Structural bridge to Cav1.2 (my own sequence + coordinate analysis; `tables/pocket_mapping_6jp5_to_8we8.tsv`):
- Global alpha-1 identity rabbit Cav1.1 vs human Cav1.2 = 79.0% (1,243 aligned residues).
- **All 15 nifedipine-contact residues map to identical residues in Cav1.2 (15/15 identity), and
  14 of the 15 are themselves within 4.5 Å of amlodipine in the human Cav1.2 structure 8we8.**
- Kabsch superposition on pocket Cα: 6jp5→8we8 RMSD 0.37 Å; 8hmb→8we8 RMSD 0.40 Å (n=17 each).

Independent convergence from chemistry (`tables/dhp_chemistry.tsv`): RDKit confirms nifedipine,
amlodipine and benidipine all contain a 1,4-dihydropyridine ring; Morgan(2) Tanimoto vs nifedipine
0.419 (amlodipine) and 0.403 (benidipine). Two different DHP molecules independently occupy the
same pocket in two independent Cav1.2 cryo-EM depositions.

## 11. Pose equivalence and mechanism geometry (coordinate measurements)

DHP-ring comparison in a common superposed frame (`tables/dhp_pose_comparison.tsv`):

| Pair | ring centroid shift | ring RMSD | ring normal angle |
|---|---|---|---|
| nifedipine (Cav1.1) vs amlodipine (Cav1.2) | 0.60 Å | **0.15 Å** | 1.5° |
| nifedipine vs benidipine (Cav1.2) | 1.15 Å | 0.16 Å | 61.6° |
| amlodipine vs benidipine | 0.55 Å | 0.19 Å | 60.7° |

The nifedipine and amlodipine DHP cores are effectively superimposable; benidipine shares the
centroid/ring position but tilts its ring (~61°) via its bulky substituent. All three ligands lie
off the central axis (radial offset 10.9–11.9 Å) and 9.2–10.3 Å above the intracellular gate
(`tables/ligand_gate_geometry.tsv`): this is the membrane-facing III/IV side fenestration, not a
pore plug. Apo-vs-bound pocket Cα displacement in Cav1.2 (8we8 vs 8we6) is mean 0.26 Å / max 0.42 Å —
a pre-organized, essentially rigid site.

Gate measurement (`tables/gate_s6_aligned.tsv`): aligning the four S6 helices across all structures,
the tightest homologous bundle-crossing column (Cav1.2 I:401, II:749, III:1182, IV:1520;
Cav1.1 I:330, II:657, III:1061, IV:1377) gives minimum cross-Cα distances of 8.04–8.21 Å in
**every** structure — apo, amlodipine-, benidipine-, and nifedipine-bound alike. All four channels
are non-conducting at the intracellular gate in these maps.

## 12. State dependence and tissue selectivity — what the raw data do and do not establish

- State dependence: the structures show DHP density only in non-conducting, closed-gate
  conformations and a rigid side pocket, which is *consistent with* preferential binding to
  non-open (inactivated/closed) states. It is not a measurement of state-dependent affinity.
  The missing raw observation is voltage-clamp electrophysiology: dose-response (IC50/Hill) at
  holding potentials that keep channels resting (e.g., -80 mV) vs inactivated (e.g., -40 mV with
  prepulses), with raw traces, vehicle controls, and ideally use-dependent stimulation protocols.
  No such raw dataset was used, and I do not infer a numerical state-dependence ratio.
- Tissue selectivity: GTEx shows the L-type Cav1.2 channel dominates arterial (and cardiac)
  alpha-1 transcripts while skeletal muscle expresses Cav1.1 (CACNA1S, 108 TPM) and blood expresses
  essentially neither — an expression-based, association-level explanation for vascular/cardiac vs
  skeletal effects. It does not measure isoform-specific affinity or occupancy. The missing raw
  data are parallel IC50/current-block measurements in native vascular, cardiac, and skeletal cells
  under identical protocols, plus free-drug exposure measurements.
- Docking: AutoDock Vina could not be built in this aarch64 environment (no wheel; Boost source
  build unavailable). No docking score is reported and none is needed: the claim rests on measured
  coordinates, not predicted poses.

## 13. Link-2 verdict

- **Direct measurement:** nifedipine physically bound to an L-type Cav channel (rabbit Cav1.1, 6jp5),
  with atomic contacts and an identity-verified ligand.
- **Direct measurement + independent convergence for Cav1.2:** two independent human Cav1.2 cryo-EM
  structures bind two other 1,4-DHPs in a pocket whose 15/15 nifedipine-contact residues are
  identical, whose backbone superposes at 0.37 Å, and where the nifedipine DHP core overlays the
  amlodipine core at 0.15 Å RMSD. The inference "nifedipine binds the same Cav1.2 pocket" is therefore
  very strong but is strictly an extrapolation: the single missing datum is a nifedipine–Cav1.2
  co-structure (or raw binding assay) itself.
- Functional inhibition (current block, IC50, state-dependent affinity) is **not directly measured
  in any data I executed**; that remains the key gap, together with tissue-specific raw pharmacology.

## 14. Overall conclusion

The two links have asymmetric strength. The chemistry/structure link from nifedipine to the Cav1.2
pocket is anchored by a direct L-type-channel co-structure, residue-for-residue pocket identity in
Cav1.2, and two independent same-class Cav1.2 co-structures — short only of a nifedipine–Cav1.2
co-structure and raw functional IC50/state-dependence data. The disease link is real but softer:
CACNA1C is the dominant, smooth-muscle-coherent, strongly constrained arterial L-type channel with
robust artery eQTLs and a directionally coherent nominal cis-MR effect on hypertension, yet the
accessible ~500k-person GWAS shows no genome-wide locus signal and formal colocalization is null for
lack of a trait association. Polygenic hypertension is not reduced to one channel; the honest claim
is that Cav1.2 is a well-placed, genetically constrained vascular effector with convergent but
not yet causal human-genetic support, and that nifedipine's engagement of the homologous channel
pocket is directly evidenced one structural step away from Cav1.2 itself.

## 15. Reproducibility index

- Scripts (run order): `scripts/01_gtex_expression.py`, `02_inspect_structures.py`,
  `03_structure_contacts.py`, `04_alignment_pose_gate.py`, `05_gate_geometry.py` (superseded),
  `06_gate_s6_aligned.py`, `07_identity_and_pocket_geometry.py`, `08_finngen_region.py`,
  `09_coloc_mr.py`, `10_figure.py`; remote I/O helper `scripts/remotetabix.py`.
- Key tables: `/app/analysis/tables/` (GTEx panels/coexpression, pocket contacts and cross-mapping,
  DHP poses, S6 gate geometry, FinnGen endpoints, coloc posteriors, cis-MR, DHP chemistry).
- Figure: `/app/analysis/figs/regional_eqtl_hypertension.png` (eQTL peak vs sub-threshold GWAS).
- Raw identifiers: GTEx v8; FinnGen R12 (`I9_HYPTENS`, `I9_HYPTENSESS`, `RX_ANTIHYP`, `I9_HYPTENC`);
  gnomAD v4; ClinVar; PDB 6jp5/8we6/8we8/8hmb; PubChem CID 4485/2162/656668; ENSG00000151067.
