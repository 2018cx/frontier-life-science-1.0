# GLA in Fabry disease and migalastat engagement — evidence rebuild from raw public data

Date of analysis: 2026-12-14 (UTC). All numbers below are produced by commands run in this
trajectory; scripts and intermediate outputs are under `/app/analysis/`
(scripts `scripts_*.py`, outputs `results/*.csv`, raw files `data/`).

## 1. Verdict at a glance

| Link | Question | Strength reached | Basis |
|---|---|---|---|
| Disease–target | Is GLA the causal gene in Fabry disease? | **Causal-level, independent convergence** | 1,184 P/LP alleles dominated by LoF, zero genuine benign LoF, pLI 0.997, pathogenic missense concentrated in buried core/catalytic pocket |
| Target–drug | Does migalastat directly engage human GLA? | **Direct measurement** (X-ray co-crystallography) | Two independent full-occupancy DGJ co-crystals, residue-level H-bond/ion-pair network, 0.24 Å pose agreement |
| Target–drug | Conformational effect vs apo enzyme | **Direct measurement: no detectable induced fit** | Cα RMSD 0.35–0.44 Å; pocket side-chain RMSD ≤0.60 Å |
| Target–drug | Selectivity over related human glycosidases | **Direct measurement of non-exclusive binding; potency not ranked** | Same ligand co-crystallized in NAGA, GLB1, MYOGA; no matched affinity data exist in the sources used |

No docking score is presented as binding evidence. No literature/curated conclusion source
(Open Targets, DrugBank, ChEMBL, BindingDB, Wikipedia, PubMed, etc.) was used.

## 2. Data used and how processed

- **UniProt** REST: human GLA entry `P06280` (429-aa precursor; signal peptide 1–31, mature
  chain 32–429; active sites Asp170, Asp231; GH27 family; EC 3.2.1.22; lysosome) and sequences
  of NAGA `P17050`, GLB1 `P16278`, GBA `P04062`, GAA `P10253`. Files: `data/GLA_uniprot.txt`,
  `data/*.fasta`.
- **ClinVar** full archive `variant_summary.txt.gz` (459 MB, NCBI FTP), filtered to
  `GeneSymbol=GLA`, de-duplicated by `AlleleID` → 2,164 unique alleles (`data/GLA_clinvar.tsv`,
  `scripts_clinvar1.py`). Protein HGVS parsed from the `Name` field; clinical-significance and
  consequence buckets built locally (`results/gla_clinvar_annotated.tsv`).
- **gnomAD**: (i) v2.1.1 gene-level LoF constraint table
  (`gnomad.v2.1.1.lof_metrics.by_gene.txt.bgz`); (ii) r4 per-variant GLA data (1,704 variants)
  from the gnomAD browser GraphQL API (`data/gnomad_gla_variants.json`, `scripts_gnomad.py`).
- **RCSB PDB**: entry search via search/GraphQL APIs; coordinates downloaded as PDB text.
  GLA structures: DGJ-bound `3S5Y` (2.10 Å), `3TV8` (2.64 Å); apo `3GXN`, empty-site `3HG2`;
  product complex `3HG5`; substrate-mechanism set `3HG3`; earliest structure `1R46`.
  Related enzymes: NAGA `4DO5` (DGJ), GLB1 `3THD` (DGJ), MYOGA `7QQG` (DGJ), GBA `2NSX`
  (isofagomine), GAA `5NN5` (deoxynojirimycin). PDB-wide DGJ scan = 11 entries.
- **AlphaFold DB**: `AF-P06280-F1-model_v6.pdb` (covers residues 1–429).
- **PubChem PUG**: migalastat CID 176077, properties and 3-D SDF (`data/migalastat_*`).
- Structural calculations: Biopython (NeighborSearch, Superimposer, Shrake–Rupley SASA),
  RDKit (identity/stereochemistry), scipy (Mann–Whitney U, Fisher exact).
  Relative SASA uses standard Gly-X-Gly residue maxima; pocket = any protein heavy atom ≤4.5 Å
  from a DGJ heavy atom; putative H-bonds = donor/acceptor heavy-atom pairs ≤3.3 Å with
  element/role validation; ion pairs = DGJ N5 to Asp/Glu carboxyl O ≤4.0 Å.

## 3. Link 1 — GLA as the causal Fabry-disease target

### 3.1 Gene identity and disease annotation (raw record, not a conclusion source)
UniProt `P06280` annotates GLA as lysosomal alpha-galactosidase A (EC 3.2.1.22, GH27),
active-site residues **Asp170 and Asp231**, and its DISEASE block: "Fabry disease (FABRYD)
[MIM:301500]: An X-linked inborn error of glycosphingolipid catabolism due to lysosomal
alpha-galactosidase A deficiency ... accumulation of globotriaosylceramide (Gb3)". gnomAD
places the gene on chromosome X (X:100,652,791–100,662,913).

### 3.2 Human pathogenic variation is dominated by loss of function
From 2,164 unique GLA ClinVar alleles (`results/key_numbers.txt`):

| Clinical bucket | Alleles |
|---|---|
| Pathogenic (incl. 180 "Pathogenic/Likely pathogenic") | 835 |
| Likely pathogenic | 349 |
| **P/LP total** | **1,184** |
| Benign / likely benign | 324 |
| VUS | 482 |

P/LP consequence composition: **604 missense, 344 indel/frameshift, 143 stop-gained, 93
without protein annotation** (manual inspection shows these are canonical ±1/±2 splice-site
variants and multi-exon/gross deletions, e.g. `c.999+1G>T`, `c.194+1G>C`,
`c.19_369+582del`). Thus ≥580 of 1,184 P/LP alleles are unambiguous knockouts (frameshift,
nonsense, splice, gross deletion). Among 324 benign/likely-benign alleles the number of genuine
LoF variants is **zero**: the single stop-gained "likely benign" record is `p.Ter430=`, i.e.
the natural stop codon, not a truncation. 1,175 of the 1,184 P/LP records carry assertion criteria
(753 single submitter, 422 multiple submitters no conflicts; only 9 lack criteria). P/LP phenotype fields
are annotated to Fabry disease (858 exact "Fabry disease", plus 178 in mixed
"not provided|Fabry disease" terms, and additional cardiovascular/migalastat-response entries). Drug-response
("Migalastat response") phenotype entries were excluded from all counts.

### 3.3 Population constraint independently marks GLA as LoF-intolerant
gnomAD v2.1.1 constraint for GLA: **pLI = 0.9968; observed LoF = 0 vs expected 16.86
(oe_LoF = 0, upper bound 0.177); lof_z = 3.80; mis_z = 1.88**. In gnomAD r4 (1,704 GLA
variants pulled via API), only 27 high-confidence-LoF alleles exist in >1 million sampled
alleles (max allele frequency 5.0e-5; all singletons/ultra-rare), versus 13,834 observed
missense alleles — LoF is held at the detection floor by selection. For contrast, the closest
paralog NAGA has pLI = 0.0000 (oe_LoF upper 1.30).

### 3.4 Pathogenic missense maps to the buried protein core and catalytic pocket
Experimental structure `3S5Y` chain A models residues 32–421 (390 residues); AlphaFold v6
covers 1–429 and agrees with the crystal at **Cα RMSD 0.35 Å** (mature-chain mean pLDDT 97.8, minimum 50.4; no mature
residue below 50), justifying experimental-structure-based mapping.

- 604 P/LP missense alleles hit **233 unique residues (54% of the 429-aa protein)**; 225 of
  them fall in the crystallized mature chain.
- P/LP missense residues are far more buried than other residues: median relative SASA
  **0.003 vs 0.241** (Mann–Whitney U, one-sided p = **1.8e-29**); 80% vs 27% have relSASA <0.10.
- They are closer to the migalastat/galactose pocket: median distance 16.3 Å vs 21.8 Å
  (p = 2.5e-13). Enrichment near the ligand (Fisher exact, one-sided): ≤4.5 Å OR 10.1
  (p = 4.5e-3); **≤8 Å OR 14.0 (p = 6.1e-7)**; ≤12 Å OR 5.2 (p = 3.1e-8).
- The 14-residue DGJ pocket (Trp47, Asp92, Asp93, Tyr134, Cys142, Ala143, Lys168, **Asp170**,
  Glu203, Leu206, Tyr207, Arg227, **Asp231**, Met267) carries P/LP missense at **13 of 14
  sites** (all except Glu203), including both catalytic residues — Asp170Gly/Asn/His/Val and
  Asp231Gly/Asn/Val/Tyr are all classified pathogenic/likely pathogenic.
- Population control (gnomAD r4): residues that tolerate missense in the population but are
  never called pathogenic ("gnomAD only", n=109) are surface residues (median relSASA 0.255,
  27% buried), mirroring the benign set. The five ClinVar benign/likely-benign missense
  variants lie in the signal peptide (Gln2Leu, Leu3Pro), the C-terminal residue (Leu429Phe),
  or exposed/far-from-pocket sites Asn139 (relSASA 0.42, 12.3 Å from DGJ) and Thr385
  (32.7 Å from DGJ).
- The eight P/LP missense residues outside crystal coverage all fall in the signal peptide
  (positions 1–31), which AlphaFold marks low-confidence (mean pLDDT 49) — a disordered
  targeting segment where substitutions disrupt trafficking rather than folding.

### 3.5 Link-1 assessment
Evidence for: (i) Mendelian architecture — hundreds of independent LoF alleles, no benign LoF;
(ii) extreme population LoF intolerance; (iii) structural mechanism — pathogenic missense
concentrates in the buried fold and catalytic pocket, benign variation stays on the surface;
(iv) enzyme–substrate logic from the UniProt reaction (Gb3 hydrolysis) matching the accumulated
substrate. These are mutually independent data types converging on the same gene and mechanism.
Evidence against: none found; VUS/conflicting counts (482/131) reflect curation uncertainty,
not contradictory biology. **Strength: causal-level.** Honest gap: I did not re-derive
pedigree co-segregation or re-run enzyme-activity assays; those raw measurements sit behind
the ClinVar submitter interpretations, so the causal claim is reconstructed from archive-level
variation + constraint + structure rather than a fresh perturbation experiment.

## 4. Link 2 — migalastat engagement of human GLA

### 4.1 Drug identity is proven from structure, not asserted from a label
PubChem migalastat CID 176077: formula C6H13NO4, InChIKey `LXBIFEVIBLOUGU-DPYQTVNSSA-N`,
synonyms include 1-deoxygalactonojirimycin (DGJ). The PDB chemical component `DGJ` has the
same stereochemical SMILES and the same InChIKey (RDKit comparison: identical canonical
SMILES). Going further, I assigned stereochemistry directly from the crystallographic 3-D
coordinates in `3S5Y`, `3TV8`, `4DO5`, and `3THD`
(`AssignStereochemistryFrom3D`): every structure returns InChIKey
`LXBIFEVIBLOUGU-DPYQTVNSSA-N`. The ligand coordinates modeled as DGJ in the GLA crystals therefore encode
migalastat itself.

### 4.2 Direct binding: two independent co-crystals, full occupancy, converged chemistry
DGJ is present once per monomer in `3S5Y` (2.10 Å) and `3TV8` (2.64 Å) at occupancy 1.00
with well-ordered B-factors (21–35). Contact analysis (`results/dgj_contacts.csv`,
`dgj_hbonds.csv`, `dgj_saltbridges.csv`; 4.5 Å heavy-atom cutoff, H-bonds ≤3.3 Å):

- 12–14 pocket residues per site; 10–11 within 4.0 Å.
- Recurrent H-bond network across all four crystallographic sites (two chains × two crystals):
  DGJ **O2**–Asp231/Glu203/Arg227; **O3**–Lys168/Arg227; **O4**–Asp92/Lys168;
  **O6**–Asp93.
- In the higher-resolution `3S5Y`, the ring nitrogen **N5 forms an ion pair with catalytic
  Asp170 (2.73/2.75 Å)**. In `3TV8` the Asp170 side chain is not modeled past Cβ (disordered),
  so that interaction cannot be evaluated there — a data-completeness limitation, not a
  contradiction; Asp231–O2 (2.57–2.74 Å) is present in both crystals.
- The two independent structures place DGJ at ligand RMSD **0.24 Å** after protein alignment —
  independent convergence on one pose.
- Migalastat is a product mimic: after aligning `3HG5` (product α-D-galactopyranose complex)
  to `3S5Y`, DGJ and galactose overlap at symmetric nearest-atom RMSD **0.38 Å** (ring-center
  separation 0.59 Å). It occupies the catalytic galactose-recognition site, not a remote pocket.

### 4.3 Conformational effect relative to unbound enzyme
Cα/backbone superposition of DGJ-bound vs apo structures (`results/rmsd_pairs.csv`,
390 matched residues):

| Comparison | Cα RMSD (Å) | Backbone RMSD (Å) | Pocket side-chain RMSD (Å) |
|---|---|---|---|
| 3S5Y vs apo 3GXN | 0.436 | 0.503 | 0.565 |
| 3TV8 vs apo 3GXN | 0.353 | 0.410 | 0.599 |
| 3S5Y vs empty-site 3HG2 | 0.288 | 0.312 | 0.210 |
| Bound vs bound (3S5Y vs 3TV8) | 0.291 | 0.315 | 0.318 |

Mean pocket-residue Cα displacement is 0.25 Å (3S5Y vs 3GXN), smaller than the whole-chain mean
(0.33 Å); the largest movement is the flexible C-terminal residue 421 (3.2 Å), far from the
pocket. **Conclusion (direct measurement): DGJ binds a preorganized active site with no
detectable induced-fit backbone rearrangement at 2.1–2.7 Å resolution.** A pharmacological
chaperone "stabilizing" effect cannot be inferred from these static structures — that would
require thermal/proteolysis stability or folding assays, which I did not run (missing
observation).

### 4.4 Selectivity against related human glycosidases
Systematic PDB scan for component DGJ returns 11 entries; the human proteins are:

| Human enzyme (UniProt) | PDB (resolution) | DGJ occupancy | Contacts ≤4.5 Å / H-bonds ≤3.3 Å |
|---|---|---|---|
| GLA (P06280) | 3S5Y (2.10), 3TV8 (2.64) | 1.00 | 12–14 / 8–10 |
| NAGA α-N-acetylgalactosaminidase (P17050) | 4DO5 (1.51) | 1.00 | 12 / 8 |
| GLB1 β-galactosidase (P16278) | 3THD (1.79) | 1.00 | 14–15 / 8–10 |
| MYOGA myogenesis-regulating glycosidase (Q6NSJ0) | 7QQG (2.43) | 1.00 | 12–13 / 10–12 |

(A mouse galactocerebrosidase and several bacterial galactosidases complete the list.)

- **NAGA is the mechanistic control.** GLA and NAGA share 52.1% sequence identity; sequence-
  guided structural alignment (373 Cα, global RMSD 4.16 Å) superposes the 14 mapped pocket
  residues at 0.24–0.93 Å, with 11/14 identical residues (including Asp78/79, Lys154,
  Asp156, Arg213, Asp217). NAGA's DGJ H-bond pattern is essentially GLA's (N5–Asp156 2.71 Å,
  O4–Asp78, O6–Asp79, O2–Asp217), and the DGJ pose differs by only **0.47 Å**. This is
  independent structural confirmation of the binding mode — and direct evidence that
  migalastat is not selective against the closest human paralog at the binding level.
- **GLB1 (GH35)** binds DGJ with full occupancy in all four tetramer chains but via a
  Glu-based network (Glu129/Glu268/Tyr83/Tyr333); **MYOGA** likewise. All human DGJ partners
  are galactose-side hydrolases.
- **GBA (GH30) and GAA (GH31)** have no DGJ entry among 58 and 19 surveyed structures; their
  measured iminosugar complexes are glucose-configuration ligands (isofagomine in GBA `2NSX`;
  deoxynojirimycin/miglitol in GAA `5NN5`), with distinct contact sets (GBA: Glu235/Glu340/
  Asp127; GAA: Asp404/Asp518/Asp616). This is consistent with C4-stereochemistry discrimination
  but is **not** proof that DGJ cannot bind them — absence of a deposited structure is an
  absence of experiment.
- What cannot be concluded from any source used here: a quantitative selectivity ratio.
  Co-crystallization reports occupancy geometry, not Ki/Kd; a matched solution-affinity panel
  across GLA/NAGA/GLB1/MYOGA/GBA/GAA is the missing observation. Docking was attempted
  (AutoDock Vina/smina) but no buildable binary/wheel exists in this environment; in any case
  a docking rank would be labeled prediction and could not substitute for that measurement.

### 4.5 Link-2 assessment
Direct, replicated, full-occupancy X-ray co-crystals with an independently verified ligand
identity establish **direct physical engagement of GLA by migalastat**, with a defined pocket,
residue-level interaction network (including the catalytic Asp pair), product-like pose, and
a measurable "no induced fit" conformational result. The same quality of evidence shows
engagement of at least three additional human glycosidases, so any claim of narrow target
selectivity is unsupported. **Strength of the GLA engagement: direct measurement; of
selectivity: direct measurement of multi-enzyme binding (non-exclusive), with potency ranking
explicitly unresolved.**

## 5. What the evidence does not support (kept weak on purpose)
- No claim of binding affinity, residence time, cellular occupancy, or chaperone-mediated
  enzyme rescue — no such raw measurements were available to these commands; structural
  occupancy is not affinity.
- No claim that GBA/GAA do not bind migalastat — only that no DGJ co-crystal is deposited and
  their measured iminosugar ligands are glucose-configured.
- No docking-derived "binding" statement, no epitope-model interfaces, no correlation-to-cause
  leap. ClinVar is treated as an archive of submitted variants/interpretations, and the
  "migalastat response" phenotype tags were not used as evidence.
- Link-1 causality is reconstructed from public archive and structure data; individual-level
  pedigree segregation and enzyme assays were not re-executed.

## 6. Reproducibility
- Scripts: `/app/analysis/scripts_clinvar1.py`, `scripts_gnomad.py`,
  `scripts_structure_features.py`, `scripts_contacts.py`, `scripts_rmsd.py`,
  `scripts_pose.py`, `scripts_align.py`, `scripts_contacts_other.py`.
- Key outputs: `results/key_numbers.txt`, `gla_clinvar_annotated.tsv`,
  `residue_features_labeled.csv`, `residue_features_final.csv`, `dgj_contacts.csv`,
  `dgj_hbonds.csv`, `dgj_saltbridges.csv`, `rmsd_pairs.csv`, `per_residue_ca_displacement.csv`,
  `pocket_mapping.csv`, `dgj_cross_enzyme_summary.csv`, `gnomad_gla_variants.csv`.
- Raw data snapshots: `/app/analysis/data/` (ClinVar gzip, UniProt text/FASTA, gnomAD
  constraint + API JSON, 17 PDB files, AlphaFold PDB, PubChem SDF/JSON, RCSB API JSON).
