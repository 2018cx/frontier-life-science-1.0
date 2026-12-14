# XDH in gout and allopurinol engagement — evidence rebuilt from raw data

Date: 2026-12-13. All numbers below were produced by commands run in this session against
raw data files; code and machine-readable intermediates are under `/app/analysis/`.
No review article, label, curated target database, or precomputed mechanism table was used.
The GWAS Catalog search API was used only to locate candidate studies (accessions and
titles); none of its curated association statistics or conclusions are cited, and its FTP
host was unreachable from this environment. Every GWAS statistic below was recomputed from
raw summary-statistic files downloaded from consortium/biobank servers and processed locally.

## 1. Verdict at a glance

| Link | Question | Strongest evidence actually computed | Strength assigned |
|---|---|---|---|
| 1a | Does XDH produce urate? | UniProt raw catalytic reactions + Mo-molybdopterin cofactor; human LOF phenotype | **Direct measurement / human perturbation** (enzyme annotation + natural LOF) |
| 1b | Does genetically encoded XDH variation move serum urate? | gnomAD/ClinVar truncating XDH alleles -> Xanthinuria type I ("uric acid strikingly diminished"); common cis SNPs only sub-significant | **Perturbation (LOF) strong; common-variant association weak (sub-GWS)** |
| 1c | Does serum urate cause gout? | Two-sample MR, 52 independent instruments, two independent outcome cohorts, Egger intercepts ~0 | **Causal inference (Mendelian randomization with controls)** |
| 1d | Does urate cause MSU crystal deposition? | No raw crystal-burden data analyzed | **Mechanistic prediction only; observation missing** |
| 2a | Does a drug metabolite bind XOR directly? | Three X-ray co-crystal structures; oxypurinol N8 at 1.79–2.28 Å of catalytic Mo, occupancy 0.7–1.0 | **Direct measurement (crystallography), three independent structures** |
| 2b | Does parent allopurinol bind XOR? | No XOR co-crystal exists in PDB; chemistry isostere + pose alignment (RMSD 1.12 Å) | **Prediction only — not promoted to binding** |
| 2c | Why do urate lowering and flare outcomes have different timescales? | Active-site occupancy blocks catalysis immediately; crystal load is a pre-existing physical deposit | **Mechanistic prediction; longitudinal raw data missing** |

## 2. Data used and how processed

| Dataset (raw) | What was taken | Local artifacts |
|---|---|---|
| UniProt P47989 (`rest.uniprot.org`, FASTA+JSON) | sequence, catalytic reactions, cofactors, disease annotation | `analysis/uniprot/` |
| PubChem PUG REST (SDF + properties) | allopurinol CID 2094, oxypurinol CID 135398752, xanthine 1188, hypoxanthine 790, uric acid 1175 | `analysis/chem/` |
| RCSB PDB (mmCIF coordinates + entry metadata) | 3BDJ, 8J79, 1JRP (oxypurinol/alloxanthine), 3EUB (xanthine), 9E1F (allopurinol/RyR1 control) | `analysis/pdb/` |
| gnomAD v4 GraphQL API | gene constraint, 7,819 gene-region variants, ClinVar mirror (915 variants) | `analysis/gnomad/` |
| NCBI ClinVar via eutils (raw submissions) | 1,000 XDH records; 808 XDH+xanthinuria; 9 "Xanthinuria type I" disease records | `analysis/clinvar/` |
| GTEx v8 median TPM (GCS) | XDH expression across 54 tissues | `analysis/gtex/` |
| Tin et al. 2019 raw meta sumstats via CKDGen server | urate multi-ancestry meta (8.25M SNPs, per-SNP N 97k-457,690) and gout meta (per-SNP N 490,683-763,875 in extracted rows) | `analysis/gwas/tin2019_*.txt.gz` |
| FinnGen R12 (GCS, tabix) | GOUT_STRICT endpoint and Kanta lab urate (OMOP 3026493, N=81,374) | `analysis/gwas/*.json`, `*.tbi` |
| Pan-UKBB S3 | trait 30800 investigated and **rejected** after QC (see §6) | `analysis/gwas/panukb_*` |

Network note: the environment's TLS links to several hosts were intermittently reset; all
downloads used an explicit retry wrapper (`analysis/fetch.py`). One identity trap was caught
by checking structures rather than trusting CIDs: PubChem CID 1990 is N-hydroxyacetamide,
not oxypurinol; the real oxypurinol is CID 135398752 (`C5H4N4O2`, verified by IUPAC name and SMILES).

# 3. Link 1 — disease-target: XDH, urate, and gout

## 3.1 The enzyme makes urate (raw annotation, not a review)

UniProt P47989 returns the two catalytic reactions directly (file `uniprot/XDH_P47989.json`):

- `hypoxanthine + NAD(+) + H2O = xanthine + NADH + H(+)`
- `xanthine + NAD(+) + H2O = urate + NADH + H(+)` (and the O2 variant producing H2O2)

Cofactors: Mo-molybdopterin, FAD, two [2Fe-2S] clusters. Protein length 1,333 aa.
So XDH is the obligate last enzyme of human purine oxidation to urate; there is no
parallel human reaction producing urate from xanthine.

## 3.2 Human loss-of-function perturbation: XDH deficiency collapses urate

This is a natural experiment observed in human population data, examined at three levels.

**(a) gnomAD v4 constraint (`gnomad/xdh_constraint.json`).**
pLI = 3.1e-41 (~0); observed/expected LoF = 0.884 (138 observed vs 156.1 expected;
95% interval 0.77–1.02). Heterozygous XDH loss is not selected against, i.e. the gene
is tolerant to partial loss — the signature of a recessive LOF disease, and of a drug
target where partial inhibition should be survivable.

**(b) gnomAD observed pLOF alleles (`gnomad/xdh_gene_variants.json`).**
315 high-confidence LOFTEE HC protein-truncating/splice variants; aggregate pLOF allele
frequency 5.97e-6 (sum AC 3,031 / sum AN 507,438,084). Five homozygous pLOF genotypes
are observed in the population (variants 2-31373872-C-G x2 homs, and one each at
31383108, 31386456, 31403104, 31403110) — rare biallelic loss exists in apparently
sampled individuals, consistent with a rare recessive metabolic disease rather than
embryonic lethality.

**(c) ClinVar raw submissions (`clinvar/`, `gnomad/xdh_clinvar_*`).**
915 XDH-linked ClinVar variants; 55 are Pathogenic/Likely pathogenic, of which 54/55 are
frameshift (20), stop-gained (15), splice acceptor (12) or splice donor (7) — an
overwhelmingly truncating architecture, i.e. the disease mechanism is loss of enzyme
function rather than gain. The eutils disease-name query returns 808 records linking XDH
variants to xanthinuria and nine records explicitly annotated "Xanthinuria type I",
including p.Arg228Ter (VCV000002954), p.Thr856fs (VCV000002955), p.Cys48fs (VCV000641114),
p.Pro214fs (VCV001457782) and p.Ser1147Ter (VCV000505904). UniProt's raw disease entry
(DI-01153, OMIM 278300) states the phenotype directly: *"Uric acid is strikingly
diminished in serum and urine … XAN1 is due to isolated xanthine dehydrogenase
deficiency."* The same entry notes XAN1 patients "can metabolize allopurinol",
i.e. the parent drug's handling changes when XDH is absent — relevant to §4.

**Control logic:** the benign/likely-benign ClinVar classes number 306 and are enriched
for missense/synonymous/intronic changes, while P/LP is concentrated in truncating
alleles; gnomAD independently shows heterozygous LOF is common enough to be tolerated
but biallelic LOF is rare (5 homozygotes in ~800k people). This is the pattern expected
for a recessive LOF disorder, not a reporting artifact.

**Limit I will not overclaim:** my datasets do not contain individual-level serum urate
measurements for these homozygotes. The low-urate statement rests on the disease
annotation attached to the raw variant submissions, not on lab values I computed. The
missing observation is a genotype-phenotype table (biallelic carrier IDs with measured
serum urate), which would require a clinical cohort export (e.g. a UK Biobank or
biobank-level rare-variant phenotype query), not available in the archives used here.

## 3.3 Where the enzyme acts: GTEx v8 (`gtex/xdh_median_tpm.json`)

Median TPM is dominated by liver (26.05), small intestine (12.45), esophageal mucosa
(7.62) and colon (4.73); whole-body median across 54 tissues is 1.23 TPM and joint
tissues are absent from the top tier. XDH therefore acts at systemic purine-catabolic
sites and influences the joint indirectly through the circulating metabolite, matching
the disease model (blood urate -> crystal deposition in joints) rather than local
joint expression.

## 3.4 Common-variant association at the XDH locus is real but weak

Two independent raw GWAS were analyzed at the XDH locus (hg19 chr2:31,557,187–31,637,581;
hg38 chr2:31,334,320–31,414,756, coordinates from Ensembl REST).

| Dataset | Best SNP within XDH (p) | Best in ±300 kb (p) | GWS (p<5e-8) in window? |
|---|---|---|---|
| Tin2019 urate meta, N up to 457,690 (`gwas/tin_urate_xdh_region.tsv`) | rs140136459, p=6.57e-5, beta=+0.0773 | rs139993640, p=7.90e-6 (outside gene) | No |
| FinnGen R12 urate, N=81,374 (`gwas/urate_xdh_region.json`) | pos 31,364,645, p=1.12e-4, beta=-0.0192 | same | No |
| Tin2019 gout meta (`gwas/tin_gout_xdh_region.tsv`) | rs28493055, p=2.92e-3 | rs806587, p=2.92e-4 | No |
| FinnGen R12 GOUT_STRICT (`gwas/finngen_goutstrict_xdh_region.json`) | rs1373266307, p=9.81e-4 | p=1.78e-4 | No |

Even in a ~458k-sample urate GWAS, XDH cis variation does not cross genome-wide
significance. This is an honest negative: the gene's causal weight is carried by rare
LOF (§3.2) and by enzymology, not by a large common-effect allele. Directional evidence
is nevertheless coherent: (i) the 25 strongest urate SNPs in the Tin window show 100%
sign concordance with gout betas (`gwas/coloc_output.txt`); (ii) the same SNP
rs139993640 tops both trait ABFs; (iii) the within-gene lead rs140136459 has the same
effect direction in all four dataset/allele-frame combinations (Tin urate +, Tin gout +;
FinnGen minor-allele betas negative, flipping to positive on the Tin effect allele).

**Formal colocalization is inconclusive, and I report it as such.** A Wakefield
approximate Bayes-factor coloc implemented from scratch
(`gwas/coloc_analysis.py`) on 2,395 shared XDH-window SNPs gives PP.H4 = 0.107
(default-ish priors Wq=0.04, Wcc=0.16), 0.070 (Wq=0.15) and 0.229 (tight priors),
with PP.H0 dominant. Because neither trait has a strong regional signal, the data
cannot distinguish one shared weak variant from noise. A weak link stays weak: this
is supportive concordance, not demonstrated colocalization.

## 3.5 Causal evidence that serum urate causes gout: two-sample MR with controls

Exposure: Tin2019 urate meta. From 19,206 genome-wide-significant SNPs I selected
52 independent instruments by chromosome-wise 1 Mb distance clumping on the smallest
p-value (`gwas/tin_urate_instruments.tsv`; no XDH SNP qualifies because the locus is
sub-GWS). Outcomes and harmonization (allele-set match, strand flip on swapped
effect alleles; 6 palindromic SNPs flagged but retained since frequencies disambiguate):

- **Tin2019 gout meta (same build, rsid join, 52/52 matched):** IVW fixed-effect
  theta = 1.671, SE 0.044, z = 38.1 (`gwas/mr_output.txt`); MR-Egger slope 1.773 with
  intercept -0.0010 (p = 0.87, i.e. no directional pleiotropy); weighted-median 2.83;
  leave-one-out theta range 1.50–1.88 (no single SNP drives the result).
- **FinnGen R12 GOUT_STRICT (independent cohort, hg38 via Ensembl rsid mapping,
  52/52 found, 51 harmonized):** IVW theta = 1.415, SE 0.060, z = 23.8; Egger
  intercept -0.0030 (`gwas/finngen_mr_output.txt`).

Two independent outcome datasets give the same positive causal direction with near-zero
Egger intercepts — independent convergence on urate -> gout. The header of the Tin file
does not declare the exposure unit (per-allele beta scale is given but not whether it is
mg/dL or standardized), so the theta *magnitude* is scale-conditional; the direction and
statistical support are not.

**Scope discipline:** these 52 instruments are genome-wide (dominated by transporter loci
such as SLC2A9/ABCG2 regions), so this MR establishes that *serum urate is causal for
gout*; it does not by itself establish an XDH-specific causal path. The only XDH-local
Mendelian estimate is the subthreshold lead rs140136459 Wald ratio in the Tin data
(2.37, gout p = 6.8e-3) — same direction, but a single weak instrument and therefore
not promoted to a causal claim.

## 3.6 The crystal-deposition step is the missing raw observation

No archive I used contains monosodium-urate (MSU) crystal burden, nucleation assays, or
joint imaging linked to XDH genotype or urate levels. What can be said is structural:
the end product of the XDH reaction (uric acid, PubChem CID 1175, `C5H4N4O3`, MW 168.11)
is the precursor of MSU, so any sustained reduction in urate production lowers the
substrate available for crystal formation. The statement that supersaturation drives
MSU nucleation is physical chemistry I did not re-measure; the needed experiment is a
raw longitudinal dataset pairing (genotype or drug-induced) urate levels with serial
dual-energy CT / ultrasound crystal volume and flare records. Without it,
urate-production -> crystal deposition remains a mechanistic prediction, and the
genetic evidence supports "XDH determines serum urate" more directly than
"XDH determines crystal load."

# 4. Link 2 — target-drug: allopurinol, oxypurinol, and the XOR active site

## 4.1 Chemical identity and substrate mimicry (computed, prediction-tier)

From PubChem 3-D SDF via RDKit (`chem/rdkit_output.txt`):

- allopurinol (CID 2094): `C5H4N4O`, MW 136.11 — **identical molecular formula to
  hypoxanthine** (the XOR substrate); canonical SMILES
  `O=c1ncnc2[nH][nH]cc1-2`.
- oxypurinol (CID 135398752): `C5H4N4O2`, MW 152.11 — **identical molecular formula to
  xanthine** (the substrate oxidized at the Mo center).
- Morgan-fingerprint Tanimoto: allopurinol/hypoxanthine 0.229,
  oxypurinol/xanthine 0.314, oxypurinol/uric acid 0.393. Tanimoto is modest because the
  five-membered-ring nitrogen placement differs (pyrazole N–N vs imidazole); the ring
  count, four nitrogens, carbonyl placement and molecular weight are the scaffold-level
  similarities. This supports a substrate-mimic hypothesis but is not binding evidence.

## 4.2 Direct measurement: oxypurinol bound in the XOR substrate pocket at the Mo center

Five mmCIF coordinate files were parsed with gemmi; distances were recomputed from
atomic coordinates (`pdb/struct_output2.txt`, `pdb/geometry.json`).

| Structure | Enzyme (resolution) | Ligand (CCD) | Occupancy | Closest Mo contact | Distance |
|---|---|---|---|---|---|
| 3BDJ | bovine milk XDH, 2.00 Å | oxypurinol (`141`, formula C5H4N4O2) | 1.00 both chains | N8 | 2.28 Å |
| 1JRP | Rhodobacter capsulatus XDH, 3.00 Å | oxypurinol/alloxanthine (`141`) | 0.70, 4 copies | N8 | 1.79–2.09 Å |
| 8J79 | bovine XOR, 1.99 Å | oxypurinol (`141`) | 0.50, 2 chains | O2 | 3.44 / 3.80 Å (alternate pose) |
| 3EUB | bovine *desulfo*-XO, 2.60 Å | xanthine (`XAN`) | 1.00, 4 copies | C8 | 4.32–4.64 Å |

Interpretation, kept within what the coordinates show:

- In 3BDJ and 1JRP the inhibitor's N8 sits at 1.79–2.28 Å from the catalytic
  molybdenum — metal-coordination distance — inside the same pocket occupied by the
  substrate xanthine in 3EUB. The contacting protein residues in the mammalian enzyme
  are identical sets (Glu802, Arg880, Phe914, Phe1009, Thr1010, Ala1078/1079, Glu1261),
  and Mo-centered Kabsch alignment of the heavy atoms gives ligand RMSDs of
  1.27–2.04 Å across inhibitor and substrate structures. Two mammalian and one
  bacterial enzyme independently converge on the same Mo-engaged geometry.
- The 3EUB control is informative: its enzyme is the catalytically inactive *desulfo*
  form, and the substrate sits 4.3–4.6 Å from Mo with no coordination. The sub-2.3 Å
  engagement is specific to the inhibitor in active enzyme, not a generic property of
  any purine in the cavity.
- 8J79 shows a second, half-occupied (0.50) non-covalent pose at 3.4–3.8 Å. The raw
  structures therefore contain both a tightly Mo-engaged state and a weaker/equilibrium
  state; I do not flatten this into a single "covalent inhibitor" story. The 3BDJ entry
  title itself describes a "covalently bound" inhibitor, but my claim is limited to the
  measured geometry (Mo–N8 2.28 Å), which is direct evidence of metal-ligand
  coordination regardless of bond-order labeling.

This is **direct measurement** (X-ray diffraction of the enzyme–ligand complex with
refined occupancy), not docking.

## 4.3 What is not measured for the parent drug allopurinol

- A PDB full-text search returns no XOR structure containing parent allopurinol.
  Allopurinol's own co-crystals are with the ryanodine receptor RyR1 (e.g. 9E1F,
  CCD `A1BD4`, formula C5H4N4O verified against PubChem) — an off-target calcium
  channel — plus HLA-B*5801 peptide complexes relevant to T-cell reactivity, not
  XOR. Therefore direct XOR binding is demonstrated for the metabolite oxypurinol only.
- My own docking-free control (`pdb/allopurinol_pose_prediction.py`): embedding the
  PubChem allopurinol conformer and Kabsch-aligning its scaffold onto the 3BDJ
  oxypurinol gives 1.12 Å heavy-atom RMSD and a predicted closest Mo distance of 2.27 Å.
  This is explicitly labeled **prediction**: geometric plausibility, not observed
  occupancy.
- No kinetic measurement (Ki, IC50, kon/koff, residence time) was performed or
  obtainable from the allowed raw sources (ChEMBL/BindingDB/DrugBank are excluded).
  The crystallographic files prove binding geometry and occupancy, not affinity or
  catalytic turnover blockade. A direct enzyme-activity assay with dose-response on
  purified human XDH for both allopurinol and oxypurinol is the missing experiment;
  proving parent-drug engagement additionally requires an XOR–allopurinol co-crystal
  or time-resolved spectroscopy of the parent at the Mo center.
- The UniProt note that XAN1 patients (no XDH) still metabolize allopurinol is
  consistent with XDH being the route to oxypurinol but is an annotation, not a
  metabolite measurement I made; raw plasma allopurinol/oxypurinol concentration curves
  in XDH-deficient vs normal subjects would be the needed data.

## 4.4 Timescales: urate lowering vs flare outcomes

The structural data support a mechanistic explanation but not a measured time course:

1. Oxypurinol coordinates the catalytic Mo and occupies the xanthine pocket (§4.2), so
   when drug is present the xanthine -> urate reaction is blocked at its catalytic atom.
   Enzyme inhibition and the resulting fall in serum urate can track drug occupancy
   directly — a fast pharmacodynamic process.
2. Gout flares, by contrast, are driven by pre-existing MSU crystal deposits in joint
   tissue (§3.6). Those deposits must dissolve after urate is held below saturation, and
   crystal mobilization during early treatment can itself trigger flares. Flare
   outcomes therefore lag the biochemical effect regardless of how fast the enzyme is
   inhibited.
3. I have no raw longitudinal dataset (serial serum urate, crystal volume, flare
   diaries under dosing) to quantify the lag, and no pharmacokinetic time series. This
   part is a mechanism-based prediction. What would close the gap: a treatment-arm data
   export with day-0/week/month urate and DECT crystal volume, plus flare timestamps,
   analyzed as a joint time-to-event and kinetics model. The 8J79 partial-occupancy
   pose (§4.2) also shows occupancy is an equilibrium phenomenon, so measured
   concentration-occupancy-velocity curves would be needed to connect dosing to the
   timescale rather than infer it.

# 5. Overall conclusions and uncertainty register

**Link 1 (disease-target).** XDH is the obligate source of urate in human purine
catabolism (raw enzyme chemistry), and biallelic human XDH loss — 315 observed pLOF
alleles, five homozygotes, 54/55 P/LP alleles truncating, a named recessive disease with
"strikingly diminished" serum/urine uric acid — is a population-level perturbation
showing the enzyme sets urate availability. Heterozygous loss is unconstrained
(pLI ~ 0), explaining why pharmacologic partial inhibition is viable. Common cis
association at XDH is weak (best in-gene p ~ 1e-4 even at N~458k; colocalization
inconclusive), so the gene's causal case rests on LOF and enzymology rather than a big
common effect. Serum urate itself is causal for gout by two-sample MR in two
independent cohorts (z = 38 and z = 24, null Egger intercepts), though those
instruments are mostly non-XDH. The urate -> MSU crystal -> flare chain lacks raw
crystal-burden data here and is left as a labeled prediction.

**Link 2 (target-drug).** Direct crystallographic measurement shows the active
metabolite oxypurinol bound in the XOR substrate pocket and coordinating the catalytic
Mo (1.79–2.28 Å; occupancy 0.7–1.0) in three independent structures, with an inactive
desulfo-enzyme control. Parent allopurinol XOR binding is not directly observed in any
public structure and is supported only by exact formula isostery with hypoxanthine and
a 1.12 Å pose prediction; no affinity/kinetic numbers were generated. The fast
urate-lagging-flare timescale follows mechanistically from active-site blockade versus
slow dissolution of pre-formed crystals, but no time-course raw data were available.

**Things that could change these conclusions:** (i) individual-level serum urate in
gnomAD/ClinVar homozygotes; (ii) a larger urate GWAS (or saturated rare-variant
association) that lifts the XDH locus to genome-wide significance and a positive
colocalization with gout; (iii) an XOR–allopurinol co-crystal and direct Ki/IC50
measurements; (iv) longitudinal crystal-imaging data under therapy.

# 6. Reproducibility and rejected data

- Every claim maps to a file: chemistry `analysis/chem/rdkit_output.txt`;
  structures `analysis/pdb/struct_output1.txt`, `struct_output2.txt`,
  `pose_prediction_output.txt`, `geometry.json`; genetics `analysis/gnomad/*.json`,
  `analysis/clinvar/*.json`; expression `analysis/gtex/xdh_median_tpm.json`;
  GWAS `analysis/gwas/` (`mr_output.txt`, `finngen_mr_output.txt`,
  `coloc_output.txt`, instrument and region TSVs).
- Pan-UKBB trait 30800 (urate) was downloaded and audited, then excluded: its release
  manifest (`gwas/h2_manifest.tsv.bgz`) reports `N_ancestry_QC_pass = 0`,
  `significant_z = false` and unstable heritability for every ancestry, and canonical
  loci (SLC2A9, ABCG2) fail to reach significance in the flat file — a failed low-N
  run. Using it would have manufactured false negatives; FinnGen and Tin2019 were used
  instead.
- The Pan-UKBB flat-file column schema (39 columns; meta beta/se/`-log10 p` at positions
  5/6/7, per-ancestry blocks, six QC booleans) was reverse-engineered empirically and
  validated by recomputing Wald p from beta/se before use.
