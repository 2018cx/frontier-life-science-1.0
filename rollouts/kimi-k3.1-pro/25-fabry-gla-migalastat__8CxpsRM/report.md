# GLA in Fabry disease and direct engagement by migalastat

## Bottom line

| Link | What the raw data support | Evidence grade | What this analysis does **not** establish |
|---|---|---|---|
| **GLA -> Fabry disease** | GLA is the human alpha-galactosidase-A gene. Many coding variants, including nonsense, frameshift and missense changes, are recurrently annotated pathogenic for Fabry disease. Their coding consequences distribute across GLA's X-linked locus and the mature enzyme, including most measured ligand-pocket residues. Population non-occurrence contrasts with frequent/conflicting alternatives. | **Association + curated independent convergence**, with perturbed-protein diversity supporting coherence; not a new causal experiment | This is not a de-novo segregation study, an unbiased human genetic association study, or direct GLA-enzyme loss in Fabry patients. ClinVar is an interpreted resource used here as indexed raw observation records, not as a causal publication. |
| **migalastat -> human GLA** | Two separate deposited crystallographic complexes contain the exact stereo-identical compound at the GLA active pocket. I measured the spatial interface, occupancy and deposited map at ligand atoms; control structures without DGJ establish a small-main-chain rather than large-folding contrast. | **Direct measurement at atomic level**, with two protein-chain sites and an additional deposited complex | A crystal complex does not yield an equilibrium affinity, in-cell engagement, clinical activity, or catalytic stabilization by itself. |
| **Selectivity and conformational effect** | The same compound directly engages the homologous human NAGA pocket. It is therefore **not selective for GLA to the extent that exclusive GLA binding is falsified**. GLA-bound and apo structures chiefly differ locally; core C-alpha shifts are well below 1 A. | **Direct counterexample to exclusivity; static structural comparison for conformation** | Untested glycosidases and changes in solution, at native oligomer interfaces, as motion, or at physiological pH remain unmeasured here. |

Snapshot date: **2026-12-17**. The complete command output for the final checks is `analysis/audit_results_stdout.log`; main raw files are under `data/raw/`. Links below are source URLs, not literature-backed mechanistic annotations.

## Acquisition and processing

### Provenance controls

UniProt P06280 has 429 residues. Its `SIGNAL` is 1..31 and its mature chain starts at 32. The experimentally observed first residue, Leu32, indicated the remaining cleavage interval from the P06280 precursor. I did **not** add 31 to deposited PDB residue numbers: raw structure residues match P06280 positions exactly. In substitution map terms, the C-terminus of the deposited coordinate model is residue 421 of P06280; it is *not* the mature-chain C-terminus at position 429 introduced by adding 31.

RefSeq NM_000169.3 provides a 1,290-nt CDS; its translation agrees exactly with P06280's 429 aa, and seven exon records are given in the RefSeq record. A preliminary Ensembl expanded-lookup translation/exon boundary was not self-consistent and was not used to generate the final map. This data-choice and its consequence are disclosed because a four-base interval mismatch contaminated that preliminary path. RefSeq exon intervals and ClinVar's own NM_000169 numbering were used instead, avoiding manufactured disagreements.

Protein coordinates and the PDB authoring mapping were parsed in Gemmi from mmCIF. For 3S5Y, 3GXN, 3HG2 and 1R46, each chain-A author residue identity at one of 390 shared positions matched P06280: **zero mismatches**. Gemmi/Biopython, RDKit, NumPy/Pandas and custom scripts were used; arbitrary claims were never used as coordinates. Raw file hashes in the audit protect against silently conflating datasets.

ClinVar records were found using a gene query limited to pathogenic/likely-pathogenic classifications, expanded to raw ESummary records, filtered for GLA gene 2717, and de-duplicated by **accession**. A variant accession may have multiple protein projections, so those are separately described as projections, not additional alleles. Large CNVs were not coded into the protein map. Exact reference residue matching excluded non-canonical projections; **594 P/LP missense projections at 237 P06280 positions** (noncanonical long projections were dropped) passed with zero mismatches, not merely a parser selecting all `X123Y` strings.

### Population controls

gnomAD v4.1 genome and exome v4.1 `sites.chrX.vcf.bgz` were accessed by indexed HTTP range fetch with pysam, not by curated variant summaries. GLA interval alleles were joined to ClinVar SPDI alleles, tolerating only the insertion anchor convention (position +/− 1 bp with identical ref/alt). Twelve hundred ninety simple, anchored SNV/indel records could be evaluated; haplotypes, CNVs and unlocalized records were excluded from this denominator. This is an **observation/absence control, not an allele-frequency definitive zero**. Filters, ascertainment, technical limitations and unspecified coverage were not fully modeled beyond dropdown-read AN and AC.

### Chemical and structural controls

PubChem CID 176077 was obtained by compound-name identity, yielding `C6H13NO4` and full stereochemical InChIKey `LXBIFEVIBLOUGU-DPYQTVNSSA-N`. RDKit independently calculated that formula and key from its SDF. The PDB component **DGJ ideal coordinate SDF**, also obtained as a coordinate model before examining accompanying annotation, independently produced the same full InChI and InChIKey. **Correct stereoisomer identity is therefore computational, not a drug-name assumption**.

I searched RCSB by P06280 protein sequence and independently by the exact DGJ InChIKey over all entries. The exact chemical-key search returned **11 structures** (`3S5Y,3THD,3TV8,4CU8,4D1J,4DO5,4FNS,4UFM,6EUH,6TSH,7QQG`). Direct atom parsing found DGJ in 3S5Y, 3TV8 and human NAGA 4DO5. No docking result is promoted to observed binding.

RCSB metadata provided experimental technique and resolution, but pockets and shifts were computed from coordinates. Exceptions to a same-residue comparison, explicit treatment of deposited alt-locations, deposition space group, apo controls and potential crystallographic artifacts were recorded by the analysis. The main contact calculation uses a DGJ atom's **own protein chain**, avoiding confusing dimer-related or packing contacts with its intrachain binding site.

## 1. Disease -> target: what can be said about Fabry disease and GLA?

### Evidence from raw sequence and indexed variants

This requested GLA ESummary returned **1,400** accessions. **1,200** records have P, LP, or P/LP aggregate germline classification: 789 single-submitter, 366 multiple-submitter/no-conflict and 45 without assertion criteria. **1,278** of all selected records explicitly name Fabry-disease-associated phenotype labels. These numbers are annotations from submissions, not counts of independently phenotyped patients. Broad CNVs spanning many genes were retained in the summary but not converted to GLA-only causal alleles.

Among 1,290 anchored simple SNV/indel accessions are 1,092 P/LP records. Final raw functional classification (some splice/intronic records are grouped as “other”) includes 578 missense, 298 frameshift, 112 stop-ending nonsense, 32 in-frame indel, plus other SNV/splice records. This dominance of whole-protein truncating coding consequences across the locus is qualitatively consistent with loss of a required GLA product rather than a single hotspot. It does not by itself demonstrate correct molecular function in every individual carrier.

Nonsense frameshift and stop-ending variants are located in both the 31-aa signal and the mature-chain intervals. The report uses precursor residue numbering; mature chain starts at 32 (UniProt annotated CHAIN 32..429 vs sole three-dimensional residue positions). These changes cannot be assigned a folded-domain geometry as if they were missense substitutions.

The seven exon distribution for P/LP first-observed NM_000169 HGVS start is 176, 124, 150, 82, 169, 188 and 208 in exons 1..7 respectively. These **share human-provided accession indexing and ascertainment with ClinVar**, so they are not seven independent epidemiological samples.

### Protein sequence and three-dimensional map

![Reference-matched ClinVar variants mapped onto the ligand-bound GLA sequence](variant_map.svg)

P06280 marks Asp170 and Asp231 as active-site residues. These are also directly visible as short DGJ contacts in my own structural measurements, not inferred from an epitope prediction. The complete 5-A own-chain shell in both 3S5Y chains has fifteen residues: Trp47, Asp92, Asp93, Tyr134, Cys142, Ala143, Lys168, Asp170, Glu203, Leu206, Tyr207, Arg227, Asp231, Asp266 and Met267. Thirteen of these fifteen have at least one reference-matched P/LP substitution; at this calculation, no P/LP missense was mapped specifically to Glu203 or Ala143.

Not all clinical substitutions directly contact the ligand. Of **227** reference-matched P/LP missense sites with atom coordinates in the 3S5Y chain-A model, many are outside the immediate pocket. An isolated-coordinate monomer was recomputed with Shrake-Rupley solvent accessibility on chain A. Using simply a relative area ratio threshold (not an energy measurement), the 227 sites comprised **199** at ratio <=0.2, **19** at 0.2–0.5 and **9** above 0.5. Supporting files: `data/derived/GLA_pathogenic_site_monomerSASA.tsv`, `data/derived/ClinVar_GLA_missense_all.tsv`.

This distribution is compatible with folding/stability/trafficking susceptibility across the protein and warrants a separate per-variant functional test. It **does not** mean all other substitutions affect only the same pocket, that every buried substitution is fluorescent-detected thermolabile, or that sequence conservation predicts pathogenicity of a particular residue. Coordinates needed for individual regions such as a proposed domain-2 region must be supplied from actual UniProt numbering; the correct comparison does not add 31 to the already-P06280 PDB numbering.

### Population contrast, and evidence against over-calling

| Exact SPDI allele queried | P/LP observed / 1,092 | Non-P/LP observed / 198 | P/LP with AF > 1e-4 | Non-P/LP with AF > 1e-4 |
|---|---:|---:|---:|---:|
| gnomAD v4.1 genomes | 6 | 33 | 1 | 3 |
| gnomAD v4.1 exomes | 54 | 63 | 0 | 4 |

Examples demonstrate why the classification cannot alone be called causality. `S126G`, a conflicting classification, has exome AC=619/AN=1,095,261 (AF=0.000565). `R363H`, with P/LP aggregate status, has genome AC=14/AN=111,964 (AF=0.000125) and exome AF=0.0000155. `c.1000-22C>T`, called benign, is frequent in genomes (AF=0.329) and exomes (AF=0.188). The frequency contrast is strong as descriptive support; it does not correct for ancestry, penetrance, X-linked genetic architecture, missing coverage, cohort overlap, or ascertainment bias.

**Stated conclusion:** GLA is the best-supported causal gene in this evidence set, with **convergent individual coding annotations, coding-type diversity, distributed structural/sequence mapping and population-rarity controls**. The requested “causal” label at the level of a new natural perturbation is **not reached**. I did not conduct family linkage/segregation, a population GLA-vs-Fabry genetic effect test, or an enzyme-activity rescue experiment. Those remain the decisive missing observations.

## 2. Target -> drug: measured GLA engagement

### Ligand occurrence and map support

3S5Y is an X-ray structure at **2.105 A** with two fully occupied (occupancy 1.0) 11-heavy-atom DGJ models at A801 and B802. Its independently downloaded PDBe `.ccp4` map sampled with linear interpolation gave:

| Group | n atoms | raw-map rho mean | range |
|---|---:|---:|---:|
| DGJ in chain A | 11 | 0.657 | 0.450–0.870 |
| DGJ in chain B | 11 | 0.775 | 0.551–1.002 |
| chain A C-alpha centers | 390 | 0.618 | 0.197–0.940 |
| chain B C-alpha centers | 391 | 0.636 | 0.102–0.933 |

The supplied map's standard deviation is 0.222 (range -0.690 to +1.620). I **do not** call the rho values sigma units, because no header standardization was assumed. No significant signal-to-noise p-value is asserted from map-sampled atom centroids.

3TV8 supplies a second DGJ-bound GLA model at 2.639 A, also with DGJ in both protein chains, and in a distinct listed space group. It is an **engineered D170A construct**: the mmCIF `_entity.pdbx_mutation` is D170A and model residue 170 is alanine in both chains. The Asp92/93, Lys168, Glu203, Arg227 and Asp231 contacts recur, but its N5–Tyr134 contact replaces the wild-type N5–Asp170 contact; this substitution-sensitive pattern is not evidence for an Asp170 ligand-induced rearrangement. I call these **separate deposited crystallographic observations**, not two automatically independent research teams or two thermodynamically independent replicate experiments.

### Atomic interface at 3S5Y

Polar contacts here mean heavy N/O atom separation <=3.5 A in experimental coordinates. Hydrogens were not reconstructed as measured atoms, so this is not a fully angle-constrained H-bond assignment. Representative chain-A/B distances are:

| Ligand atom | Residue atom | A distance, A | B distance, A | Functional context |
|---|---|---:|---:|---|
| DGJ N5 (ring N) | Asp170 OD2 | 2.727 | 2.749 | catalytic acid/base |
| DGJ O2 | Asp231 OD1 | 2.735 | 2.570 | catalytic nucleophile |
| DGJ O2 | Glu203 OE1 | 3.246 | 2.568 | acid carboxylate contact; nearest distance is same-chain OE2 |
| DGJ O2 | Arg227 NH1 | 3.085 | 3.182 | charged pocket network |
| DGJ O3 | Lys168 NZ | 2.677 | 2.652 | basic pocket anchor |
| DGJ O3 | Arg227 NH1 | 3.048 | 3.023 | pocket contact |
| DGJ O4 | Asp92 OD1 | 2.605 | 2.674 | acidic pocket anchor |
| DGJ O4 | Lys168 NZ | 2.788 | 2.785 | pocket contact |
| DGJ O6 | Asp93 OD2 | 2.853 | 2.860 | hydroxymethyl contact |
| ring environment | Trp47, Tyr134, Cys142/Ala143, Leu206, Tyr207 | 5-A contact shell | 5-A contact shell | hydrophobic/shape complementarity, not rational docking |

Complete own-chain 5-A shells in A and B each contain fifteen residues; no missense is inferred from a sporadically distant water or other-position atom. Distances can be a fraction cut-off-sensitive; raw output is retained in `data/derived/GLA_DGJ_short_polar_contacts.tsv` and `data/derived/GLA_DGJ_contacts_le5_0A.tsv`. `3S5Y`'s deposited ideal DGJ SDF and PubChem-stated stereoisomer identities are separately checked as above; a generic NOJ inhibitor at 3GXT is a **different component**, not counted as a migalastat replicate.

This direct atomic interface and occupied deposited map suffice for **direct in-vitro crystal-state engagement of the exact drug by human GLA**. A biochemical affinity, catalytic inhibition mechanism or effective cellular target occupancy still requires direct binding/inhibition measurements and a lack-of-ligand parallel experiment.

### Conformation relative to apo structures

I aligned common residue C-alpha atoms after checking reference numbering; no 31-residue shift is applied. RMSD after rigid-body alignment: 3S5Y vs 3GXN (3.010 A apo; P32 2 1) **0.436 A** in chain A; chain B **0.432 A**. 3S5Y vs independent 1R46 (3.25 A apo) is 0.513 and 0.555 A for chains A/B, respectively. Pooled 5-A pocket-shell C-alpha RMSD is 0.306/0.276 in A/B for 3GXN; corresponding non-pocket C-alpha RMSD is 0.441/0.437.

Larger terminal shifts are not a hidden drug-induced refold: maxima are 3.22 and 3.23 A near residue 421 against 3GXN, and 3.99 A near residue 421 (chain A) against 1R46. 3S5Y vs DGJ-bound 3TV8 chain-A C-alpha RMSD is **0.291 A**, showing that bound structures remain closely similar.

Local Asp231 arrangement differs between 3S5Y and the 3.010-A apo 3GXN after global fit: Asp231 OD1 is displaced **1.329 A** and OD2 **1.112 A**, while its C-alpha displacement is **0.429 A**. By contrast, 3S5Y versus the same-space-group 2.30-A apo 3HG2 gives whole-protein C-alpha RMSD **0.288 A** and pocket-shell C-alpha RMSD **0.141 A**; Asp231 OD1 shifts only **0.234 A** and OD2 **0.272 A**. Thus the coordinate comparison supports local pocket structural difference, but **does not isolate a drug-caused rotamer change**: resolution, deposition conditions and any crystallographic confounders remain. Engineered 3TV8 was not used for this wild-type apo inference.

**Conclusion on conformation:** a small local active-pocket arrangement around the bound inhibitor is supported; the static apo/bound deposits do not prove a ligand-driven catalytic-side-chain rearrangement. A global/opened fold or large N-terminal domain shift is not supported. Crystallization conditions, buffers, crystal packing and model-error contributions are not assigned as drug causation without matched apo/bound experiments. A proper dynamic comparison needs solution-state matched measurements (experimental biophysics, potentially alongside controlled MD initialized by both coordinates, not just MD inference).

### Selectivity: direct counterexample and missing observations

Human NAGA (alpha-N-acetylgalactosaminidase; P17050) is a bona fide homolog, not a mere sequence-label proxy. BLOSUM62 global alignment to P06280 matched **199/366** aligned residues (**54.4% identity**). In exact residue correspondence, P06280 Asp92, Asp93, Asp170, Asp231 and Arg227 respectively correspond to NAGA Asp78, Asp79, Asp156, Asp217 and Arg213. These are actual aligned residues, not my assertion from buried substrate specificity annotations.

4DO5 is a 1.51 A electron-density-modelled structure with **two fully occupied DGJ copies** in human NAGA. Direct same-chain contacts measured from the coordinates reproduce equivalent networks: O2 to Arg213/Asp217, O3 to Lys154/Arg213, O4 to Asp78/Lys154, N5 to Asp156, and O6 to Asp79. Other unrelated and mouse microbial DGJ complexes in the unbiased exact-identity search also show mechanical promiscuity across glycosidase pockets; their existence cautions against extrapolating specificity from substrate shape.

**Selectivity conclusion:** migalastat directly engages GLA **and NAGA**. It is not an exclusive GLA binder, while relative affinity or selectivity of inhibition cannot be inferred simply from the fact that both complexes crystallized. I made no physical panels against all human glucosidases and no structural claim about nonbinding by untested enzymes. A direct affinity profiling panel against human GLA/NAGA/GAA/GBA/GLB1 with matched ligand controls would still be needed to infer biochemical selectivity.

## Scope, reporting limits, and next experiments

The analysis uses primary raw archives as numerical data: UniProt and RefSeq for sequence; ClinVar ESummary accessions for interpreted phenotypes; VCF raw allelic counts for population controls; RCSB coordinate files, ideal coordinate SDF and PDBe map files for structure. No mechanisms were taken from publication wholesale, abstracted interpretations, curated drug-target databases, web-answer proxies, or literature-derived binding-affinities. This is a structured evidence reconstruction, not an adherence claim that every focal claim is now proven mechanistically.

Key next observations are:
- family-segregating GLA loss alleles plus patient enzyme-activity deficiency with unaffected controls, or cell-level GLA perturbation with Fabry readouts and rescue;
- purified human GLA direct binding kinetics and inhibition curves, parallel apo/stability experiments and native-cell target occupancy;
- parallel glycosidase panel, including the directly implicated human NAGA, with affinity normalization instead of equating crystallization with selectivity;
- matched apo/bound biophysics and solution measurements to distinguish ligand-driven local conformational adjustment from cryocondition-specific rotamers.

No claim that a variant is necessarily rescuable, that an individual patient will respond, or that a measured three-dimensional pocket proves safety or efficacy has been made.
