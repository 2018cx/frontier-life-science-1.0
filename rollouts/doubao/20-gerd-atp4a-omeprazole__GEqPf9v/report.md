# Evidence chain: gastric H+/K+-ATPase (ATP4A/ATP4B) in acid-related disease and omeprazole engagement

All quantitative statements below were produced in this session by the scripts under `/app/analysis/` (logs in `/app/analysis/logs/`, raw/intermediate data in `/app/analysis/data/`). No conclusion was read from a label, review, or curated mechanism database. Network restrictions in the container blocked `pubchem.ncbi.nlm.nih.gov`, `ftp.ncbi.nlm.nih.gov` and NCBI E-utilities (TLS reset), so chemical identity was taken instead from the ChEBI flat-file release (EBI FTP) and structures from RCSB PDB/PDBe; both are raw/near-raw structural data sources explicitly permitted.

## Bottom line and evidence grading

| Link | Grade I can defend from data I re-analysed | Key gap |
|---|---|---|
| Disease–target: ATP4A/ATP4B is the terminal gastric acid pump | **Independent convergence** (tissue/cell-specific expression + sequence identity + direct structural measurement of the catalytic machine + population constraint) | No controlled perturbation with acid-output readout was available as raw data; no phenotype-linked human knockout found |
| Target–drug: omeprazole inhibits this pump | **Prediction supported by direct structural/chemical measurements, not direct binding/inhibition measurement** | No omeprazole–ATP4A complex exists in PDB, no raw dose-response enzyme/vesicle assay or covalent-adduct MS dataset is publicly re-analysable; the decisive experiment is specified below |

A docking exercise was attempted but not run (AutoDock Vina ships x86_64 wheels only; this machine is aarch64 and root/apt are unavailable), so no docking number is reported or relied upon. Nothing below is promoted from prediction to measurement.

---

## 1. Data used and how it was processed

1. **UniProt sequences** (REST FASTA, my own parsing/alignment): human ATP4A `P20648`, ATP4B `P51164`; pig ATP4A `P19156`, ATP4B `P18434`; controls ATP1A1 `P05023`, ATP2A2 `P16615`, non-gastric H+/K+ ATPase ATP12A `P54707`. Biopython global pairwise alignment; motif scan by regex. Script `01_uniprot.py`, log `logs/01_uniprot.log`.
2. **GTEx v8** median per-tissue TPM via the GTEx Portal REST API (54 tissues; 9-gene panel), ranks and correlations computed by me. Script `02_gtex.py`, log `logs/02_gtex.log`, table `data/gtex_median_tpm.csv`.
3. **Single-cell stomach atlas**, CZ CELLxGENE archive dataset `c10345ad-7e42-4a1b-ae78-d4d1547b8d06` ("Extended - Stomach", Gut Cell Atlas collection; 70,090 cells, schema 7.1.0; h5ad with log1p(CP10k) X; no integer count layer was deposited). Analysis restricted to the 43,838 `disease == normal` cells; detection fraction and mean log-expression per author-annotated cell type computed with anndata. Script `03_scrna.py`, log `logs/03_scrna.log`, table `data/scrna_celltype_stats.csv`.
4. **gnomAD** browser GraphQL API (GRCh38, v4 genome variants + v2-style constraint object exposed by the API) and the ClinVar subset mirrored inside gnomAD. Log `logs/04_gnomad.log`, raw JSON `data/gnomad2.json`, `data/gnomad3.json`.
5. **RCSB PDB/PDBe structures** of pig gastric H+/K+-ATPase (all 25 PDB entries cross-referenced from UniProt `P19156`); deep analysis on `8IJV` (2.10 A cryo-EM, E2-P·BeF3 + P-CAB "PWI"), `5YLV` (2.8 A X-ray, E2-P·BeF3 + SCH28080 analog "8WX"), `7ET1` (2.6 A cryo-EM, E2-P·AlF4 + K+). Parsed with gemmi; structure residues mapped to UniProt positions by my own sequence alignment; interatomic distances and superpositions computed directly. Scripts `05_structure.py`, `05b_structure.py`, `05c_convergence.py`, logs `05_structure.log`, `05b_structure.log`, `05c_convergence.log`.
6. **Omeprazole identity/structure**: ChEBI release 258 flat files (`names.tsv.gz`, `compounds.tsv.gz`, `chemical_data.tsv.gz`, `structure_registry.tsv.gz`); racemate CHEBI:7772 defined by its enantiomers CHEBI:50275 (S/esomeprazole) and CHEBI:77262 (R), which share one stereochemistry-free SMILES. Molecule built with RDKit from that SMILES, 3D-embedded, descriptors/substructures computed, SDF written (`data/omeprazole_derived.sdf`). Script `06_chem.py`, log `logs/06_chem.log`.
7. Archive checks for raw functional/adduct evidence: PRIDE API (no ATP4A project; omeprazole hits are microbiome/antibacterial only) and exhaustive RCSB ligand/title searches for omeprazole.

Controls were built in at every layer: housekeeping genes (GAPDH, ATP1A1), the paralogous non-gastric pump ATP12A, canonical lineage markers (PGC, MUC5AC), drug-free structure 7ET1, and two chemically unrelated inhibitor-bound structures 8IJV/5YLV.

---

## 2. Link 1 — Disease–target: is ATP4A/ATP4B the terminal, stimulus-independent acid pump?

### 2.1 Tissue- and cell-type localisation (association)

GTEx v8 median TPM across 54 tissues:

| Gene | Stomach median TPM | Rank (of 54) | Highest non-stomach tissue (TPM) |
|---|---:|---:|---|
| ATP4A | 1206.25 | 1 | Adrenal gland (9.83) |
| ATP4B | 1162.26 | 1 | Thyroid (0.78) |
| ATP12A (non-gastric paralog, control) | 0.00 | 45 | Skin (4.31) |
| ATP1A1 (ubiquitous Na/K pump, control) | 136.02 | 27 | Thyroid (605.85) |

ATP4A stomach expression is 18,404x the median of all other tissues and 123x its highest non-stomach value; ATP4B is 15,834x the median of other tissues, and it is the only tissue above 1 TPM for ATP4B. Cross-tissue co-expression of the two obligate subunits gives Pearson r = 0.839 on log1p TPM (p = 2.3e-15); the Spearman value is only 0.374 because 53 of 54 tissues are near-zero ties, which I report rather than hide.

Single-cell normal stomach (43,838 cells; 1,259 annotated parietal cells):

- ATP4A detected in **85.9%** of parietal cells vs **1.33%** of all non-parietal cells (64.5x enrichment); ATP4B in **90.6%** vs **1.27%** (71.3x). Among ATP4A-positive parietal cells, ATP4B is co-detected in **96.0%**.
- The non-gastric paralog ATP12A is detected in **0.0%** of parietal cells (and nowhere in this dataset): the parietal-cell pump is specifically ATP4A/ATP4B, not the related nongastric H+/K+ ATPase.
- Controls behave correctly: PGC in 98.9% of peptic/chief cells, MUC5AC in 95.0% of foveolar cells, GAPDH broadly distributed; ATP1A1 broad across cell types instead of parietal-restricted.
- Upstream stimulus receptors are expressed in the same ATP4A-bearing cells (detection in parietal / within ATP4A+ parietal): HRH2 (histamine) 35.7%/37.3%, CCKBR (gastrin/CCK-B) 20.9%/22.0%, CHRM3 (acetylcholine M3) 14.5%/15.3%; KCNQ1 (K+ recycling) 53.1%/56.8%. GPCR transcripts are sparse in droplet scRNA, so these are lower bounds; their enrichment is still large versus enterocytes (HRH2 0.9%) or enteroendocrine cells (HRH2 0.13%).

This is the anatomical basis for "all three secretagogues converge on one pump-bearing cell," measured rather than asserted.

### 2.2 Molecular identity of the pump (direct structural measurement)

Sequence analysis of human ATP4A (1,035 aa): canonical P-type ATPase motifs found at first-hand positions — `DKTGTLT` with catalytic **Asp387**, `TGES` (230), `PEGL` (344), `GDG` (727). Human ATP4A is 98.0% identical to pig ATP4A (the structural model organism); every one of the 28 cysteine-bearing aligned columns is conserved between the two species, including the luminal cysteines human Cys815/Cys824/Cys894 = pig Cys814/Cys823/Cys893. Broader phylogeny is coherent: 66.5% identity to ATP1A1 (Na+/K+ alpha1), 67.5% to ATP12A, 43.2% to SERCA2 (ATP2A2); the beta subunit is unrelated in fold (17.5% identity to alpha chains).

From the coordinates themselves:

- **Catalytic phosphorylation site measured directly**: in 8IJV the BeF3- phosphomimetic sits at pig Asp386 (human Asp387); Asp386 OD2–Be distance = **1.73 A**, with Mg2+ coordinated by Asp386, Thr387 and Asp726 — the P-type ATPase E2-P reaction centre. 7ET1 shows the analogous AlF4- geometry.
- **K+ transport path measured directly**: in drug-free 7ET1, luminal K+ ions are coordinated by Asp820/Asp824, Glu795, Asn792 and Ser791 (metal-connection records), defining the luminal K+ vestibule of the exchange cycle.
- **Heterodimer assembly measured directly**: alpha (983–987 modelled residues) and beta (261–268 residues) chains make a 2.39 A direct contact; the beta chain carries N-linked NAG glycans at Asn99/Asn161 (more sites in 7ET1), matching a membrane-inserted glycosylated beta subunit.
- All covalent-connection records in the three structures are beta-chain Asn–NAG glycosylations or intra-chain disulfides; no drug is covalently linked.

The protein in the membrane is therefore directly observed to be a phosphorylated, K+-translocating, alpha/beta P-type ATPase — i.e., the terminal H+/K+ exchange machine — rather than this being inferred from annotation text.

### 2.3 Human population evidence (natural perturbation, partial)

gnomAD (GRCh38): ATP4A shows 73 observed vs 112.1 expected loss-of-function variants, LoF o/e = **0.651 (90% CI 0.539–0.791), LoF z = +3.13** — depletion of disruptive variation, i.e., selection against loss. Among unfiltered v4 genome LoF sites (stop-gained, frameshift, splice donor/acceptor), 22 sites carry 28 alleles in total and **zero homozygotes**. ATP4B: LoF o/e = 0.764 (CI 0.563–1.054), z = 1.19. pLI is ~0 for both, consistent with heterozygous LoF being tolerated (a recessive/haplosufficient profile), not with free dispensability.

The gnomAD-mirrored ClinVar set contains **no Pathogenic or Likely-pathogenic variants** for either gene (ATP4A: 265 records = 172 VUS, 56 likely-benign, 37 benign; ATP4B: 56 records, none pathogenic). So a phenotype-anchored human knockout chain (LoF → measured hypochlorhydria) cannot be built from accessible data here; NCBI/ClinVar direct access was network-blocked and no other reachable raw archive supplied acid-output phenotypes.

### 2.4 Verdict on Link 1

**Independent convergence.** Four independent data classes agree: (i) near-exclusive stomach and parietal-cell expression of both subunits, with the paralog control ATP12A absent; (ii) P-type ATPase sequence identity and conserved catalytic/cysteine residues; (iii) direct coordinate-level measurement of the Asp phosphorylation centre, K+ sites and heterodimer; (iv) population-level depletion of LoF variation. The "blocked regardless of whether histamine, gastrin or acetylcholine started the signal" property is supported at the anatomical level (all three receptors co-occur in pump-bearing cells, and no alternative apical H+ pump is expressed there), but the controlled physiological experiment — stimulate purified parietal cells/gastric glands with each secretagogue, with and without pump blockade, and measure acid output with vehicle/sham controls — is **not available as raw public data I could re-analyse**, and neither is a phenotype-linked human null. That experiment, or a reprocessable raw gastric-vesicle acidification dataset, is what would raise this link to a fully controlled causal demonstration.

---

## 3. Link 2 — Does omeprazole directly inhibit this pump under physiological conditions?

### 3.1 Drug identity and chemistry (my own computations)

From ChEBI release 258: omeprazole CHEBI:7772 is the R/S racemate (enantiomers CHEBI:77262 and CHEBI:50275) with identical stereochemistry-free SMILES `COc1ccc2[nH]c(S(=O)Cc3ncc(C)c(OC)c3C)nc2c1`. RDKit on the molecule I built: formula **C17H19N3O3S**, exact mass **345.1147**, MW 345.42, TPSA 77.1, Crippen logP 2.90, HBD 1 / HBA 5. Substructure detection: exactly one **sulfoxide S=O** (sp3 sulfur, flagged as the single stereocentre, unassigned in the racemate), one **benzimidazole**, one **pyridine**, two aryl methyl ethers. These measured features — membrane-permeant lipophilic weak base (pyridine and benzimidazole nitrogens) carrying an oxidised sulfide — are the structural prerequisites for acid-catalysed conversion to a reactive sulfenamide. That conversion and subsequent cysteine trapping are **chemical mechanism reasoning (prediction)**, not something I measured; no kinetic or pKa experiment was available as raw data.

### 3.2 Exhaustive structural search: no omeprazole–pump complex exists (negative result, quantified)

- All 25 full-length pig ATP4A structures were enumerated from UniProt cross-references (27 PDB entries total; the other two, 1IWC/1IWF, are 34-residue N-terminal NMR peptides with no ligands, verified via the RCSB API) and their non-polymer ligands pulled via the RCSB GraphQL API. Every bound drug is a reversible K+-competitive P-CAB class molecule (e.g., 8WX/SCH28080 analog, PWI, tegoprazan, soraprazan, J3C) plus phosphomimetics (BeF3/AlF4/MgF4), K+/Rb+, lipids and glycans. **No entry contains omeprazole or any proton-pump inhibitor prodrug.**
- An RCSB `chem_comp.name` text search for "omeprazole" across all non-polymer entities returns no hit (HTTP 204).
- The only two PDB entries whose titles mention omeprazole are `4KEY` and `4KEW`, both engineered **bacterial P450 BM3 mutants** (Priestia megaterium, a biocatalysis study); their ligand CCD `1C6` is omeprazole **sulfide** (C17H19N3O2S — no sulfoxide oxygen), not omeprazole.
- PRIDE contains no ATP4A-targeted proteomics project and no omeprazole covalent-adduct dataset for this protein.

Consequence: a direct, measured omeprazole-binding or omeprazole-inhibition datum from a public structural or raw MS archive does not exist for me to re-analyse. This is an honest absence, not an inference from silence: the archive-wide searches were exhaustive for the protein and for the ligand.

### 3.3 What the structures do let me measure: a reactive, druggable cysteine vestibule

Using my own UniProt coordinate mapping and distance calculations:

| Measurement (pig numbering; human in parentheses) | 8IJV (PWI) | 5YLV (8WX) |
|---|---:|---:|
| Cys814 (human Cys815) SG to nearest ligand atom | 4.95 A | **3.42 A** |
| Cys121 (human Cys122) SG to nearest ligand atom | 4.04 A | 4.25 A |
| Cys823 (human Cys824) SG to ligand | 14.87 A | — |
| Cys893 (human Cys894) SG to ligand | 16.74 A | — |

- In drug-free 7ET1, Cys814 SG is **9.82 A** from the luminal K+ ion (resseq 1108) coordinated by Asp820/Asp824 — the same vestibule occupied by the P-CABs. Cys814 is therefore a solvent-accessible lining residue of the K+ entry/inhibition site on the luminal face.
- Independent convergence on one inhibitory site: after aligning 973 common C-alpha positions (global RMSD 1.80 A between 8IJV and 5YLV, 2.49 A vs 7ET1), the centroids of the two chemically unrelated bound drugs are only **1.58 A apart**. Two independent laboratories, two methods (cryo-EM and X-ray), two chemistries, one pocket — and Cys814 sits 3.6–6.2 A from its centre.
- Size compatibility: omeprazole has 24 heavy atoms; 8WX (21 heavy atoms) binds this exact pocket, so steric capacity for an omeprazole-sized molecule at Cys814 is demonstrated.
- All protein–ligand contacts in these structures are non-covalent (no covalent connection records beyond glycans), consistent with P-CAB mechanism and leaving the covalent-PPI claim unmeasured in the archive.

### 3.4 Verdict on Link 2

**Prediction, anchored to measured structural and chemical facts — explicitly not a direct inhibition result.** Measured by me: omeprazole's exact identity and sulfoxide/weak-base chemistry; the presence of conserved, luminal-facing cysteines (human Cys815/Cys122) directly lining the independently validated inhibitory vestibule at 3.4–5.0 A from bound drugs; and the complete absence of any omeprazole–ATP4A structural or adduct dataset. Reasoned, not measured: acid-triggered sulfenamide formation and covalent trapping of those cysteines, and the resulting blockade of the E2-P/E1 transport cycle. I therefore cannot honestly claim "direct inhibition under physiological conditions" from re-analysed raw data.

The missing observations that would upgrade this link, and the controls they require:

1. **Covalent target-engagement MS**: ATP4A immunoprecipitated from omeprazole-treated gastric vesicles/parietal cells, LC-MS/MS showing sulfenamide-adducted peptides at Cys815/Cys824/Cys894, with vehicle, acid-free (neutral pH), and a non-reactive analog control; dose- and time-dependence. No such PRIDE/MassIVE dataset exists for ATP4A today.
2. **Functional dose-response on the isolated pump**: K+-stimulated ATPase activity (or acridine-orange/9-aminoacridine vesicular H+ uptake) on purified gastric membranes vs omeprazole concentration, with (a) vehicle, (b) pre-activation at luminal acidic vs neutral pH, (c) ATP-only/no-K+ baseline, and (d) a P-CAB positive control — raw curve data deposited, not only fitted IC50 text.
3. **A covalent complex structure** (cryo-EM) of ATP4A with the activated omeprazole sulfenamide at a resolved cysteine.

---

## 4. What remains uncertain overall

- Disease-side cohorts (peptic ulcer/GERD) were not re-analysed; the chain establishes the pump as the terminal acid-efflux machinery mechanistically, not disease association from patient data, and accessible ClinVar data contain no pathogenic ATP4A/ATP4B variants.
- Single-cell quantification uses deposited log-normalized values rather than raw counts (no count layer shipped in this h5ad); GPCR detection fractions are lower bounds.
- Structural work is on the 98%-identical pig protein; human numbering was transferred by my own alignment and every relevant cysteine is conserved, but no human ATP4A structure exists in PDB.
- Omeprazole acid activation and covalent bond formation remain chemical predictions here; the archive-wide absence of the decisive binding/adduct/assay datasets is documented rather than papered over, and the precise experiments and controls needed are listed in §3.4.

## 5. Traceability

| Claim block | Script | Output |
|---|---|---|
| Motifs, identities, Cys conservation | `01_uniprot.py` | `logs/01_uniprot.log`, `data/*.fasta` |
| GTEx tissue specificity/correlation | `02_gtex.py` | `logs/02_gtex.log`, `data/gtex_median_tpm.csv` |
| Parietal-cell specificity/receptor co-expression | `03_scrna.py` | `logs/03_scrna.log`, `data/scrna_celltype_stats.csv` |
| gnomAD constraint/LoF, ClinVar mirror | inline GraphQL queries | `logs/04_gnomad.log`, `data/gnomad2.json`, `data/gnomad3.json` |
| Catalytic site, cysteine-ligand distances, K+ sites, convergence | `05_structure.py`, `05b_structure.py`, `05c_convergence.py` | `logs/05_structure.log`, `logs/05b_structure.log`, `logs/05c_convergence.log` |
| Omeprazole identity/descriptors | `06_chem.py` | `logs/06_chem.log`, `data/omeprazole_derived.sdf` |
| PDB/PRIDE archive negatives | RCSB GraphQL/search + PDBe/PRIDE API calls | `data/pdb_ligands.json`, `data/omep_search1.json`, session trajectory |
