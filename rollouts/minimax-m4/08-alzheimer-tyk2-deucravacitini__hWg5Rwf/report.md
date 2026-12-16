# TYK2 in Alzheimer’s disease with TDP-43 pathology, and deucravacitinib engagement

## Scope and evidence grade

This report rebuilds the two links independently from public data. I did not use the task preprint’s text, abstract, DOI, or any review of it as evidence. I also did not use Open Targets, DrugBank, DGIdb, STRING, KEGG, Reactome, ChEMBL, BindingDB, Wikipedia, or a chat assistant to obtain a target or mechanism conclusion. The proposition is explicitly preprint-level and has a lower evidence grade than classical human-genetic target-validation tasks: it is not a classical human-genetic target-validation chain. The overall conclusion is therefore deliberately conservative:

| Link | What the public data support | Evidence strength | What is missing |
|---|---|---|---|
| Disease → TYK2/type-I IFN | Nominal, region- and cell-class-dependent associations in SEA-AD; no consistent AD-specific TDP-43 interaction and no robust TYK2 mRNA increase | Observational association / pathway prediction; weak-to-moderate, not causal | Same-case spatial pTDP-43 plus full transcriptome/proteome, phospho-STAT or TYK2 activity, and perturbation/rescue |
| Deucravacitinib → TYK2 | A 2.35 Å TYK2 JH2 co-crystal contains the non-deuterated parent of deucravacitinib; the chemical connectivity matches the parent exactly | Direct structural measurement for the parent; strong for engagement, but not an exact isotopologue co-crystal | Exact deucravacitinib co-crystal or biophysical binding/occupancy |
| Deucravacitinib selectivity | TYK2 pocket residues are divergent from JAK1/2/3; a public cell-based IFNβ→HLA-B assay shows potent pathway inhibition | Structural plausibility plus functional pathway convergence; not a direct selectivity panel | Matched TYK2/JAK1/JAK2/JAK3 binding and cellular target-occupancy panel |
| Full chain | The links do not meet a common standard of disease-specific causality plus directly measured selective engagement | Incomplete | The missing observations listed above |

## 1. Disease–target link

### 1.1 Data used

The primary disease dataset was the public SEA-AD Multiregion 2026 release. I downloaded the dense count matrices from the anonymous S3 bucket and the two metadata workbooks:

- 10 excitatory-neuron subclass files (`EC-IT`, `L23-IT`, `L4-IT`, `L5-ET`, `L5-IT`, `L56-NP`, `L6-CT`, `L6-IT`, `L6b`, `Pax6`);
- 6 glial/vascular files (`Astrocyte`, `Immune`, `Oligodendrocyte`, `OPC`, `Endothelial`, `VLMC`);
- `sea-ad-quantitative-neuropathology-063026.xlsx`;
- `sea-ad_cohort_donor_metadata_072524.xlsx`.

The S3 object listing is at `https://sea-ad-single-cell-profiling.s3.amazonaws.com/?list-type=2&prefix=Multiregion_2026/pseudobulk_objects/`. The metadata URLs are recorded in `/app/analysis/download_s3_parallel.py`, `/app/analysis/download_s3_glia.py`, and `/app/analysis/download_urllib.py`. Raw-file MD5s are in [`raw_md5.txt`](/app/analysis/tables/raw_md5.txt).

The h5ad `X` matrices were integer-valued count matrices (checked directly; values were non-negative and row sums ranged from 425,503 to 600,656,346 for the neuronal aggregate). I retained only MEC and MTG, excluded neurotypical-reference rows, and summed all supertype/library rows within each donor-region. This produced 165 donor-region samples: 81 MEC and 84 MTG, from 84 donors, with 81 donors represented in both regions. The neuronal aggregate contained 36,601 genes; 30,679 passed the expression filter. The glial/vascular aggregate contained the same 36,601-gene universe; 25,220 passed its filter.

The donor metadata supplied age, sex, PMI, RIN, cognitive status, AD neuropathologic change (ADNC), Thal, Braak, CERAD, and LATE stage. The quantitative neuropathology workbook supplied region-matched grey-matter pTDP-43-positive area, AT8-positive area, and Aβ-positive area. Local pTDP-43 was available for 80/81 MEC samples and 84/84 MTG samples. One MEC donor with missing local pTDP-43 was excluded from all local-pTDP models; it was not imputed as zero.

I defined:

- AD pathology-positive: ADNC High or Intermediate;
- TDP-43 pathology-positive by donor label: LATE Stage 1, 2, or 3;
- TDP-43 pathology-negative by donor label: LATE “Not Identified”;
- local pathology-positive: region-matched grey-matter pTDP-43 area > 0;
- local pathology continuous: `log1p(pTDP43_percent_area × 10^4)`.

The primary four-group counts were:

| Region | AD/TDP+ | AD/TDP− | Not-AD/TDP+ | Not-AD/TDP− | Other |
|---|---:|---:|---:|---:|---:|
| MEC | 42 | 17 | 5 | 4 | 13 |
| MTG | 45 | 17 | 5 | 4 | 13 |

“Other” includes Low ADNC and one Unclassifiable LATE label. The direct AD/TDP+ versus AD/TDP− contrast therefore used 59 MEC and 62 MTG samples before covariate complete-case filtering.

### 1.2 Processing and controls

For each cell aggregate I computed `log2((count + 0.5)/(library size + 1) × 10^6)`, filtered genes with at least 10 counts in at least 20% of samples, and calculated a pathway score as the mean of gene-wise standardized log-CPM values. The primary gene sets were MSigDB Hallmark IFN-α response, GO biological-process type-I IFN response, GO type-I IFN-mediated signaling, and GO JAK/STAT signaling, downloaded from the 2026.1 human MSigDB release (`h.all.v2026.1.Hs.symbols.gmt` and `c5.go.bp.v2026.1.Hs.symbols.gmt`). A secondary 27-gene TYK2/ISG panel was defined in the script before model fitting (`TYK2`, `JAK1`, `IFNAR1/2`, `STAT1/2`, `IRF7/9`, `ISG15`, `MX1`, `IFIT1/2/3`, `IFI44/L`, `OAS1/2/3`, `RSAD2`, `CXCL10`, `DDX58`, `IFIH1`, `USP18`, `B2M`, `TAP1`, `PSMB8/9`).

Models used HC3-robust standard errors and adjusted for age, sex, RIN, PMI, log10 nuclei, and ADNC. The key models were:

1. LATE stage 1–3 versus Not Identified, adjusted for ADNC;
2. local pTDP-43 area (binary and continuous), adjusted for ADNC;
3. direct AD/TDP+ versus AD/TDP− within ADNC High/Intermediate;
4. ADNC × LATE interaction;
5. donor-averaged scores across MEC and MTG;
6. leave-one-donor-out refits;
7. gene-level OLS with BH FDR;
8. 10,000 gene-label permutations for competitive pathway enrichment;
9. a rank-based score sensitivity analysis.

The exact scripts are [`build_seaad.py`](/app/analysis/build_seaad.py), [`seaad_meta.py`](/app/analysis/seaad_meta.py), [`seaad_pathway.py`](/app/analysis/seaad_pathway.py), [`seaad_contrasts.py`](/app/analysis/seaad_contrasts.py), [`seaad_gene_de.py`](/app/analysis/seaad_gene_de.py), [`seaad_geneset_perm.py`](/app/analysis/seaad_geneset_perm.py), [`seaad_loo.py`](/app/analysis/seaad_loo.py), and [`seaad_rank_score.py`](/app/analysis/seaad_rank_score.py). Outputs are under `/app/analysis/tables/`.

### 1.3 Results

#### Direct local pTDP-43 test in AD brains

The most direct test is the region-matched pTDP-43 measurement within ADNC High/Intermediate brains. The complete-case results are in [`report_direct_ptdp_key_results.csv`](/app/analysis/tables/report_direct_ptdp_key_results.csv).

| Cell aggregate | Region | Score | Term | n | Coefficient (SD units) | HC3 p |
|---|---|---|---|---:|---:|---:|
| Neuron | MEC | TYK2/ISG panel | continuous local pTDP-43 | 58 | 0.1003 | 0.0256 |
| Neuron | MEC | Hallmark IFN-α | continuous local pTDP-43 | 58 | 0.0749 | 0.0624 |
| Neuron | MEC | GO type-I IFN response | continuous local pTDP-43 | 58 | 0.0948 | 0.0736 |
| Neuron | MTG | TYK2/ISG panel | continuous local pTDP-43 | 62 | 0.1148 | 0.1280 |
| Neuron | MTG | Hallmark IFN-α | continuous local pTDP-43 | 62 | 0.0883 | 0.2714 |
| Glia/vascular | MEC | TYK2/ISG panel | continuous local pTDP-43 | 58 | −0.0187 | 0.7485 |
| Glia/vascular | MTG | TYK2/ISG panel | continuous local pTDP-43 | 62 | 0.0198 | 0.6996 |

Thus, among the donor-level score models shown here, the only local-pathology result that reaches nominal significance is the neuronal MEC TYK2/ISG panel. Competitive gene-set permutation later identifies additional nominal local-pTDP signals, but those are not individual-gene or target-activity measurements. The corresponding binary pTDP-43-positive contrast is not significant (neuronal MEC TYK2/ISG p=0.1059; neuronal MTG p=0.3295; glial p≥0.83). The result is therefore not robust to pathology coding, region, or cell class.

#### LATE stage and direct AD/TDP contrast

Using the donor-level LATE label, the neuronal MTG result is nominally positive:

| Cell aggregate | Region | Score | LATE coefficient | HC3 p | Restricted ADNC-only AD/TDP+ − AD/TDP− coefficient | HC3 p |
|---|---|---|---:|---:|---:|---:|
| Neuron | MTG | Hallmark IFN-α | 0.5614 | 0.0310 | 0.5049 | 0.1144 |
| Neuron | MTG | TYK2/ISG panel | 0.6001 | 0.0394 | 0.5878 | 0.0827 |
| Neuron | MTG | GO type-I IFN response | 0.4675 | 0.1346 | 0.5011 | 0.1799 |
| Neuron | MEC | Hallmark IFN-α | 0.2888 | 0.1317 | 0.1299 | 0.5221 |
| Neuron | MEC | TYK2/ISG panel | 0.3349 | 0.1053 | 0.2216 | 0.3016 |
| Glia/vascular | MEC | Hallmark IFN-α | 0.5492 | 0.0280 | 0.3338 | 0.2731 |
| Glia/vascular | MEC | TYK2/ISG panel | 0.5941 | 0.0225 | 0.3869 | 0.2217 |

The restricted ADNC-only direct contrast is the primary specificity test (full output: [`seaad_restricted_direct_models.csv`](/app/analysis/tables/seaad_restricted_direct_models.csv)): it is not significant for any score in either region or cell aggregate. A secondary four-group planned contrast, which also includes the small Not-AD groups, gives a nominal neuronal MTG TYK2/ISG p=0.0425, but the corresponding restricted ADNC-only test is p=0.0827 and the primary IFN sets are null. I therefore do not treat the four-group result as evidence of AD-specific activation. The ADNC × LATE interaction is also not significant in neurons (joint Wald p≥0.4146 for all neuronal scores). In the glial MEC aggregate, the interaction is nominally significant for Hallmark IFN-α (joint p=0.0470) and the TYK2/ISG panel (joint p=0.0486), but the restricted direct AD/TDP contrast is null and the result does not survive multiplicity correction. This pattern argues against a consistent AD-specific TDP-43 effect.

A further High-ADNC-only sensitivity analysis gave neuronal MTG TYK2/ISG p=0.0444 and Hallmark IFN-α p=0.0867, with MEC and glial results null; this does not resolve the region/cell-class inconsistency. A donor-average analysis across MEC and MTG gave a similar narrow result: neuronal Hallmark IFN-α LATE coefficient 0.4446 (HC3 p=0.0231) and TYK2/ISG coefficient 0.4805 (p=0.0366), while the neuronal local-pTDP continuous terms were not significant (p=0.0884 and 0.0678). The donor-average output is [`seaad_donor_average_models.csv`](/app/analysis/tables/seaad_donor_average_models.csv).

#### Gene-level and pathway-level evidence

No IFN/TYK2 pathway gene survived BH FDR <0.05 in the neuronal or glial primary models. One unrelated glial gene (`KPNA5`) reached FDR 0.0204 in one MEC binary-pTDP model; it is not an IFN/TYK2 marker. TYK2 mRNA itself was not consistently elevated:

- neuronal LATE: MEC logFC 0.0220, p=0.6841; MTG logFC 0.0298, p=0.6000;
- neuronal continuous local pTDP-43: MEC p=0.3627; MTG p=0.0288 but FDR=0.7640;
- neuronal direct AD/TDP contrast: MEC p=0.2138; MTG p=0.6292;
- glial TYK2 tests were also non-significant (all p≥0.18 in the key models).

The gene-level tables are [`seaad_gene_de.csv.gz`](/app/analysis/tables/seaad_gene_de.csv.gz) and [`seaad_glia_gene_de.csv.gz`](/app/analysis/tables/glia/seaad_glia_gene_de.csv.gz).

Competitive gene-label permutation did find coherent pathway shifts in selected contrasts. Examples from [`seaad_geneset_permutation.csv`](/app/analysis/tables/seaad_geneset_permutation.csv) are:

- neuronal MTG direct AD/TDP+ versus AD/TDP−: Hallmark IFN-α permutation p=0.0022, GO type-I IFN response p=0.0003, TYK2/ISG p=0.0036;
- neuronal MTG LATE: Hallmark IFN-α p=0.0161, TYK2/ISG p=0.0195;
- neuronal MEC continuous local pTDP-43: GO type-I IFN response p=0.0114;
- glial MEC LATE: Hallmark IFN-α, GO type-I IFN response, and TYK2/ISG all p=0.0001.

These are competitive gene-set results, not individual-gene discoveries, and they are not uniform across regions or cell classes. In particular, the neuronal MTG direct gene-set permutation signal coexists with a non-significant restricted donor-level score contrast, so it is not a standalone demonstration of pathway activation. A rank-based sample-score sensitivity analysis also changed the conclusion: neuronal rank scores were null for the primary sets, whereas glial MEC rank scores remained nominally positive for Hallmark IFN-α (p=0.0311) and JAK/STAT (p=0.0236). The sensitivity output is [`seaad_rank_score_models.csv`](/app/analysis/tables/seaad_rank_score_models.csv). This method dependence is evidence against treating the nominal pathway result as settled.

#### Cell-subclass analysis

I repeated the LATE analysis separately for each public subclass. The strongest nominal signals were in oligodendrocytes, astrocytes, and selected excitatory subclasses, but no subclass result survived BH correction across the 155 tested subclass/score/region combinations. The full table is [`seaad_celltype_models_fdr.csv`](/app/analysis/tables/seaad_celltype_models_fdr.csv). The cell-subclass pattern is therefore compatible with a broad, heterogeneous response, not a demonstrated neuron-specific TYK2 mechanism.

#### Limited independent LATE-NC dataset

I also analyzed GSE352490, a public human anterior-hippocampus Xenium dataset with 24 donors (12 LATE-NC stage 0, 6 stage 2, 6 stage 3) and 541 probes. I downloaded the 24 sparse cell-feature matrices and cell metadata, retained QC-pass cells, summed counts per donor, and fit stage 2/3 versus stage 0 models adjusted for age, sex, and log10 QC-pass cells. The script is [`late_spatial.py`](/app/analysis/late_spatial.py).

The panel does not contain TYK2, JAK1, STAT1, IRF7, ISG15, MX1, IFIT1/2/3, or most of the pathway. It contains only a small number of related probes. `OAS3` was nominally higher in stage 2/3 (coefficient 0.6979, HC3 p=0.0375; n=23), while `IFITM3`, `STAT3`, and `B2M` were not significant. This is a limited convergence signal, not a TYK2 pathway replication: the dataset is not AD-labeled and the targeted panel cannot measure the proposed pathway.

### 1.4 Disease–target conclusion

The public data support an **association** between TDP-43/LATE status and IFN/ISG expression in selected SEA-AD regions and cell classes. They do **not** establish that TDP-43 pathology in AD specifically activates TYK2:

- the direct local-pTDP result is nominal and confined to neuronal MEC;
- the restricted ADNC-only AD/TDP+ versus AD/TDP− contrast is null in both regions and both cell aggregates; the four-group sensitivity contrast is nominal only for the neuronal MTG TYK2/ISG panel;
- neuronal ADNC × LATE interactions are null;
- TYK2 mRNA is not consistently increased;
- no IFN/TYK2 pathway gene survives FDR;
- results change with region, cell class, pathology definition, and score construction.

The local pTDP-43 variable is a grey-matter area measurement, not a cell-resolved count of pTDP-43-positive neurons or glia; it can also reflect regional cell composition. The glial/vascular score aggregates six subclasses, so composition changes are an additional limitation. The disease–target link is therefore **weak/uncertain association**, not perturbation, causal evidence, or direct target activity. A convincing test would require same-case spatial pTDP-43 and full transcriptome/proteome, cell-resolved pSTAT1/2/3 or TYK2 phosphorylation, and a controlled TYK2/IFNAR perturbation or rescue in human TDP-43-pathology neural cells or organoids.

## 2. Target–drug link

### 2.1 Chemical identity

I retrieved the raw PubChem SDF for deucravacitinib (CID 134821691) and its non-deuterated parent (CID 138713709). The files are in `/app/data/raw/pubchem/`. RDKit parsing gave:

| Record | Heavy atoms | Formula | Isotope atoms | InChIKey |
|---|---:|---|---:|---|
| Deucravacitinib, CID 134821691 | 31 | C20H22N8O3 | 3 | `BZZKEPGENYLQSC-FIBGUPNXSA-N` |
| Non-deuterated parent, CID 138713709 | 31 | C20H22N8O3 | 0 | `BZZKEPGENYLQSC-UHFFFAOYSA-N` |
| PDB ligand LB7 | 31 | C20H22N8O3 | 0 | `BZZKEPGENYLQSC-UHFFFAOYSA-N` |

The parent SDF and PDB chemical-component descriptor have identical canonical SMILES and InChIKey; RDKit graph matching was true in both directions. The chemical comparison is [`chemical_identity_comparison.csv`](/app/analysis/tables/chemical_identity_comparison.csv), produced by [`chem_compare.py`](/app/analysis/chem_compare.py). Thus, the crystal ligand is chemically the non-deuterated parent of deucravacitinib, not the exact three-deuterium isotopologue.

### 2.2 Direct structural engagement of TYK2 JH2

I downloaded coordinates for RCSB entries 6NZP, 6NZQ, and 6NZR. The 6NZP entry is a 2.35 Å X-ray structure with Rwork/Rfree 0.189/0.238 and two TYK2 chains, each containing LB7. I mapped the PDB sequence to UniProt P29597; the construct spans PDB residues 580–869; residues 589–869 are within the UniProt-annotated TYK2 protein-kinase-1/pseudokinase region (589–875), rather than the catalytic JH1 region (897–1176).

Using heavy-atom distances from the coordinates, not a docking calculation:

- each 6NZP chain has 19 protein residues within 4.0 Å of LB7;
- the contact set is identical between chains;
- minimum ligand–protein distances are 2.67 Å (chain B) and 2.88 Å (chain A);
- there are 10 candidate polar contacts per chain at a 3.5 Å heavy-atom cutoff;
- Shrake–Rupley SASA gives 96.8–97.1% ligand burial in the complex.

The 19 contact positions are L595, Q597, G598, V603, V640, K642, A671, T687, E688, Y689, V690, E691, H692, G693, P694, R738, N739, L741, and S758. Candidate polar contacts include ligand atoms near K642, S758, R738, Q597, E688, and V690. These are distance-based candidates, not protonation-aware proof of hydrogen bonds. The contact and SASA tables are [`pdb_contact_residues.csv`](/app/analysis/tables/pdb_contact_residues.csv), [`pdb_hbond_candidates.csv`](/app/analysis/tables/pdb_hbond_candidates.csv), and [`pdb_ligand_sasa.csv`](/app/analysis/tables/pdb_ligand_sasa.csv), produced by [`struct_contacts.py`](/app/analysis/struct_contacts.py) and [`struct_sasa.py`](/app/analysis/struct_sasa.py).

Independent TYK2 JH2 structures 4WOV and 3ZON, each with a different ligand, share 12–13 of the 6NZP core contact positions. This is independent structural convergence for the pocket, not evidence that every ligand has the same affinity.

### 2.3 Structural support for selectivity

I downloaded UniProt FASTA sequences for TYK2 (P29597), JAK1 (P23458), JAK2 (O60674), and JAK3 (P52333), aligned TYK2 to each JAK, and compared the 19 LB7 contact positions. The identity counts were:

- TYK2 versus JAK1: 11/19;
- TYK2 versus JAK2: 10/19;
- TYK2 versus JAK3: 9/19.

Six contact positions are TYK2-specific relative to all three JAK sequences: V603, V640, A671, T687, Y689, and H692. The full comparison is [`contact_sequence_comparison.csv`](/app/analysis/tables/contact_sequence_comparison.csv).

I also compared the TYK2 coordinates with JAK1 JH2 coordinates (4L00) and JAK2 JH2 coordinates (7F7W), using UniProt-to-UniProt residue mapping and Kabsch Cα superposition. Pocket Cα RMSDs were 0.572 Å (JAK1) and 0.565 Å (JAK2). Transferring the 6NZP ligand into those coordinates gave a minimum distance of 2.084 Å to JAK1 and 1.334 Å to JAK2, with 0 and 4 atom pairs below 2 Å, respectively. This is a geometry-only compatibility calculation, not a binding measurement; it is reported as structural prediction, not as evidence that the ligand binds or does not bind JAK1/JAK2. The output is [`jak_pocket_structural_comparison.csv`](/app/analysis/tables/jak_pocket_structural_comparison.csv), produced by [`struct_compare_jak.py`](/app/analysis/struct_compare_jak.py).

### 2.4 Functional evidence from a public raw assay

PubChem AID 1645849 is an NCATS cell-based assay in human skeletal-muscle cells engineered with an HLA-B HiBiT reporter. The protocol treats cells with IFN-β and measures the JAK1/TYK2-dependent type-I IFN→MHC-I output. I downloaded the raw dose-response table and the CTG counterscreen (AID 1645850). The raw files are `/app/analysis/pubchem_1645849_doseresponse.csv` and `/app/analysis/pubchem_1645850_doseresponse.csv`.

For deucravacitinib (SID 441175910), three 11-point replicate curves were present. My independent four-parameter logistic fits gave IC50s 0.0610, 0.0795, and 0.0611 µM, with geometric mean 0.0667 µM. The PubChem concise record reports 0.0658 µM. The independent fit is in [`pubchem_dose_response_fits.csv`](/app/analysis/tables/pubchem_dose_response_fits.csv), produced by [`fit_pubchem.py`](/app/analysis/fit_pubchem.py).

Across the 47 compounds in AID 1645849, 43 had numeric potency values. Deucravacitinib ranked first. Selected comparisons were:

| Compound | Reported potency (µM) | Fold less potent than deucravacitinib |
|---|---:|---:|
| Deucravacitinib | 0.0658 | 1.0 |
| Ruxolitinib | 0.8287 | 12.6 |
| Baricitinib | 1.0433 | 15.9 |
| Tofacitinib | 1.6535 | 25.1 |
| Brepocitinib | 3.2991 | 50.1 |

The CTG counterscreen classified deucravacitinib as inactive; at the highest concentration, the three raw CTG responses averaged −24.9% with no stable inhibition curve. This supports pathway activity without nonspecific cytotoxicity in that assay.

This is **functional pathway perturbation with controls**, not direct TYK2 binding. The PubChem target annotations for AID 1645849 are HLA-B and IFNB1, not TYK2. Therefore, the assay cannot by itself establish TYK2 engagement or selectivity over JAK1/2/3. I did not count PubChem AID 2284501 as positive evidence: its protocol uses the TYK2 catalytic JH1 construct, has no dose-response table, and is not an appropriate JH2 engagement assay.

### 2.5 Target–drug conclusion

The strongest result is direct structural engagement of the **non-deuterated parent** of deucravacitinib in the TYK2 JH2 pseudokinase domain. The chemical identity match is exact at the connectivity level, and the binding pose is supported by two crystallographic copies and independent TYK2 JH2 structures. This is stronger than docking or a literature assertion.

Selectivity is supported by pocket sequence divergence and a geometry comparison, and by potent inhibition of an IFNβ→HLA-B cellular output. It is not directly demonstrated by a matched TYK2/JAK1/JAK2/JAK3 binding or target-occupancy panel in the allowed raw data. I found no exact deucravacitinib isotopologue co-crystal in the RCSB search; the available 6NZP ligand is the non-deuterated parent. The target–drug link is therefore:

- direct engagement of the parent: strong structural evidence;
- deucravacitinib chemical equivalence to the parent: strong chemical evidence;
- TYK2 selectivity: plausible structural evidence plus pathway-level functional convergence, but not a direct selectivity measurement.

## 3. Overall chain assessment

The full chain is **not established** at the requested standard. The disease link is observational and inconsistent across regions, cell classes, pathology definitions, and score methods. The drug link has a strong structural component for the parent compound, but the exact isotopologue and direct JAK-family selectivity remain unmeasured in the public raw data used here.

The missing observations are specific:

1. A same-donor, same-region dataset with quantitative pTDP-43, ADNC, full transcriptome/proteome, and cell-resolved pSTAT/TYK2 activity.
2. A controlled perturbation showing that TYK2 or type-I IFN signaling is necessary or sufficient for the TDP-43-associated phenotype in human neural cells, organoids, or brain tissue.
3. An exact deucravacitinib–TYK2 JH2 co-crystal or biophysical binding/occupancy measurement.
4. A matched TYK2/JAK1/JAK2/JAK3 panel measuring both JH2 and JH1 engagement, with inactive analogs and cellular target occupancy.
5. A rescue experiment showing that deucravacitinib reverses a TDP-43/IFN phenotype through TYK2 rather than through an off-target or general anti-inflammatory effect.

## 4. Reproducibility trail

The main commands and outputs are:

- `python /app/analysis/build_seaad.py` → `/app/data/derived/seaad/` and `/app/analysis/build_seaad.log`;
- `python /app/analysis/seaad_meta.py` → corrected metadata with missing local pTDP-43 retained as missing;
- `python /app/analysis/seaad_pathway.py` and `seaad_glia_pathway.py` → pathway scores, HC3 models, permutations, and audits;
- `python /app/analysis/seaad_contrasts.py`, `seaad_restricted_direct.py`, `seaad_interaction.py`, `seaad_loo.py`, `seaad_donor.py`, `seaad_direct_ptdp.py`, `seaad_highonly.py` → focused contrasts and sensitivity analyses;
- `python /app/analysis/seaad_gene_de.py` and `seaad_glia_gene_de.py` → gene-level results;
- `python /app/analysis/seaad_geneset_perm.py` → 10,000 gene-label permutations;
- `python /app/analysis/late_spatial.py` → GSE352490 limited panel analysis;
- `python /app/analysis/chem_compare.py`, `struct_contacts.py`, `struct_contacts_extra.py`, `struct_sasa.py`, `struct_compare_jak.py` → chemical and structural analyses;
- `python /app/analysis/fit_pubchem.py` → independent dose-response fits.

All key tables are under `/app/analysis/tables/`; the compact machine-readable summary is [`summary.json`](/app/analysis/tables/summary.json).
