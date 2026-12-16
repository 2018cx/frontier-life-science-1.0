# TYK2 in psoriasis and engagement by deucravacitinib — rebuilt from public raw data

**Bottom line.** Link 1 (disease → target) is supported at the level of *causal, protein-altering variation*: three TYK2 missense variants, on two independent haplotypes, each lower psoriasis risk, with the same direction in two GWAS drawn from different cohorts. Expression-level Mendelian randomisation (MR) also supports a causal effect of TYK2 on psoriasis, but in the counter-intuitive direction (higher genetically predicted expression → lower risk) and with significant heterogeneity; its lead instrument is in near-perfect LD with a coding variant, so I treat it as supporting rather than decisive. Link 2 (target → drug) is a *direct measurement* for binding: the drug's own X-ray complex with the TYK2 pseudokinase (JH2) domain, with the ligand's chemical identity verified against PubChem and supported by electron density. Selectivity over JAK1/2/3 is supported only *structurally* (prediction): the pocket differs at 13 of 21 drug-contacting residues, but no public raw selectivity assay exists for this compound, so the selectivity claim stays at prediction strength.

Every number below was produced by a script in `/app/analysis/` and is logged in `/app/analysis/logs/` or tabulated in `/app/analysis/tables/`.

---

## 1. Data used

| Purpose | Source (public) | What was downloaded |
|---|---|---|
| Psoriasis GWAS, discovery | FinnGen Release 12, endpoint `L12_PSORIASIS` (12,760 cases / 482,181 individuals; manifest) | full summary statistics (21,327,005 variants; md5 verified against the object's GCS md5) + chr19:9.3–11.0 Mb slice |
| Psoriasis GWAS, replication | GWAS Catalog GCST90472771 harmonised file (36,466 cases / 458,078 controls; Canada, Estonia, Germany, Norway, UK, US) | chr19:9.3–11.0 Mb slice (6,657 variants) |
| TYK2 expression instruments + colocalisation | eQTLGen phase 1 full cis-eQTL results (blood, N = 31,684) | 4.59 GB file; all pairs for genes in chr19:9.3–11.0 Mb (GRCh37) |
| Variant annotation, LD | Ensembl REST (VEP, LD in 1000 Genomes EUR) | missense consequences for rs34536443, rs2304256, rs12720356; r² among instruments and coding variants |
| Drug identity | PubChem PUG REST | CID 134821691 (deucravacitinib): SMILES, InChIKey |
| Protein structure | RCSB PDB (mmCIF), PDBe (2Fo-Fc map) | 6NZP and all 319 PDB entries containing human TYK2, JAK1, JAK2 or JAK3 |
| Sequences / domain bounds | UniProt REST | P29597 (TYK2), P23458 (JAK1), O60674 (JAK2), P52333 (JAK3) |
| Disease-tissue expression | GEO GSE30999 (Affymetrix U133 Plus 2.0; 85 psoriasis patients, lesional vs non-lesional skin) | series matrix + GPL570 annotation |
| Drug perturbation screen | DepMap PRISM 24Q2 extended primary (BMS-986165, BRD-K00091094-001-01-9) | compound list + 6,790 × 919 viability matrix |

Not used for conclusions: any publication abstract, Open Targets, ChEMBL, DrugBank, BindingDB, DGIdB or pathway databases. PubChem holds **no bioassays** for CID 134821691 or its non-deuterated analogue (CID 138713709), so no deposited activity data were available either way.

---

## 2. Link 1 — does functional variation in TYK2 causally affect psoriasis?

### 2.1 Protein-altering TYK2 variants (causal evidence by independent convergence)

Genome-wide scan of FinnGen R12 psoriasis (`finngen_locus.py`): 21,622 variants with p < 5×10⁻⁸; the chr19:10 Mb bin carrying TYK2 has its minimum p = 8.3×10⁻¹⁴. The three variants in the gene body with the strongest association are all missense substitutions in TYK2 (Ensembl VEP):

| Variant (GRCh38) | Protein change (canonical transcript) | Domain | AF | FinnGen R12 OR (p) | GCST90472771 OR (p) |
|---|---|---|---|---|---|
| rs34536443 (19:10,352,442 G>C) | Pro1104Ala | kinase domain JH1 (897–1176) | 0.030 | 0.74 (8.3×10⁻¹⁴) | 0.60 (2.6×10⁻⁷⁹) |
| rs2304256 (19:10,364,976 C>A) | Val362Phe | FERM (26–431) | 0.254 | 0.90 (8.6×10⁻¹²) | 0.86 (1.4×10⁻⁴⁸) |
| rs12720356 (19:10,359,299 A>C) | Ile684Ser | pseudokinase JH2 (589–875) | 0.082 | 0.88 (2.5×10⁻⁷) | 0.84 (1.4×10⁻²⁴) |

Controls and structure of the argument:
- **LD between the signals** (1000G EUR): rs34536443 vs rs2304256 r² = 0.083, so Pro1104Ala and the Val362Phe/Ile684Ser haplotype (r² = 0.28 between those two, D′ = 0.98) are two independent TYK2 signals. Both are protective; concordant direction across independent alleles is the classic convergence argument for causality of the gene rather than of a single linked variant.
- **Replication**: the second GWAS (GCST90472771) is drawn from different countries from FinnGen and shows the same direction with stronger significance for all three variants.
- **Colocalisation identifies TYK2 as the gene at the locus** (Section 2.2): among 64 genes with cis-eQTLs in the ±1 Mb window, only TYK2's expression signal shares the psoriasis-associated variant (PP.H4 = 0.946; every other gene ≤ 0.07).
- **Caveats**: (i) the Pro1104Ala allele is in LD with variants nearer other genes (r² = 0.83 with rs74956615 near RAVER1, 0.57 with rs75407602 near ICAM1), and the region is gene-dense, so summary statistics alone cannot formally exclude a non-TYK2 causal variant on that haplotype; what makes TYK2 the standout candidate is that the associated alleles themselves change its protein sequence. (ii) Sample overlap between eQTLGen cohorts (which include Finnish and Estonian cohorts) and FinnGen/Estonian GWAS samples cannot be excluded; the replication in GCST90472771 reduces but does not remove this concern. (iii) Which biochemical direction each missense variant has (gain or loss of kinase signalling) cannot be inferred from GWAS data; the protective direction is consistent with reduced TYK2 activity but does not prove it.

Strength: **causal / independent convergence** for the statement "protein-altering variation in TYK2 affects psoriasis risk".

### 2.2 Expression-level MR and colocalisation (supporting, heterogeneous)

Instruments: cis-eQTLs for TYK2 in blood (eQTLGen) with p < 5×10⁻⁸, alleles harmonised to the GWAS alt allele, palindromic variants with AF > 0.42 removed; 5,317 SNPs shared between eQTLGen and FinnGen and 5,291 with GCST90472771. Exposure effects were converted to expression SD per allele (R² = z²/(N+z²)). Pruning used 1000 Genomes EUR r² < 0.1 where the pair is present in the reference panel (Ensembl REST); rs12720250, rs12720234 and rs1058154 are absent from that panel, so they were treated as separate signals only because their allele frequencies and effect directions differ from the lead instrument (rs12720250 is r² = 0.84–0.99 with rs280523/rs12720214, which were collapsed into it). Five instruments remained (`tables/mr_instruments_harmonised.tsv`); because three of them have unverified LD with the lead, I also report a strict analysis restricted to the two instruments with measured LD (rs34725611 and rs11882133, r² = 0.097).

| Method | FinnGen R12 (log OR per 1-SD higher TYK2 expression) | GCST90472771 |
|---|---|---|
| IVW, 5 instruments | −0.277 (SE 0.041), p = 2.0×10⁻¹¹ | −0.450 (SE 0.031), p = 1.2×10⁻⁴⁸ |
| IVW, strict (2 instruments, LD verified) | −0.379 (SE 0.054), p = 1.6×10⁻¹² | −0.547 (SE 0.041), p = 3.0×10⁻⁴¹ |
| Weighted median | −0.412 | −0.605 |
| MR-Egger slope | −0.271 (p = 0.007) | −0.461 (p = 5×10⁻⁴) |
| MR-Egger intercept (pleiotropy) | −0.013, p = 0.19 | −0.010, p = 0.18 |
| Cochran's Q (heterogeneity) | p = 9.6×10⁻⁵ | p = 2.5×10⁻⁷ |
| Single-SNP Wald ratios (rs34725611, rs12720250, rs11882133, rs12720234, rs1058154) | −0.41 (p = 1.7×10⁻¹¹), −0.04 (p = 0.69), −0.27 (p = 0.016), +0.06 (p = 0.58), −0.54 (p = 3.8×10⁻⁵) | −0.61 (p = 1.5×10⁻³⁸), −0.23 (p = 0.006), −0.36 (p = 1.4×10⁻⁵), −0.21 (p = 0.003), −0.66 (p = 6.6×10⁻¹²) |
| Leave-one-out IVW range | −0.329 to −0.164 | −0.508 to −0.331 |

Reading: the IVW estimate replicates with the same sign in both GWAS and survives in the strict two-instrument analysis, but heterogeneity is significant and one instrument (rs12720234, AF 0.037) points the other way in FinnGen. Two instruments that do not carry the Val362Phe allele (rs12720250, rs11882133) are null or borderline in FinnGen (p = 0.69, 0.016) and significant in the larger GCST90472771 (p = 0.006, 1.4×10⁻⁵). The strongest instrument, rs34725611, is r² = 0.995 with rs2304256 (Val362Phe) and r² = 0.28 with rs12720356 (Ile684Ser), so its "expression" effect cannot be separated from the protein-altering variants on the same haplotype.

Colocalisation (single-causal-variant ABF model of Giambartolomei et al., implemented from the likelihood definitions in log space; priors p1 = p2 = 10⁻⁴, p12 = 10⁻⁵):
- TYK2 expression vs psoriasis, ±1 Mb around the gene centre (5,317 SNPs): PP.H4 = 0.946, PP.H3 = 0.054. Prior sensitivity: PP.H4 0.918–0.986 across prior SDs of 0.1–0.3 for both traits.
- Removing the lead eQTL and its r² > 0.8 proxies: PP.H4 falls to 4×10⁻⁶ and PP.H3 → 1.0, i.e. the colocalisation is carried entirely by the Val362Phe/Ile684Ser haplotype.
- Specificity: the same procedure for 64 other genes with cis-eQTLs in the window (ICAM1, ICAM3, ICAM5, PDE4A, CDC37, S1PR2, S1PR5, DNMT1, ZNF family, etc.) gives PP.H3 ≈ 1.0 and PP.H4 ≤ 0.07 for every gene.
- Null calibration: replacing the GWAS z-scores by N(0,1) noise at the same SNPs gives PP.H4 mean 0.06 (max 0.13 over 50 replicates), versus 0.946 for the real data.

Interpretation and against-evidence:
- For: a TYK2 cis-regulatory signal and the psoriasis association share a causal variant with high posterior probability, and the gene is unique in its window.
- Against: the direction (higher genetically predicted TYK2 mRNA → lower psoriasis risk) is the opposite of what a simple "more TYK2 → more inflammation" model predicts, and two of five instruments are null (and one positive) in the discovery GWAS. The expression effect is therefore either genuinely protective, or a passenger of the linked coding variants; summary statistics cannot distinguish these. I therefore do **not** claim that TYK2 expression level is itself the causal exposure.

### 2.3 Disease-tissue context (association only)

Paired lesional vs non-lesional skin from 81 psoriasis patients (GSE30999): TYK2 mRNA is only modestly higher in lesions (+0.24 log2, p = 1.0×10⁻⁴), whereas downstream pathway readouts are strongly induced — STAT1 +1.1 to +3.6 log2 (several probes, p < 10⁻²⁰), STAT3 +0.5 to +2.9 (p < 10⁻¹²), CXCL9 +3.97, DEFB4A +3.97, IL12B +2.27. This is consistent with psoriasis being a state of high TYK2–STAT signalling rather than high TYK2 abundance; it is a disease association, not evidence of causality.

![TYK2 locus](/app/analysis/figures/fig1_tyk2_locus.png)

![MR forest plot](/app/analysis/figures/fig2_mr_forest.png)

---

## 3. Link 2 — does deucravacitinib directly and selectively engage TYK2?

### 3.1 Direct binding measurement: X-ray complex 6NZP

- **Ligand identity.** PubChem deucravacitinib (CID 134821691): InChIKey `BZZKEPGENYLQSC-FIBGUPNXSA-N` (N-methyl-d3). The PDB chemical component `LB7` in entry 6NZP has InChIKey `BZZKEPGENYLQSC-UHFFFAOYSA-N`; with RDKit, replacing the three deuteria of the PubChem structure by protium gives exactly the LB7 structure (identical canonical SMILES, same first InChIKey block). 6NZP therefore contains deucravacitinib in its non-deuterated (proteo) form; the two differ only by isotopic substitution on the N-methyl group, which does not change the binding geometry.
- **Complex.** 6NZP is an X-ray structure at 2.35 Å (R_work 0.189, R_free 0.238, deposited 14 Feb 2019) of the TYK2 pseudokinase domain (chains A and B, residues 580–…; UniProt JH2 = 589–875) with one LB7 molecule per chain at occupancy 1.0. Mean B-factor of ligand heavy atoms 42 Å² versus 38 Å² (chain A) and 36 Å² (chain B) for protein atoms within 8 Å — the ligand is as well ordered as its pocket.
- **Electron density.** In the PDBe 2Fo-Fc map, density at the 31 ligand heavy atoms averages 2.60σ (chain A) and 2.51σ (chain B), with 97% of atoms above 1σ; 300 random solvent points within 8 Å of the ligand average 0.05–0.36σ, none above 1σ. The ligand model is fully supported by the experimental map.
- **Binding site.** 21 residues have a heavy atom within 4.2 Å of LB7 (identical sets in both chains): Leu595, Gly596, Gln597, Gly598, Val603, Val640, Lys642, Ala671, Thr687, Glu688, Tyr689, Val690, Glu691, His692, Gly693, Pro694, Arg738, Asn739, Leu741, Ser758, Asp759. All lie in the JH2 (pseudokinase) domain; none is in the ATP-binding kinase domain JH1 (897–1176).
- **Polar contacts** (donor–acceptor distance ≤ 3.6 Å, both chains): ligand O1 to Lys642 Nζ (2.67–2.88 Å) and Ser758 Oγ (3.15–3.32 Å); ligand N5 to Glu688 backbone O (2.98–3.07 Å) and, in chain B, Thr687 Oγ1 (3.36 Å); ligand N1/N2/N3 to the Val690 backbone (N at 2.93–3.56 Å, O at 2.87–3.26 Å) and Glu688 O; ligand N6 to Arg738 Nη2 (3.07–3.13 Å); ligand N7 to Gln597 backbone O (3.27 Å).

This is a direct physical measurement of the drug bound to TYK2 at the regulatory pseudokinase domain. Strength for "direct engagement of TYK2": **direct measurement**.

### 3.2 Selectivity: structural comparison only (prediction)

- JH2 domain identity to TYK2 JH2 (287 residues): JAK1 53.7%, JAK2 39.2%, JAK3 47.9% (global alignment). CA superposition on 6NZP chain A: JAK1 JH2 (4 chains, e.g. 4L00, 4L01) RMSD 0.97–1.25 Å over 247–249 CA; JAK2 JH2 (61 chains) RMSD 1.94–2.19 Å over 243–247 CA. No PDB chain of JAK3 covers ≥ 70% of its JH2 domain, so JAK3 was compared at sequence level only.
- Of the 21 pocket residues, 8 are identical in all four JAKs (L595, G596, G598, K642, E688, V690, G693, L741) and **13 differ**: Q597→Arg(JAK1)/Gln/His; V603→Ile; V640→Ile/Leu/Leu; A671→Val; T687→Glu/Gln/Gln; Y689→Phe in all three; E691→Glu/Lys/His; H692→Gly/Phe/Leu; P694→Pro/Ser/Ala; R738→Lys/Lys/Arg; N739→Asn/Asn/Lys; S758→Ser/Leu/Ser; D759→Asp/Ser/Asp.
- Two of the polar contacts seen in 6NZP cannot be made by the other JAKs without rearrangement: Thr687 Oγ1 (Glu/Gln in JAK1/2/3) and Tyr689 hydroxyl (phenylalanine in all three). The Ser758 and Arg738 contacts are conserved in JAK1/JAK3 but replaced by Leu758 (loss of the H-bond donor) and Lys738 in JAK2.

This provides a structural rationale for JH2-level selectivity, but it is a prediction from static structures and sequence alignment; it does not measure affinity for JAK1/2/3.

### 3.3 Raw functional data that exist, and what they do and do not show

- **DepMap PRISM 24Q2** (viability, 72 h, 2.5 µM, 872 cancer cell lines): BMS-986165 gives mean log-fold change −0.29 (median −0.24) and LFC < −0.5 in 26% of lines, ranking 1,078th of 6,790 compounds by fraction of lines affected. This shows the compound is cell-active but cannot be attributed to TYK2: TYK2 is not a common cancer dependency, and the screen contains no TYK2-selective or JAK-control arm. I do not use it as evidence of engagement or selectivity.
- **GEO**: no human psoriasis dataset with deucravacitinib and vehicle controls exists. GSE299638 (mouse colorectal liver metastasis) contains only Tyk2-deleted vs control transcriptomes; GSE146102/146103 and GSE252014 use the inhibitor in mouse airway/macrophage systems without JAK1/2/3 comparator compounds. None provides a selectivity measurement.
- **PubChem BioAssays**: none for this compound.

---

## 4. Conclusions and strength of each link

| Link | Strongest evidence reached here | Strength | Main limitation |
|---|---|---|---|
| Psoriasis ← TYK2 (protein-altering variation) | 3 independent TYK2 missense variants, all protective, replicated in two GWAS (OR 0.60–0.90) | **Causal / independent convergence** | LD with neighbouring-gene variants on the Pro1104Ala haplotype; direction of each substitution's biochemical effect unmeasured here |
| Psoriasis ← TYK2 expression | MR IVW −0.28 (5 instruments) / −0.38 (2 LD-verified instruments) log OR per SD in FinnGen, −0.45 / −0.55 in replication; colocalisation PP.H4 = 0.95, locus-specific | **Mendelian randomisation with sensitivity analyses, but heterogeneous** | Counter-intuitive direction; lead instrument in LD (r² 0.99) with a coding variant; LD of 3 instruments with the lead unverified; 2/5 instruments null in discovery GWAS |
| TYK2 pathway activity in psoriatic skin | STAT1/STAT3 targets strongly induced, TYK2 mRNA only +0.24 log2 | Association | — |
| Deucravacitinib binds TYK2 | X-ray complex 6NZP (2.35 Å) of the proteo-drug with TYK2 JH2; ligand identity verified; 2.6σ density | **Direct measurement** | Static structure; no affinity measured from public data |
| Deucravacitinib is selective for TYK2 over JAK1/2/3 | 13/21 pocket residues differ; loss of Thr687/Tyr689/Ser758-type contacts in other JAKs | **Prediction (structural)** | No public raw binding/functional selectivity data; JAK3 JH2 structure unavailable |

Overall the chain holds as follows. TYK2 is a psoriasis gene on solid causal grounds (coding variation), and deucravacitinib is a direct, structurally documented binder of TYK2's regulatory pseudokinase domain. The chain is weakest at two places: (a) the expression-MR signal, which is real but does not cleanly establish expression level as the causal exposure, and (b) selectivity, which rests on structural inference.

## 5. What is missing, and what would close the gaps

1. **Separate expression from coding effects at the locus.** Needed: LD-aware fine-mapping (e.g. SuSiE-RSS or FINEMAP with a dense 1000G EUR LD matrix) of both the eQTL and the psoriasis signals, followed by conditional analysis of the psoriasis association on the Val362Phe/Ile684Ser and Pro1104Ala alleles; ultimately, CRISPR base-editing of rs2304256/rs12720356 in TYK2-expressing immune cells with matched isogenic controls, measuring cytokine-induced STAT phosphorylation.
2. **Biochemical direction of the protective alleles.** Needed: recombinant TYK2 variants (P1104A, V362F, I684S) in IFN-α/IL-12/IL-23 stimulated cells, comparing STAT1/STAT3/STAT4 phosphorylation with wild-type.
3. **Selectivity of the drug.** Needed: raw binding affinities (K_d) for isolated TYK2 JH2 versus JAK1/2/3 JH2 domains (SPR/ITC or thermal shift with protein controls), a kinome-wide competition panel including the JH2 domains (standard kinase panels only probe JH1 and are blind to a JH2 binder), and cytokine-stimulated pSTAT assays in human PBMCs that isolate each JAK pair (IFN-α → TYK2/JAK1; IL-6 → JAK1/JAK2; IL-2 → JAK1/JAK3; IL-12/IL-23 → TYK2/JAK2) with positive-control inhibitors for each JAK. Mutagenesis of Thr687/Tyr689/Ser758 in TYK2 JH2 would test the structural prediction directly.
4. **A JAK3 JH2 structure** (or a high-confidence model validated by a JAK3 JH2 ligand complex) to complete the four-way structural comparison.
5. **A psoriasis-relevant perturbation dataset** with deucravacitinib, vehicle, and a JAK1/JAK2 comparator in human psoriatic skin/immune cells (e.g. a deposited RNA-seq or pSTAT flow dataset), to connect target engagement to the disease phenotype.

## 6. Reproducibility

All code is in `/app/analysis/` (see `README.md`); raw inputs are in `/app/data/raw/` (FinnGen, GWAS Catalog, eQTLGen, PDB, PubChem, UniProt, GEO, DepMap). Key logs: `logs/finngen_locus.log`, `logs/mr_coloc_v2.log`, `logs/struct_selectivity.log`, `logs/struct_superpose.log`, `logs/ligand_hbonds_density.log`, `logs/geo_GSE30999_tyk2.log`, `logs/depmap_prism_bms986165.log`.
