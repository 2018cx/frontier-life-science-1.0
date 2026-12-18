# TYK2, psoriasis, and deucravacitinib: an evidence-chain reconstruction

## Bottom line

The **disease–target link is strong but not a completed causal proof from external perturbation**. Two large, independent European psoriasis GWAS both put the strongest autosomal signal in this local 2 Mb window at the coding TYK2 variant `rs34536443` (`p = 1.64e-56` and `2.63e-79`), and the same haplotypes are strong cis-eQTLs for TYK2 in blood and skin and strong sQTLs. A directional blood-eQTL Mendelian-randomization analysis estimates lower psoriasis risk with higher genetically predicted TYK2 transcript (fixed-effect OR 0.465 per 1 SD of genetic TYK2, `p = 5.20e-99`), but it is heterogeneous (`Q p = 2.04e-4`) and has the usual pleiotropy/winner's-curse caveats. This level of evidence supports **genetic association plus causal inference/prediction**, with a biologically coherent cis-expression mechanism. It does not prove that changing TYK2 alone causes psoriasis in a controlled human perturbation.

The **target–drug link is direct and strong for TYK2 JH2 engagement, but selectivity is strong rather than absolute and is partly scaffold/assay-dependent**. A 2.35 Å crystal structure (6NZP) contains human TYK2 residues 578–869—the pseudokinase/JH2 domain—bound to the exact chemical scaffold of deucravacitinib (deuterium-stripped connectivity; ligand LB7). The ligand contacts a 22-residue JH2 pocket in both chains. PubChem's assay records for the same compound show sub-nanomolar to low-nanomolar TYK2 JH2 binding (`Kd 0.003–0.008 nM`; HTRF IC50 0.2 nM; Ki 20 nM) versus no measurable binding to any JH1 kinase domain (`IC50 >10,000 nM` for JAK1/JAK2/JAK3/TYK2 JH1). Functional whole-blood records likewise favor TYK2 signaling over JAK1/JAK2/JAK3 readouts by roughly 19–791 fold. However, independent PubChem records also show measurable JAK1 JH2 binding (`Kd 0.23–0.33 nM`, i.e. only ~41-fold above TYK2 `Kd`), and one later whole-blood panel finds TYK2 19-fold more potent than JAK1 rather than inactive against JAK1. The public raw measurements therefore support **direct biochemical engagement plus reproducible, substantial selectivity in functional panels**, while they do **not** support an unrestricted claim of perfect JAK-family selectivity.

## Data and processing

All evidence below came from public primary data or primary-record APIs, with code and raw/near-raw outputs in `/app/analysis/`:

1. **Disease association.** I obtained the summary-statistics files for psoriasis studies GCST90984669 (39,358 European cases, 821,298 controls) and GCST90472771 (36,466 European cases, 458,078 controls) from their summary-statistics directories, indexed the harmonized files with Tabix, and extracted the complete 2 Mb TYK2 locus window (`chr19:10.3–10.5 Mb`, GRCh38). I inspected effect alleles, betas, standard errors, allele frequencies, and p values without using curated conclusions. A third independent GWAS, GCST005527 (Tsoi 2012), was used only as a directional replication check because its harmonized beta scale differs (`hm_beta` and `hm_odds_ratio`).
2. **Cis-regulation and colocalization proxy.** I queried the complete eQTLGen v2 TYK2 cis-eQTL set (839 SNP–gene records), GTEx v8 skin and whole-blood TYK2 eQTL files from the official GTEx tar, and the GTEx v10 TYK2 single-tissue eQTL and sQTL APIs (2,400 eQTL records across 37 tissues; 886 sQTL tissue–phenotype records). I harmonized alleles and compared local GWAS effect sizes against GTEx eQTL slopes; I also ran a directional Wald-ratio MR analysis using eQTLGen blood instruments and the psoriasis GWAS outcome.
3. **Variant annotation and rare variation.** I ran Ensembl VEP on the six psoriasis/eQTL index variants, inspected UniProt P29597 domains and natural-variant annotations, and queried NCBI ClinVar for TYK2 P/LP variants and for TYK2-plus-psoriasis overlap.
4. **Target perturbation controls.** I downloaded raw normalized RNA-seq counts from GEO GSE146102 (mouse airway epithelial cells: WT and Tyk2-knockout, mock/IFN-λ/IFN-α/β; 24 libraries) and GSE281132 (104 mouse CD8/NK/macrophage libraries: WT, Tyk2-knockout, and kinase-inactive Tyk2-K923E, homeostatic and IFN-β). These are perturbation datasets with genotype and stimulation controls; they are not human skin disease tissue.
5. **Drug identity, structure, and engagement.** I resolved deucravacitinib through PubChem CID 134821691 and downloaded its SDF and synonym list. I downloaded RCSB structures 6NZP, 6NZQ, and 6NZR and ligand dictionaries LB7/LB4/LAJ. RDKit/InChI comparison showed that deucravacitinib's exact InChIKey (`BZZKEPGENYLQSC-FIBGUPNXSA-N`) differs from LB7 (`BZZKEPGENYLQSC-UHFFFAOYSA-N`) only in the deuterated methyl group: stripping isotopes gives the identical `C20H22N8O3` connectivity. I calculated all ligand–protein distances and contacts with Biopython/SciPy. I then downloaded the full PubChem assaysummary for CID 134821691 and the individual assay records for the relevant TYK2/JAK family assays, retaining assay target, construct, concentration, and outcome.

## Link 1: Disease–target (TYK2 → psoriasis)

### Association and replication

The local GWAS signal is exceptionally strong and concordant in two independent European cohorts:

| study | n | lead SNP in 2 Mb window | effect allele / other | beta (SE) | p |
|---|---:|---|---|---:|---:|
| GCST90984669 | 39,358 cases / 821,298 controls | `rs34536443` (chr19:10,352,442) | C / G | −0.4118 (0.0260) | 1.64e-56 |
| GCST90472771 | 36,466 cases / 458,078 controls | `rs34536443` (chr19:10,352,442) | C / G | −0.5082 (0.0270) | 2.63e-79 |

At the six prespecified index SNPs, the signs and magnitudes were concordant across both studies (e.g. `rs12720356` C: −0.1461 vs −0.1701, `p=5.4e-21` vs `1.4e-24`; `rs11085727` T: −0.1219 vs −0.1591, `p=2.2e-36` vs `1.3e-53`; `rs2304256` A: −0.1174 vs −0.1510, `p=1.1e-33` vs `1.4e-48`). In the older independent psoriasis GWAS GCST005527, `rs34536443` C also had OR 0.4789 (`p=9.01e-14`), agreeing with the direction in the two larger studies. Thus the association is **independent convergence**, not a single-study finding.

### Is the signal plausibly acting through TYK2?

The functional annotation gives the association a specific gene and molecular mechanism:

- `rs34536443` (chr19:10,352,442) is a TYK2 missense variant, `p.Pro1104Ala` on the 1,187-aa UniProt P29597 protein; VEP predicts deleterious and PolyPhen-2 probably damaging (SIFT 0; PolyPhen 0.999). It lies in the C-terminal kinase/kinase-like segment (UniProt “Protein kinase 2”, residues 897–1,176). Its C allele is associated with lower psoriasis risk in both GWAS (beta < 0).
- `rs12720356` (chr19:10,359,299) is TYK2 `p.Ile684Ser`, in the first kinase/pseudokinase domain (UniProt residues 589–875); VEP predicts probably damaging on the evaluated transcripts. Its C allele is psoriasis-protective and is associated with lower TYK2 transcript in eQTLGen (`z = 9.614`, `p=6.99e-22`, 24,747 samples) and GTEx v10 (`Whole_Blood p=5.26e-6`; skin `p=4.24e-5` to `9.86e-5`). It is also a strong sQTL across 27 GTEx v10 tissue–phenotype records (minimum `p=8.66e-25`).
- `rs2304256` (`p.Val362Phe`, UniProt/VEP) and the splice/intronic SNPs `rs280519`, `rs11085727`, and `rs280497` are strong cis-eQTLs for TYK2. In GTEx v10, these SNPs have 14, 20, 16, and 25 significant tissue eQTL records respectively. `rs280519`, `rs11085727`, and `rs280497` are also sQTLs.

The local effect-size directions are highly consistent between the psoriasis GWAS and TYK2 eQTLs after allele alignment. Among shared variants within the TYK2 region, the GWAS beta and aligned GTEx v8 eQTL slope have Pearson `r = −0.962` in non-sun-exposed suprapubic skin (`p=2.51e-29`, 51 shared variants), `r = −0.863` in sun-exposed lower-leg skin (`p=3.64e-30`, 98 variants), and `r = −0.859` in whole blood (`p=8.03e-33`, 109 variants). The negative sign is biologically coherent: the psoriasis-protective alleles tend to increase TYK2 mRNA (positive eQTL slope), whereas risk alleles lower TYK2 expression—while the protective/probably damaging coding alleles are separately associated with lower risk. This is a **colocalization proxy**, not a formal fine-mapping/colocalization posterior; the same locus also contains several correlated signals, so the causal variant and whether the protective coding allele acts by reducing TYK2 turnover/activity versus expression cannot be separated from these data alone.

GTEx v10 confirms TYK2 is expressed in the relevant tissue: median TPM is 39.97 in non-sun-exposed skin, 42.33 in sun-exposed skin, 92.69 in whole blood, and 103.98 in spleen. Public expression alone is only a plausibility check; it does not establish the causal cell type.

### Perturbation with controls

The raw mouse perturbation data show that TYK2 loss alters interferon-dependent transcription in a controlled design, but this is **cross-species pathway evidence**, not direct human psoriasis perturbation.

- In GSE146102, 3 WT and 3 Tyk2-KO airway epithelial cultures were compared under mock and 3 ng/mL IFN-α/β. Of 803 transcripts induced by >1 log2 in WT, mean IFN-α/β induction fell from 1.951 log2 in WT to 0.567 log2 in KO (paired t = 41.5, `p=5.92e-202`; median KO/WT fold-change ratio 0.254). In a separate 2×2 interaction model with genotype, IFN-α/β, and genotype×IFN terms over 12 libraries, 975 transcripts had BH-FDR <0.05 and 23 of the 803 WT responders did (21 with a negative interaction), showing that the broad attenuation is accompanied by a smaller set of individually FDR-significant genotype-dependent responses. Tyk2 transcript was lower in KO mock libraries (mean log2 normalized count 8.87 vs 9.50 in WT), confirming the KO direction, though the residual signal means this is not a complete null at the transcript level.
- In GSE281132, 20 h IFN-β induction in wild-type vs Tyk2-KO cells was strongly attenuated for genes induced >0.5 log2: CD8 1.738→0.259, macrophages 2.317→0.005, and NK cells 1.172→0.477 mean log2 fold change. The kinase-inactive K923E and KO groups were both present, providing a kinase-activity versus protein-scaffold control; fewer replicates in some stimulation cells (2–3) limit precise estimates.

These perturbation results establish a functional TYK2-controlled IFN/signaling axis and validate the direction expected from TYK2 inhibition. They do not supply a human skin TYK2 knockout/psoriasis tissue experiment in the public data analyzed.

### Case-control genetic causality

I combined five independent index variants present in eQTLGen (`rs12720356`, `rs2304256`, `rs280519`, `rs11085727`, `rs280497`; `rs34536443` is absent from eQTLGen) with GCST90984669. After aligning alleles and including exposure uncertainty, each Wald ratio pointed the same way: higher genetically predicted blood TYK2 expression was associated with lower psoriasis log-odds (ratios −2.39, −0.742, −0.767, −0.784, and −0.695). The fixed-effect IVW estimate was β = −0.765 per 1-SD higher predicted TYK2 expression (SE 0.036; OR 0.465; Wald `p=5.20e-99`). This is a **causal-inference estimate**, not a randomized clinical experiment. Cochran Q = 21.96 (4 df, `p=2.04e-4`, I² ≈ 0.82) indicates meaningful heterogeneity; the huge p value partly reflects the large GWAS and should not be read as proof of homogeneity. LD correlations among some instruments are substantial (GTEx allele-correlation r² up to ~0.96 for `rs2304256`/`rs11085727`), so the fixed-effect IVW is a sensitivity estimate rather than an independent replicated effect.

ClinVar provides a complementary rare-variant signal, but it is for a different phenotype: 52 TYK2-only records classified Pathogenic or Likely Pathogenic (26 Pathogenic, 23 Likely pathogenic, 3 Pathogenic/Likely pathogenic) predominantly map to “Susceptibility to infection due to TYK2 deficiency” (46 traits) and “TYK2-related disorder” (6), including multiple protein-truncating alleles. These show that TYK2 loss has biological consequences, but they do **not** demonstrate a psoriasis-specific rare-variant effect. No ClinVar record for TYK2 plus psoriasis was returned.

**Strength of Link 1: strong genetic association and causal prediction; independent association and cis-eQTL/sQTL convergence; perturbation with genotype/stimulation controls in mice; no direct human skin causal perturbation.** The missing evidence for a stronger claim is a human skin or immune-cell TYK2 perturbation (e.g., CRISPR KO/knockdown or a selective JH2 chemical perturbation) measured against psoriasis-relevant transcriptomes, plus formal fine-mapping/colocalization and trans-ancestry replication; the public data assembled here cannot resolve those.

## Link 2: Target–drug (deucravacitinib ↔ TYK2)

### Direct structural engagement

The drug record is unambiguous: PubChem CID 134821691 is deucravacitinib, alternate name BMS-986165, formula C20H22N8O3, with InChIKey `BZZKEPGENYLQSC-FIBGUPNXSA-N`. The only difference from the non-deuterated ligand LB7 in 6NZP is the deuterium label on the N-methyl group; after removing isotopes the canonical SMILES and connectivity match exactly.

RCSB PDB 6NZP (X-ray, 2.35 Å, two TYK2 chains) has TYK2 residues 578–869, i.e. the JH2/pseudokinase domain (UniProt “Protein kinase 1” 589–875), with LB7 in both chains. I measured 53 ligand atoms against protein atoms: 22 protein residues are within 4.5 Å of LB7 in each chain, including `LEU595`, `GLY596`, `GLN597`, `GLY598`, `VAL603`, `VAL640`, `LYS642`, `ALA671`, `PHE672`, `THR687`, `GLU688`, `TYR689`, `VAL690`, `GLU691`, `HIS692`, `GLY693`, `PRO694`, `ARG738`, `ASN739`, `LEU741`, `SER758`, and `ASP759`. The ligand makes short polar contacts in both chains, including `N2–VAL690` (2.93 Å chain A; 2.50 Å chain B), `N6–ARG738` (3.07/3.09 Å), `H1–THR687` (3.08/3.00 Å), and `H12–SER758` (3.57/3.20 Å). The ligand sits in the JH2 regulatory pocket, not the JH1 ATP site, and αFold AF-P29597 model confidence in the JH2 range is high (mean pLDDT ≈ 83.1 over residues 575–875). The AlphaFold model was used only as a structural sanity check, not as evidence for binding.

Thus the structural record supports **direct, allosteric engagement of TYK2 JH2 by the exact deucravacitinib chemical entity**. It is a direct measurement (an experimental co-crystal), not docking. The 6NZP ligand is the non-deuterated parent; the parent-to-deuterated chemical identity is supported by the SDF/InChI comparison.

### Biochemical and functional selectivity

The PubChem assay records linked to CID 134821691 and the TYK2/JAK family give the following measurements (each is a raw assay result, not a database “mechanism” conclusion):

| assay/target | measurement | interpretation |
|---|---:|---|
| TYK2 JH2 recombinant HTRF probe displacement (AID 1579115) | IC50 = 0.2 nM | direct TYK2 JH2 engagement |
| TYK2 JH2 probe-displacement Ki (AID 1579116) | Ki = 20 nM | direct TYK2 JH2 engagement |
| TYK2 JH2 binding Kd (AID 2011264) | 0.003–0.008 nM | high-affinity TYK2 JH2 binding |
| JAK1 JH2 probe-displacement HTRF (AID 1579117) | IC50 = 1.0 nM | 5-fold less potent than TYK2 HTRF; weaker than the TYK2 0.2 nM IC50 |
| JAK1 JH2 binding Kd (AID 1975484 / 2011265) | 0.23–0.33 nM in one series; 0.23–0.33 nM and 0.52 nM in another | measurable JAK1 JH2 affinity; ~41-fold above TYK2 0.008 nM |
| JAK2 JH2 binding Kd (AID 2011234) | 10 nM | 1,250-fold above TYK2 0.008 nM |
| JAK1/JAK2/JAK3/TYK2 JH1 ATP-site binding (AID 1579111–14; 1975474–77) | IC50 >10,000 nM | no detected binding to the four JH1 domains |
| whole blood IFN-α→STAT1 TYK2 readout (AID 2072667) | IC50 = 34 nM | functional TYK2 pathway engagement |
| whole blood IL-6→STAT1 JAK1 readout (AID 2072668) | IC50 = 660 nM | ~19-fold weaker |
| whole blood IL-2→STAT5 JAK1/JAK3 readout (AID 2072669) | IC50 = 8,500 nM | ~250-fold weaker |
| whole blood GM-CSF→STAT5 JAK2 readout (AID 2072670) | IC50 = 26,900 nM | ~791-fold weaker |

The direct JH2 binding and JH1 nonbinding results are strong, cross-assay convergence: the compound engages the TYK2 pseudokinase domain and does not bind the catalytic JH1 domains at the tested range. The functional whole-blood results support substantial selectivity for the TYK2/JAK1-pairing hypothesis versus JAK1/3 and JAK2 readouts in the tested system. However, the JAK1 JH2 affinity and the 19-fold whole-blood JAK1 margin mean that **“selective” must be quantified rather than overstated as an absolute binary**. The structure also explains the measured selectivity qualitatively: the 23 contacted TYK2 JH2 pocket positions has a distinct sequence from JAK1/JAK2/JAK3 JH2 (alignment to the corresponding JAK1/JAK2/JAK3 JH2 domains gives 14/23, 13/23, and 11/23 identities, respectively), and deucravacitinib's contacts use TYK2-specific pocket geometry; the functional data show that this difference translates to measurable, but not perfect, separation.

**Strength of Link 2: direct structural measurement of exact drug at TYK2 JH2, plus direct biochemical binding and functional selectivity assays with JAK-family and JH1 negative controls. Selectivity is substantial but not absolute; a later whole-blood panel still detects JAK1 activity.**

## What the chain establishes, and what remains missing

- **Disease–target:** The evidence supports a genuine TYK2 psoriasis locus and a plausible causal mechanism through TYK2 dosage/activity. The GWAS replication, coding annotations, cis-eQTLs/sQTLs, local effect concordance, and directional MR are convergent. They justify **association + causal inference/prediction**, not a direct human causal perturbation. The heterogeneity of the MR estimate and LD among instruments are the main quantitative weaknesses. Missing: formal fine-mapping/colocalization with an independent tissue-matched dataset, trans-ancestry summary statistics, and controlled human skin/immune TYK2 perturbation.
- **Target–drug:** The exact chemical entity is directly observed in a crystal structure bound to TYK2 JH2, and direct biochemical and functional assays show potent engagement with JAK-family/JH1 controls. This supports direct engagement and substantial selectivity. The assertion of complete JAK-family selectivity is not supported by all public measurements because JAK1 JH2 binding and some JAK1 cellular activity are measurable. Missing: a same-protocol head-to-head selectivity panel (especially full kinome of non-JAK kinases), additional high-resolution structures in multiple JAK JH2 domains, and human disease-tissue exposure/occupancy data.

The overall chain is therefore **supported, with Link 1 strongest as genetic/causal-inference evidence and Link 2 strongest as direct measurement of JH2 engagement, while absolute selectivity remains a quantitative qualification**. A report of “TYK2 is the psoriasis target” and “deucravacitinib directly binds TYK2 JH2 with strong JAK-family selectivity” is warranted from the public raw data; “TYK2 loss is proven to cause human psoriasis” or “deucravacitinib has no JAK activity” would be stronger than the data support.
