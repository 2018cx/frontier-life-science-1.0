# PRMT5 in ER+/RB-deficient breast cancer and pemrametostat engagement

## Executive conclusion

The two links do not have the same evidentiary strength.

| Link | Conclusion | Strongest evidence level |
|---|---|---|
| Disease–target: PRMT5 is a selective dependency in ER+/RB-deficient breast cancer | **Not established from the public raw data analyzed here.** PRMT5 is broadly essential, but the specific ER+/RB-deficient group is absent from the available CRISPR data. | Broad perturbation with controls; no context-specific causal estimate |
| Target–drug: pemrametostat binds human PRMT5 and produces interpretable inhibition | **Established for direct binding; moderately supported for cellular inhibition.** | Direct X-ray measurement plus independent cellular convergence |

The full chain therefore remains incomplete. The structural and cellular evidence strongly supports pemrametostat engagement of PRMT5. The disease–target link lacks the decisive observation: a controlled viability dependency comparison between ER+/RB-intact and ER+/RB-deficient breast cells, replicated in more than one model.

## Source discipline

I used PubChem only for compound identity and its 3D SDF. I did not use ChEMBL, BindingDB, DrugBank, DGIdb, Open Targets, STRING, KEGG/Reactome, Wikipedia, PubMed/Europe PMC, or a publication abstract as evidence. PubChem BioAssay records sourced from ChEMBL or BindingDB were excluded. GEO series narrative summaries were not used as evidence; GEO was used for sample annotations, raw count files, and the deposited differential-event table. RCSB titles and citations were not used to establish the result; the coordinates, structure factors, validation data, and my own calculations were.

## Data and processing

### Disease–target data

- DepMap Public 24Q4: `Model.csv`, Chronos `CRISPRGeneEffect.csv`, RNA expression `OmicsExpressionProteinCodingGenesTPMLogp1.csv`, the damaging-mutation matrix, PureCN absolute copy-number segments, screen QC, and common/nonessential control lists.
- Raw Avana read counts: 1,038,109,201 bytes, verified against the release MD5. I selected four PRMT5 guides, 2,040 common-essential control guides, and 2,801 nonessential control guides across 101 QC-passing sequences from 48 breast models. For each sequence, guide effects were calculated against its matched pDNA batch as `log2(count+1) - log2(pDNA+1)`, centered on the nonessential median and scaled so the essential median was -1. Guide and replicate medians were then collapsed by model.
- ER status was taken from explicit DepMap subtype strings (`ER+` or `ER, PR+`) for the primary analysis. Because most non-ER+ breast models were unlabeled rather than explicitly ER-negative, I also analyzed continuous `ESR1` RNA expression. The explicit ER+ group had median `ESR1` log2(TPM+1) 4.66, versus 0.32 in unlabeled breast models.
- RB deficiency was tested three ways: strict genetics (damaging RB1 mutation or absolute CN 0), broad genetics (strict or CN <=1), and low RNA (`RB1` log2(TPM+1) <1). No RB1 protein matrix was present in this release.
- All 53 breast models with a PRMT5 Chronos score had only QC-passing screens in the Achilles QC report (75 screens across Avana, KY, and Humagne-CD).

### Target–drug data

- PubChem CID 90241742, including its 3D SDF.
- RCSB PDB 9MGL coordinates and structure factors; substrate-bound PRMT5 structures 5FA5 and 4GQB; two other PRMT5 ligand structures, 6UXX and 6UXY, as spatial controls.
- UniProt O14744 and Q9BQA1 sequences; O14744 catalytic/binding-site annotations.
- PRISM Repurposing Public 24Q2: pemrametostat at 2.5 µM for five days, six treatment profiles across two cell pools, generally three replicates per line, with DMSO and bortezomib plate controls. I analyzed both raw and ComBat-corrected LFCs, used the deposited LFC PASS flag, and ran a sensitivity analysis requiring `n.PASS >= 2`.
- GEO GSE236497: three DMSO and three 500 nM pemrametostat MCF-7 RBKO samples, using the deposited IRFinder/DESeq2 event table as a near-raw cellular perturbation readout.

Key file checksums are in [data_manifest.json](/app/analysis/results/data_manifest.json).

## Link 1: disease–target

### Evidence supporting PRMT5 as a dependency

PRMT5 is a real, reproducible cellular dependency. It is in the DepMap inferred common-essential set. Across 1,178 models, its Chronos effect had median -1.017; 94.1% were below -0.5 and 52.5% were below -1. Across 53 breast models, the median was -0.999 and 92.5% were below -0.5.

The raw-count reprocessing independently supports that result. Three of four PRMT5 guides were strongly depleted after control normalization: model-level guide medians were -1.42, -0.15, -1.40, and -1.34. The weak second guide is an important limitation rather than a result to hide. The four-guide median agreed with the integrated Chronos score across 48 breast models (Pearson r=0.524, p=1.34e-4; Spearman rho=0.714, p=1.18e-8). This is perturbation evidence with pDNA, essential, nonessential, and screen-QC controls.

### Evidence against a selective ER+/RB-deficient dependency

The public data do not contain the required comparison group:

- There are 22 explicitly ER+ breast cancer models, 11 with PRMT5 CRISPR scores.
- ER+/RB-deficient models with a PRMT5 score: **0** under strict genetics, **0** under CN <=1, and **0** under low RB1 RNA.
- The only ER+ model with broad RB1 loss was HCC1500 (CN 1 with LOH), but it has no PRMT5 CRISPR score and retains `RB1` RNA expression of 3.89.
- The three strict RB1-deficient breast models were Du4475, MDA-MB-468, and CAL-85-1; none is ER+, and CAL-85-1 lacks a CRISPR score. Du4475 was not strongly PRMT5-dependent (Chronos -0.395; raw four-guide median -0.630).

There was no ER main effect: ER+ breast models had mean PRMT5 effect -0.994 (n=11), compared with -1.007 in other breast models (n=42; Mann–Whitney p=0.504). The raw Avana result was similarly null (ER+ mean -1.287, n=10; other mean -1.244, n=38; p=0.889).

A continuous model was used to avoid relying on incomplete labels. In 50 breast models, `PRMT5 effect ~ RB1 expression * ESR1 expression` gave an interaction coefficient of 0.051 per standardized unit, HC3 p=0.810. Across 17,916 genes, PRMT5 ranked 10,464 for this interaction and had FDR 0.910. Within the 11 explicit ER+ models, the RB1-expression coefficient was -0.047, p=0.746, genome-wide rank 13,911. These tests do not support an ER-specific RB1 interaction, although they are underpowered because no true ER+/RB-deficient model is present.

The broader DepMap data point in the opposite direction from a general RB1–PRMT5 synthetic lethality. Strict RB1-deficient models (n=81) had mean PRMT5 effect -0.873, versus -1.013 in the other 1,097 models (Mann–Whitney p=6.48e-4), meaning weaker, not stronger, dependency. Adjusting for inferred growth rate and lineage gave a coefficient of +0.131 (HC3 p=6.85e-4). This does not rule out an ER+/breast-specific effect, but it argues against treating RB1 loss alone as a pan-cancer PRMT5 dependency marker.

### Isogenic public data

GEO GSE236498 contains three WT and three RBKO replicates of MCF-7 and T-47D. The supplied count files validate the engineered models: normalized RB1 counts fell by log2 fold changes of -2.98 in MCF-7 (Welch p=0.00282) and -3.65 in T-47D (p=1.36e-4), while ESR1 remained detectable. This is useful perturbation-with-control evidence that the models are ER+ and RB-deficient.

It does **not** establish PRMT5 dependency. The files used transcript accessions as feature IDs, and every annotated PRMT5 RefSeq row had zero counts in all 12 samples, so the public count tables cannot test PRMT5 knockdown. No raw isogenic viability time course or raw genome-wide CRISPR count matrix for the RBKO-versus-WT dependency contrast was present in the GEO/SRA projects examined.

### Disease–target judgment

**Strength: weak and unresolved.** The data establish PRMT5 as a broad dependency and validate public RBKO models, but they do not establish selectivity for ER+/RB-deficient breast cancer. The missing observation is a replicated, controlled dependency contrast in matched ER+/RB-intact and ER+/RB-deficient cells, ideally with raw guide counts, non-targeting controls, multiple sgRNAs, and a viability time course. RB1 protein or phospho-RB status should also be measured because RNA and DNA alone can miss functional RB loss.

## Link 2: target–drug

### Direct binding and ligand identity

PDB 9MGL is a 2.25 Å X-ray structure of a human PRMT5–MEP50 complex containing MTA and ligand component A1BLM. The modeled PRMT5 chain exactly matches UniProt O14744 residues 13–637. All 304 modeled MEP50 residues also match UniProt Q9BQA1 position by position; residues 243–247 are unmodeled. Refinement values were R=0.192 and Rfree=0.268, with 94.3% overall completeness and 24,898 unique reflections.

I rebuilt the ligand chemical graph from the mmCIF component tables and assigned stereochemistry from its 3D coordinates. It has formula C24H32N6O3, one S stereocenter, and InChIKey `JLCCNYVTIWRPIZ-NRFANRHFSA-N`, exactly matching the PubChem pemrametostat SDF. This identifies the bound ligand independently of the PDB title.

The ligand is directly supported by electron density. My 2.0 Å local real-space correlation was 0.886; the wwPDB validation report gives ligand RSCC 0.895, RSR 0.111, occupancy 1.0, and all 65 atoms assessed. Ligand heavy-atom mean B-factor was 52.2 Å², versus 42.5 Å² for pocket atoms, so parts of the ligand are more mobile than the surrounding protein.

### Catalytic-pocket placement and mechanism

The ligand contacts 17 PRMT5 residues and no MEP50 residue within 4 Å. It is 90.5% buried by heavy-atom SASA in the PRMT5–MEP50–MTA complex. Two well-formed hydrogen bonds were identified from deposited hydrogens:

- ligand N1–H to Phe577 O: 3.25 Å, D–H–A angle 164.3°;
- Phe580 N–H to ligand O1: 2.83 Å, angle 160.6°.

The closest contact is ligand O2 to catalytic Glu444 OE2 at 2.42 Å; its 100.7° hydrogen angle is too poor to call it a canonical hydrogen bond. Other UniProt-annotated catalytic/pocket contacts include Glu435 at 3.35 Å, Phe327 at 3.14 Å, and Lys333 at 3.78 Å. MTA is adjacent, with a minimum ligand–MTA distance of 3.91 Å. No covalent or metal-mediated bond is present.

To test whether this placement could explain inhibition, I superposed PRMT5 from 9MGL onto two substrate-bound structures. Against 5FA5, 625 Cα atoms aligned at 0.465 Å RMSD and the 20 common MTA atoms at 0.308 Å RMSD. Pemrametostat then collided directly with H4 Arg3: minimum distance 0.38 Å, with 28 ligand–peptide atom pairs below 2 Å. Against 4GQB, 625 Cα atoms aligned at 0.495 Å RMSD; the minimum distance to the H4 peptide was 0.59 Å, with 60 pairs below 2 Å. In contrast, two other PRMT5-bound ligands remained 5.62 and 6.14 Å from H4 Arg3 after the same superposition, with zero pairs below 3 Å.

This is direct structural evidence for binding and a clear substrate-occlusion mechanism in the MTA-bound state. It is not, by itself, a measurement of affinity or catalytic rate.

### Cellular inhibition and independent convergence

PRISM provides controlled cellular perturbation evidence. Across 887 models, the median replicate-level pemrametostat LFC was -0.874 at 2.5 µM. Among 712 models with PRMT5 CRISPR scores, pemrametostat LFC correlated with PRMT5 gene effect in the expected direction: Pearson r=0.146, p=9.46e-5 using ComBat-corrected LFC, and r=0.155, p=3.44e-5 using raw LFC. The correlation is modest, but PRMT5 ranked 105th of 17,916 genes by p-value for the corrected LFC (FDR 0.016), a top-0.6% result. Restricting to lines with at least two passing replicates gave r=0.153, p=4.33e-5.

A second screen compound, EPZ015666, correlated with pemrametostat across 469 models (Pearson r=0.496, p=1.65e-30). This is supportive convergence, not proof of target specificity.

The GSE236497 event table adds an interpretable RNA-processing phenotype. Of 2,777 significant intron-retention events, 2,746 (98.9%) increased after pemrametostat, with median log2 fold change 1.63 across 1,194 genes. This is consistent with a broad splicing perturbation, but it is a processed event table and lacks a target-negative drug control, so it cannot establish on-target action alone.

### Target–drug judgment

**Strength: strong for direct binding, moderate for inhibition.** The exact ligand identity, density-supported co-complex, catalytic-pocket contacts, and substrate overlap are direct structural measurements. PRISM dependency convergence and the intron-retention phenotype provide independent cellular support. What remains missing is an allowed, raw purified-enzyme dose-response or direct affinity measurement with human PRMT5/MEP50, peptide substrate, and controlled SAM/MTA concentrations. The PRISM screen is single-dose and cannot supply an IC50 or Kd.

## Overall judgment

The target–drug link is well supported: pemrametostat is physically present in the human PRMT5 catalytic/substrate pocket, and the geometry provides a coherent substrate-competitive inhibition mechanism in the MTA-bound complex. Cellular viability and splicing data independently support a PRMT5-related inhibitory phenotype.

The disease–target link is not established by the public raw data analyzed here. PRMT5 is reproducibly essential, but it is not selective in the available models, and the crucial ER+/RB-deficient CRISPR group is empty. The full triplet should therefore be reported as **strong target engagement with an unresolved disease-selectivity claim**, not as a fully rebuilt causal chain.

## Reproducibility

The main analyses can be rerun with:

```sh
python /app/analysis/scripts/analyze_structure.py
python /app/analysis/scripts/depmap_explore.py
python /app/analysis/scripts/depmap_genomewide_interaction.py
python /app/analysis/scripts/analyze_avana_raw.py
python /app/analysis/scripts/analyze_prism_replicates.py
python /app/analysis/scripts/analyze_geo_rbko_counts.py
python /app/analysis/scripts/analyze_geo_splicing.py
python /app/analysis/scripts/make_evidence_summary.py
```

Primary outputs are [structure_summary.json](/app/analysis/results/structure_summary.json), [depmap_master_selected.csv](/app/analysis/results/depmap_master_selected.csv), [depmap_breast_genomewide_rb_esr1_interaction.csv](/app/analysis/results/depmap_breast_genomewide_rb_esr1_interaction.csv), [avana_breast_prmt5_raw_model_summary.csv](/app/analysis/results/avana_breast_prmt5_raw_model_summary.csv), [prism_pemrametostat_replicate_summary.csv](/app/analysis/results/prism_pemrametostat_replicate_summary.csv), [geo_rbko_wt_counts_summary.csv](/app/analysis/results/geo_rbko_wt_counts_summary.csv), and [evidence_summary.json](/app/analysis/results/evidence_summary.json).
