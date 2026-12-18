# Gastric H+/K+-ATPase and omeprazole: what the raw records support

Two links were tested separately. The disease–target link is strong at the level of cell identity, domain architecture, and a directly observed cation site, and it stops short of a human genetic or pharmacological perturbation. The target–drug link is a chemical and structural plausibility argument. No omeprazole–pump complex, inhibition curve, or cysteine adduct was in the records used here, so that link is not direct.

## Data and processing

Sequences came from UniProt FASTA for human ATP4A (P20648, 1035 aa), pig ATP4A (P19156, 1034 aa), human ATP4B (P51164), pig ATP4B (P18434), and the paralogs ATP1A1 (P05023), ATP12A (P54707), and ATP2A2 (P16615). Pairwise global alignments used Biopython `PairwiseAligner` (match 1, mismatch −1, gap open −2, extension −0.5).

Structures were the PDBx/mmCIF files 6JXH (2.5 Å, K+-bound E2–MgF gastric pump), 5YLU (vonoprazan, HKT), 5YLV (SCH28080, 8WX), 7W47 (tegoprazan, 8BN), 7W4A (revaprazan, 8CK), and 8IJX (DQ-18, PZ0). Residue numbers were fixed by locating the DKTGT motif: its aspartate is author residue 385, pig residue 386, and human residue 387. For pig positions at or after 33, the human number is the pig number plus one, because the human chain has one extra N-terminal residue. Distances are Euclidean distances between parsed Cartesian coordinates. Covalent annotations were read from `_struct_conn`.

The human AlphaFold monomer v6 model (AF-P20648-F1, global pLDDT 88.38) was superimposed on 6JXH with a Kabsch fit of 987 paired Cα atoms.

Expression used the GTEx v8 gene-median TPM matrix (56,200 genes, 54 tissues) and the Human Protein Atlas v26 tables `rna_tissue_hpa.tsv` (20,151 genes, 40 tissues), `rna_single_cell_type.tsv` (20,151 genes, 155 cell types), and `normal_ihc_data.tsv`. Specificity is Yanai’s tau on the median or normalized values. Ranks are computed inside those matrices. IHC is antibody staining, not a mass measurement.

Omeprazole chemistry used PubChem CID 4594 (formula C17H19N3O3S, canonical SMILES `CC1=CN=C(C(=C1OC)C)CS(=O)C2=NC3=C(N2)C=C(C=C3)OC`). RDKit recalculated descriptors, generated an MMFF conformer ensemble, and tested reaction SMARTS. Ligand comparisons used RCSB chemical-component descriptors for HKT, 8WX, 8BN, 8CK, and PZ0.

UniProt function sentences were not used as evidence. They are similarity transfers (`ECO:0000250`) from other accessions.

## Link 1. Disease to target

**Claim tested.** ATP4A, with ATP4B, is the parietal-cell cation pump whose transmembrane site is the last common step of gastric acid secretion, so a block there does not depend on which secretagogue started the signal.

**What is directly measured.**

GTEx v8 median TPM places both subunits in stomach and almost nowhere else. ATP4A is 1206 TPM in stomach, rank 39 of 56,200 genes, and 96.7% of its cross-tissue median sum is in stomach (tau 0.9994). The next tissue is adrenal gland at 9.8 TPM. ATP4B is 1162 TPM, rank 43, with 99.4% of its sum in stomach (tau 0.9999); the next tissue is 0.78 TPM. Among 106 genes whose highest tissue is stomach and whose max exceeds 1 TPM, ATP4A and ATP4B rank 8th and 9th by stomach TPM. They sit with gastric epithelial genes (PGC, LIPF, PGA5, PGA3, GKN1, GIF), not with the broadly expressed pumps.

The same matrix rejects the obvious alternatives. ATP1A1 stomach fraction is 0.014 (tau 0.72; highest in thyroid). ATP12A is undetectable in stomach (max 4.3 TPM in skin). ATP2A2 stomach fraction is 0.007 (highest in skeletal muscle). Log1p Pearson correlation across the 54 tissues is 0.9999 on the raw scale and 0.84 on log1p for ATP4A versus ATP4B, against 0.16 for ATP4A versus ATP1A1 and −0.06 versus ATP12A.

HPA tissue nTPM agrees: ATP4A 629 in stomach versus 9.6 in pancreas (tau 0.9995, 98.2% of the sum), ATP4B 532 versus 6.8 (tau 0.9995). HPA single-cell nCPM puts the signal in parietal cells: ATP4A 4348 (rank 51 of 20,151; 94.9% of its cell-type sum; tau 0.9996; next cell type, gastric chief cells, 125). ATP4B is 7217 (rank 20; 97.0% of its sum; next is chief cells at 144, a 50-fold drop). ATP12A is 0 in parietal cells. HRH2 is present (165) but is higher in neutrophils (418). CCKBR is 85 in parietal cells and 74 in granulosa cells. CHRM3 is 289 in parietal cells and 2122 in salivary acinar cells. So the three secretagogue receptors are expressed in parietal cells, but none is parietal-specific. ATP4A/ATP4B are.

IHC with the HPA antibodies is high in glandular cells of both stomach samples for ATP4A (HPA039154, HPA076684; reliability “Enhanced”) and ATP4B, and not detected in 82 of 86 ATP4A cell-type calls. ATP4A is also high in late spermatids. That extra site is real in this table and is a limit on calling the protein stomach-exclusive at the protein level. The RNA tables do not show a matching testis peak (GTEx testis 2.0 TPM; HPA tissue testis 0.2).

The pig crystal is an alpha/beta heterodimer. Chain A aligns to P19156 and chain B to P18434. Human and pig ATP4A are 98.07% identical (1014 matches, 20 mismatches, one gap). The ion-site window (human 330–360), the TM5–TM6 window (780–830), and the phosphorylation window (370–400) are identical between human and pig. Human versus pig ATP4B identity is 85.9%. The AlphaFold human model, fit to 6JXH, has Cα RMSD 1.39 Å over 987 residues. After a transmembrane-only fit, TM5–TM10 is 0.81 Å and the window around Cys815 is 0.60 Å. The cytosolic domain moves more (2.58 Å), which is the expected E1/E2 difference, not a failure of the membrane site. pLDDT is 94.6 at Asp387, 95.9 at Glu797, and 89.1 at Cys815.

In 6JXH the K+ at author residue 1112 is coordinated by backbone carbonyls of pig Val339, Ala340, and Val342 and by side chains of Glu344, Asn793, Glu796, and Glu821. Those are human Val340, Ala341, Val343, Glu345, Asn794, Glu797, and Glu822. This is a transmembrane cation site, not the catalytic magnesium site. The phosphorylation aspartate, human Asp387, is 47.3 Å from that K+ at the Cα and its own Mg2+ is 6.1 Å from the aspartate Cα and 50.3 Å from the K+. The same separation is present in every inhibitor complex: the inhibitor sits on the luminal side of the ion site, and the nearest inhibitor atom is 48–55 Å from Asp386 OD1.

That geometry is the structural content of “terminal step.” Histamine, gastrin, and acetylcholine receptors are separate proteins. In these coordinates their signals can only reach acid secretion by driving this pump. The pump’s cation path is on the far side of the membrane from the ATP site, so occupying the luminal cation path, or covalently blocking a residue that lines it, stops H+/K+ exchange regardless of which receptor raised the stimulus. The receptors’ own expression supports the premise that more than one stimulus exists: HRH2, CCKBR, and CHRM3 are all detected in parietal cells and are not parietal-restricted, whereas the pump is.

**Conservation controls.** The phosphorylation motif DKTGT and the ion-site carbonyls and Asn/Glu ligands are shared with ATP12A and ATP1A1. Human Glu822 is an aspartate in ATP1A1 (Asp811) and ATP12A (Asp826). The cysteine nearest the ion, human Cys815, is cysteine only in ATP4A (pig Cys814). It is threonine in ATP12A and ATP1A1 and proline in SERCA. Cys824 is likewise ATP4A-specific (glycine in ATP1A1 and ATP12A). Cys122 is shared with ATP1A1 and ATP12A. So the cation site is a general P-type site; the two luminal cysteines beside it are not. Window identity versus ATP1A1 is 0.94 in the phosphorylation loop but only 0.69–0.71 in the ion-site helices.

**What this link does not show.** There is no human loss-of-function count, no Mendelian acid phenotype, and no secretagogue-by-secretagogue acid measurement in this analysis. GAST itself is essentially absent from the GTEx stomach median (0 TPM, rank 51,013), while HPA stomach nTPM for GAST is 9038 and HPA single-cell signal is in enteroendocrine cells. Bulk GTEx stomach samples miss that rare cell type. The parietal assignment is a normalized aggregate (nCPM), not a reanalysis of raw UMI counts. IHC is not quantitative. The crystal is pig, E2, with engineered mutations (including Tyr799Trp in 6JXH), not a wild-type human E1 structure. AlphaFold agreement reduces, but does not erase, that species gap.

**Strength.** Independent convergence of stomach-restricted RNA, parietal-cell-restricted single-cell RNA, stomach glandular protein staining, a 98% identical pig heterodimer, and a cation site 47 Å away from the ATP site. That is stronger than association and is a direct structural measurement of the pump. It is not a human causal perturbation.

## Link 2. Target to omeprazole

**Claim tested.** Omeprazole directly inhibits this pump under acid-relevant conditions, and that inhibition is why acid falls.

**What the chemistry shows.**

RDKit gives C17H19N3O3S, exact mass 345.1147, Crippen logP 2.90, TPSA 77.1, one H-bond donor, five acceptors, five rotatable bonds, and one unassigned stereocenter at the sulfinyl sulfur. Both enantiomers, written as `[S@]` and `[S@@]`, keep the same sulfinyl. SMARTS finds exactly one sulfinyl `[SX3](=O)([#6])[#6]`, one pyridine, and one benzimidazole. It finds no thiol, no disulfide, no sulfenamide, and no sulfone. The parent molecule therefore does not match a thiol-capture reaction.

The arrangement required for an acid-triggered rearrangement is present and is not generic. The pyridine nitrogen and the benzimidazole carbon attached to sulfur reach 3.20 Å in the closest of 75 MMFF conformers (median 4.94 Å). In a 67-conformer repeat, three conformers are at or below 3.4 Å, and the best of those is 2.45 kcal/mol above the minimum. A reaction that rewrites an aryl–S(=O)–CH2 group as an aryl–S–OH matches omeprazole and does not match methyl phenyl sulfoxide, the SCH28080 component 8WX, or the sulfonyl ligand HKT. Once that sulfenic acid is drawn (`COc1ccc2[nH]c(SO)nc2c1`), a second SMARTS with cysteine produces the disulfide `COc1ccc2[nH]c(SSC[C@H](N)C(=O)O)nc2c1` (C11H13N3O3S2, exact mass 299.0398) plus water. The same cysteine SMARTS gives zero products on parent omeprazole, on HKT, and on SCH28080. This is a graph transformation, not a measured rate or a binding pose.

Protonation changes the calculated logP only from 2.90 to 2.32. Charge, not that small logP shift, is what would trap a base in acid. No experimental pKa was measured here. As a sensitivity check only, a pyridine-like pKa of 4 would be about 0.1% protonated at pH 7 and 99.7% protonated at pH 1.5. That arithmetic is not evidence that omeprazole’s pKa is 4.

**What the pump structures show, and do not show.**

Every deposited gastric-pump inhibitor in this set is noncovalent. `_struct_conn` records beta-subunit disulfides (Cys131–152, 162–178, 201–262), N-glycan bonds, and the BeF/MgF link to Asp385. No inhibitor is in that table. Morgan fingerprints against omeprazole are low: HKT 0.103, 8WX 0.141, tegoprazan 0.128, revaprazan 0.091, PZ0 0.156. None of those ligands has a sulfinyl.

They do show where a luminal blocker sits. In 5YLV, SCH28080 comes within 3.42 Å of pig Cys814 SG (human Cys815) and 4.25 Å of pig Cys121 SG (human Cys122), and 7.01 Å from the Rb+ in the cation site. Vonoprazan in 5YLU is 3.39 Å from Cys814 SG and 3.05 Å from Glu344 OE2. Tegoprazan, revaprazan, and DQ-18 repeat the same neighborhood. The nearest ATP4A cysteine to the K+ in 6JXH is Cys814/human Cys815 at 8.93 Å; Cys122 is 13.16 Å and Cys824 is 13.48 Å. Those cysteines are on the luminal side of the membrane, 49–55 Å from the phosphorylation aspartate. A disulfide formed at Cys815 or Cys122 would sit on the cation path, not on the ATP site. Cys815 is the ATP4A-specific cysteine from the alignment above.

**What is missing.**

There is no PDB entry in which omeprazole, a sulfide, a sulfenic acid, or a sulfenamide is bound to ATP4A. There is no mass spectrum of a Cys815 or Cys122 adduct in this analysis. There is no ATPase assay, no pH-dependent IC50, and no control showing that a Cys815 mutation removes inhibition while a distant cysteine mutation does not. Docking was not used to fill that gap. The SMARTS disulfide uses a free cysteine and a pre-formed sulfenic acid; it does not show that the pump catalyzes or undergoes that reaction, and it does not identify which cysteine.

**Strength.** Prediction, plus a negative result: the parent drug is not itself thiol-reactive, and the crystallographic inhibitors of this pump act at a different chemical class in the luminal cation vestibule. The acid-activated disulfide mechanism is chemically coherent and points at an ATP4A-specific luminal cysteine. It is not a direct measurement of omeprazole engaging ATP4A.

## Conclusion

ATP4A/ATP4B is the parietal-cell H+/K+ pump. RNA, protein staining, sequence identity, and the pig cation site agree, and the cation site is physically separate from the ATP site and from HRH2, CCKBR, and CHRM3. Blocking that site would stop acid secretion downstream of all three stimuli. That disease–target link is convergent and structural, not a human knockout.

Omeprazole is a neutral, moderately lipophilic pyridylmethylsulfinyl benzimidazole. Its sulfinyl can be rewritten, on paper, as a sulfenic acid that forms a disulfide with cysteine, and the pump has ATP4A-specific cysteines in the luminal vestibule that noncovalent inhibitors already approach. That is a mechanism-level prediction. The public coordinates and the chemistry computed here do not show omeprazole bound to, or inhibiting, the pump.

## Files

Outputs are in `/app/analysis/output/`, including `expression_specificity.txt`, `gtex_rank_and_correlation.txt`, `hpa_celltype_controls.txt`, `hpa_tissue_rank.txt`, `sequence_alignment.txt`, `conservation_and_specificity.txt`, `domain_separation.txt`, `covalent_links.txt`, `alphafold_vs_crystal.txt`, `omeprazole_chemistry.txt`, and `disulfide_reaction.txt`. Structures and matrices are under `/app/analysis/data/`.
