# MAPT/tau in Alzheimer's disease, and whether sildenafil engages it

Two links were tested separately from primary records. Neither was taken from a precomputed target–disease or target–drug database.

## Link 1. Disease–target: MAPT/tau and Alzheimer's disease

**Strength: association, shared with other tauopathies. Not an AD-specific or MAPT-specific causal measurement.**

### Data and processing

Harmonized GWAS summary statistics were pulled by tabix for GRCh38 chromosome 17, around MAPT (ENSG00000186868, 45,894,278–46,028,334).

| Study | Accession | Trait | Sample | Window |
|---|---|---|---|---|
| Consensus European AD meta-analysis | GCST90704648 | Alzheimer's disease | 56,184 cases, 90,919 controls; effective N at the tag SNP 122,440 | 45.0–47.0 Mb, 9,622 variants |
| Nalls et al. PD meta-analysis | GCST009324 | Parkinson's disease | 15,056 cases, 12,637 controls | 43.0–49.0 Mb, 30,417 variants |
| PSP GWAS | GCST90565775 | Progressive supranuclear palsy | 446 cases, 3,463 controls | 43.0–49.0 Mb, 16,713 variants |
| Blood urea nitrogen GWAS | GCST90018948 | Blood urea nitrogen | non-neurologic control | 45.0–47.0 Mb, 10,626 variants |

Effects were aligned on rsID and on effect/other allele. PSP odds ratios were converted with `beta = log(OR)`. Gene bodies came from Ensembl overlap of 17:45.0–47.5 Mb. Coding intervals came from the canonical MAPT transcript ENST00000262410 (protein ENSP00000262410, 833 aa; CDS 45,962,338–46,024,171, 2,502 nt).

### Evidence for a MAPT-region association with AD

Inside the MAPT gene body, 1,147 variants were tested. The minimum p-value is 6.94×10⁻¹¹ at rs62062283 (position 46,017,689; effect allele A, beta −0.066, SE 0.010, EAF 0.224). Across MAPT ±500 kb the lead is rs113531100 at 46,177,320, p = 3.22×10⁻¹¹, beta −0.068, which falls in KANSL1, not MAPT. Of 2,420 variants with p < 5×10⁻⁸ in the 45–47 Mb extract, 581 sit in MAPT and 601 sit in KANSL1.

The H1/H2 inversion tag rs8070723 (46,003,698, inside MAPT) has effect allele G, beta −0.0633, OR 0.939, SE 0.0100, p = 2.67×10⁻¹⁰, EAF 0.226. Heterogeneity across the AD cohorts is modest (I² = 17.8, HetP = 0.147). The same allele and nearly the same beta recur at rs9468, rs1052553, and rs17649553 (OR about 0.94, EAF about 0.23).

A flanking negative interval on the same chromosome, 45.00–45.35 Mb, has minimum p = 6.5×10⁻⁴ and no genome-wide significant variant (2,048 variants). Median χ² is 0.65 there (λGC 1.43) versus 5.56 inside 45.6–46.8 Mb (λGC 12.2). The AD signal is regional, not a chromosome-wide artifact of this file.

### Evidence against AD specificity and against a MAPT-only effect

The same alleles associate at least as strongly with PD and PSP.

| rsID | Where | AD beta (p) | PD beta (p) | PSP beta (p) | BUN beta (p) |
|---|---|---|---|---|---|
| rs8070723 G | MAPT, H1/H2 tag | −0.063 (2.7×10⁻¹⁰) | −0.198 (1.3×10⁻¹¹) | −1.402 (7.8×10⁻³⁰) | −0.0014 (0.62) |
| rs1052553 G | MAPT coding exon | −0.065 (1.1×10⁻¹⁰) | −0.196 (1.9×10⁻¹¹) | −1.400 (9.7×10⁻³⁰) | −0.0013 (0.64) |
| rs62062283 A | MAPT gene body | −0.066 (6.9×10⁻¹¹) | −0.200 (7.4×10⁻¹²) | −1.482 (6.7×10⁻²³) | −0.0014 (0.62) |
| rs199515 C | downstream, near NSF/WNT3 | +0.071 (6.5×10⁻¹²) | +0.154 (5.3×10⁻⁸) | +1.252 (7.9×10⁻²⁶) | +0.0004 (0.89) |
| rs242557 A | MAPT intron | +0.022 (0.011) | +0.037 (0.10) | +0.702 (2.1×10⁻²⁰) | +0.0053 (0.006) |

Allele-matched z-scores inside the MAPT body: AD versus PD, Pearson r = 0.963 (936 variants); AD versus PSP, r = 0.978 (746 variants). Every AD variant with p < 1×10⁻⁵ in the ±1 Mb window has the same sign in PD and in PSP. AD versus blood urea nitrogen in the same ±1 Mb window is r = 0.024 (p = 0.056, 6,304 variants). Inside the MAPT body the BUN correlation rises only to r = 0.227, and the H1/H2 tags themselves are null for BUN (p ≈ 0.6). The shared signal is not a generic property of every GWAS at this locus. It is shared across AD, PD, and PSP.

Gene-body minimum p-values show the same haplotype covering several genes, not a peak confined to MAPT:

| Gene | AD min p | PD min p | PSP min p | AD variants with p < 5×10⁻⁸ |
|---|---|---|---|---|
| MAPT | 6.9×10⁻¹¹ | 1.5×10⁻¹² | 2.0×10⁻³⁰ | 581 |
| KANSL1 | 3.2×10⁻¹¹ | 1.0×10⁻¹² | 2.6×10⁻³⁰ | 601 |
| CRHR1 | 2.9×10⁻¹⁰ | 5.5×10⁻¹² | 5.2×10⁻³⁰ | 122 |
| NSF | 3.4×10⁻¹¹ | 6.5×10⁻¹² | 3.8×10⁻²⁷ | 22 |
| WNT3 | 6.1×10⁻¹² | 1.5×10⁻⁸ | 5.5×10⁻²⁶ | 25 |
| ARHGAP27 | 3.7×10⁻⁸ | 3.4×10⁻⁹ | 7.7×10⁻²⁷ | 11 |

Fifty-kilobase bins from 45.65 Mb through 46.25 Mb all have maximum |z| above 6. The inversion haplotype is long. Common variation here cannot assign the association to MAPT rather than KANSL1, CRHR1, or NSF.

Coding variants do not rescue that assignment. Twenty single-nucleotide variants in the canonical CDS were present. The nine with p < 5×10⁻⁸, including rs1052553, have EAF 0.225–0.226 and beta −0.0635 to −0.0646, indistinguishable from the noncoding H1/H2 tags. They behave as haplotype tags, not as independent coding effects. rs242557, an intronic MAPT variant often discussed separately, is only nominal in this AD meta-analysis (p = 0.011) while it is strong in PSP (p = 2.1×10⁻²⁰).

### What this does and does not show

The data support a replicated common-variant association between the 17q21.31 MAPT haplotype and AD case status. The same haplotype is associated with PD and, with a much larger effect, with PSP, so the link is to tau-region risk shared across these diseases rather than to AD tissue state alone. This is association. It is not a perturbation, not a fine-mapped causal variant, and not a direct measurement of tau pathology in AD brain.

Missing observations, if a stronger claim is required:

- A colocalization or conditional analysis that asks whether the AD signal is the same variant as the PSP/PD signal, or a different variant inside the haplotype. Summary statistics alone, without an LD reference panel matched to these cohorts, cannot separate those.
- A coding or structural allele whose AD effect survives conditioning on the H1/H2 tags.
- Tissue measurements (paired neuropathology and genotype, or a tau-PET / CSF phospho-tau QTL) that tie the AD risk allele to tau burden rather than to diagnosis. Those were not in the files analyzed here. The circulating total-tau GWAS (GCST90095138) is a different phenotype and was not genome-wide extracted.

## Link 2. Target–drug: sildenafil and human MAPT/tau

**Strength: no direct engagement. The structural evidence places sildenafil on PDE5A. A direct tau-binding claim is not supported, and docking was not used to invent one.**

### Data and processing

Sildenafil was taken from PubChem CID 135398744: C22H30N6O4S, InChIKey `BNRNXUUZRGQAQC-UHFFFAOYSA-N`, XLogP 1.5, 1 donor, 8 acceptors, TPSA 118, 7 rotatable bonds. RDKit reproduced that InChIKey from the PubChem SMILES.

RCSB was searched for every entry whose polymer entity references UniProt P10636 (tau). That returned 330 entries. Their non-polymer ligands were read from the RCSB GraphQL API. Separately, UniProt O76074 (PDE5A) returned 52 entries, which were queried the same way. The sildenafil complex 1TBF was downloaded as mmCIF. Ligand contacts were heavy-atom distances ≤ 4.0 Å between ligand VIA and chain A. Sequence comparison used the UniProt sequences and a local alignment (match 2, mismatch −1, gap open −2, extension −0.5) against 40 shuffled tau sequences. AlphaFold model AF-P10636-F1 v6 supplied per-residue pLDDT.

### Evidence that sildenafil engages PDE5A, not tau

In 1TBF (1.30 Å), the ligand is named VIA, synonym “SILDENAFIL; VIAGRA”, formula C22H30N6O4S, the same formula and the same chemical name as PubChem CID 135398744. Thirty-three ligand atoms are present. Eleven PDE5A residues have a heavy atom within 4.0 Å: Tyr612, Leu725, Leu765, Ala779, Val782, Ala783, Phe786, Leu804, Met816, Gln817 (minimum 2.84 Å), and Phe820. The active-site metals Zn and Mg are 6.5 Å and 5.9 Å from the ligand, so the pocket is the catalytic site of PDE5A (chain A residues 534–858 of O76074), not a second protein.

The same ligand identifier VIA, with the same formula, is also present in PDE5A entries 1UDT, 2H42, and 3JWQ. No tau entry contains VIA, the sildenafil name, or formula C22H30N6O4S. Tau structures that do contain organic molecules contain unrelated compounds (peptide-site ligands, cytoskeletal nucleotides, filament binders). Absence from this set is not proof that binding is impossible. It is proof that no deposited experimental complex shows it.

PDE5A and tau do not share a recognizable catalytic domain. The best local alignment of the 1TBF catalytic slice (residues 534–860, 327 aa) against full-length tau is a 6-residue fragment (score 9.0). Forty shuffled tau sequences give a mean score 9.43 and a maximum 13.0, so the real alignment is at the noise floor. Amino-acid composition also differs: tau is 12.3% proline and 10.4% serine; the PDE5A catalytic slice is 2.8% proline and 4.9% serine. Tau has four short microtubule-binding repeats (residues 561–685) and no annotated nucleotide-binding or PDE domain in the UniProt feature table.

AlphaFold v6 for P10636 has a global pLDDT of 49.2. Only 7.5% of residues are ≥70 and none are ≥90. The N-terminal 560 residues have mean pLDDT 44 and no residue ≥70. The microtubule-binding repeats reach mean 65, and the longest stretch ≥70 is 15 residues. There is no stable pocket in this model comparable to the PDE5A catalytic site into which a docking pose could be interpreted as engagement.

### What would be required for a direct-engagement claim

One of the following, none of which is in the public structures or sequences used here:

- A tau–sildenafil complex, or a biophysical binding isotherm (SPR, ITC, NMR chemical-shift perturbation) with a dissociation constant, a saturation curve, and a negative-control protein.
- A competition experiment against a validated tau ligand, with sildenafil displacing it at a concentration consistent with direct binding.
- A mutation in tau that abolishes a measured sildenafil interaction while leaving a PDE5A control intact.

A change in phospho-tau downstream of PDE5A–cGMP signaling would be pathway modulation. It would not be direct engagement of MAPT, and no such phospho-tau count was reanalyzed here because it would not answer the binding question.

## Conclusion

MAPT-region common variation is associated with Alzheimer's disease, at the H1/H2 haplotype, with an odds ratio of about 0.94 for the G allele of rs8070723 in a 56,184-case European meta-analysis. The same alleles, with the same sign and correlated z-scores, associate with Parkinson's disease and more strongly with progressive supranuclear palsy, and the signal spans KANSL1, CRHR1, NSF, and WNT3 as well as MAPT. That is a real but non-specific association. It is not evidence that MAPT itself, rather than the haplotype, is the AD gene, and it is not a causal or tissue measurement.

Sildenafil is the ligand in the PDE5A crystal structure 1TBF and in three other PDE5A entries. It is not present in any of 330 tau PDB entries. Tau and the PDE5A catalytic domain do not align above shuffled-sequence background, and the AlphaFold model of tau is mostly low-confidence. Direct engagement of human MAPT/tau by sildenafil is not established. The supported drug relationship is binding to PDE5A. Anything from that enzyme to tau would be indirect, and this analysis does not measure it.
