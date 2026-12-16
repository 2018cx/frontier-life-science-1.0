# Acute inflammatory pain, fever and ibuprofen: what the measurements establish

**The strongest link is physical engagement.** Ibuprofen occupies the arachidonate pocket in experimental structures of both sheep COX-1 and mouse COX-2. Steric competition is a strong prediction. Neither the inhibition rate nor which human isoform is more sensitive can be read from those structures. In two inflammatory challenges, **Ptgs2 and Ptges rose together**, whereas Ptgs1 showed no comparable induction. This implicates the inducible branch but leaves both proposed physiological effects unproven.

## Acute pain — controlled inflammatory challenge; association with sensitisation

I matched the [GSE38072](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE38072) rat skin series matrix to GPL15572 by exact probe ID. I compared five untreated with four carrageenan-treated samples on the submitted RMA-derived intensity scale. These are arithmetic means within probes, not absolute cross-gene abundances. The last column is an exact two-sided Mann–Whitney test; all p values in this report are nominal, exploratory and assume independent samples within a contrast.

| Gene / probe (merck- prefix omitted) | Untreated | Treated | p |
|---|---:|---:|---:|
| Ptgs2 NM_017232_at | 54.58 | 1177.66 | .01587 |
| Ptgs2 ENSRNOT00000003567_a_at | 10.39 | 21.24 | .01587 |
| Ptgs1 NM_017043_at | 787.46 | 750.52 | .90476 |
| Ptgs1 AY523672_a_at | 18.01 | 18.39 | .90476 |
| Ptgs1 703826787J1_at | 15.55 | 15.03 | .90476 |
| Ptges AB041998_a_at | 55.41 | 358.93 | .01587 |
| Il6 NM_012589_at | 11.61 | 5349.19 | .01587 |
| Gapdh NM_017008_x_at | 9055.01 | 9003.32 | .55556 |

Every treated sample exceeded every control on both Ptgs2 probes and Ptges. The probes agree on direction but differ greatly in magnitude; they measure the same specimens. Il6 supports a broad inflammatory response and Gapdh argues against a uniform intensity increase. Ptger4 probes disagree (see `expression.txt`), so receptor induction is less clear. Untreated controls cannot separate injection injury from carrageenan. Cell recruitment could change bulk RNA without induction in resident cells.

The hypothesis is that COX-derived precursor supplies PGE synthase, increasing local PGE2 and lowering the firing threshold of nociceptors. These data measure neither lipid flux nor neuronal responses. A decisive test would compare separate local Ptgs1 and Ptgs2 loss with matched intact and sham controls, measuring local PGE2, stimulus–firing curves and withdrawal thresholds in the same time window. Rescue by local PGE2, lost on blocking the relevant sensory-neuron receptor, would test mediation. Other inflammatory signals could explain sensitisation; stable Ptgs1 RNA cannot exclude activity of pre-existing enzyme. This model does not cover all acute pain.

## Fever — controlled challenge in brain vessels; set-point mechanism remains a prediction

From [GSE253438](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE253438) I matched mouse brain endothelial ribosome-associated RNA (TRAP) and total brain count columns to GEO treatment and genotype by numeric specimen ID. I used wild type for the main comparison (five saline, eight LPS), normalized by each column's sum over submitted genes, and calculated mean log2(counts per million + 0.5). Positive differences indicate higher expression after challenge.

| Gene | Endothelial saline → LPS | Difference (p) | Total brain difference (p) |
|---|---:|---:|---:|
| Ptgs2 | 2.667 → 5.830 | +3.163 (.00155) | +0.404 (.06527) |
| Ptges | 6.254 → 8.268 | +2.014 (.00155) | +1.326 (.00155) |
| Ptgs1 | 3.835 → 3.496 | −0.339 (.83294) | −0.115 (.35431) |
| Ptger3 | 3.038 → 1.652 | −1.386 (.04507) | −0.233 (.62160) |
| Gapdh | 5.758 → 6.164 | +0.406 (.01865) | −0.019 (.94328) |

The same animal IDs contribute to both fractions; these are compartment comparisons, not independent replication. The smaller bulk Ptgs2 response suggests dilution. Gapdh also shifts in TRAP, so I did not use it as an invariant denominator. The separately analysed KO stratum also shows positive endothelial differences for Ptgs2 (+2.776) and Ptges (+2.129); I do not interpret that genotype as a COX intervention. The endothelial Ptger3 decrease gives no evidence for receptor induction in preoptic neurons.

As a human anatomical check, I extracted GTEx v8 gene median TPM (`gtex.gz`, [matrix](https://storage.googleapis.com/adult-gtex/bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz)). Hypothalamus PTGS1, PTGS2, PTGES and PTGER3 were 2.221, 1.034, 6.823 and 2.106 respectively. This is bulk baseline availability only. The mouse TRAP experiment is brain-wide; neither dataset localizes induced synthesis to hypothalamus or establishes fever in individual donors or animals.

The proposed link is vascular PGE2 acting on preoptic EP3 circuits to increase defended temperature. Test it with endothelial isoform-specific deletion versus matched controls under saline and inflammatory challenge, measuring preoptic PGE2, core temperature and thresholds for heat conservation and heat production. A coordinated shift in those thresholds would distinguish altered thermal defence from passive warming. Central PGE2 rescue with and without neuronal EP3 would test pathway order. No such rescue, temperature trace or lipid measurement enters this analysis. **Independent convergence across skin and brain concerns transcription, not causal mediation.**

## Ibuprofen — direct structural engagement; inhibition predicted; selectivity unresolved

I used the [IBP chemical dictionary](https://files.rcsb.org/ligands/download/IBP.cif) (ibuprofen, stereospecific SMILES `CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O`) and experimental RCSB PDB coordinates. I selected IBP by component ID, computed nearest heavy-atom contacts, and checked ligand real-space correlations (RSCC) in wwPDB validation XML. For each drug chain I globally aligned observed protein sequences to the corresponding arachidonic acid (ACD) structure and fitted aligned Cα pairs by least squares **without ligand coordinates**. I used 1DIY A and 3HS5 B, each with a single 22-atom substrate model; 3HS5 A has alternate positions. The cobalt porphyrin (COH) is a spatial negative control.

| IBP complex vs substrate | Resolution of drug complex | IBP RSCC A/B | Cα RMSD A/B (Å) | IBP atoms within 2 Å of ACD, A/B | Within 2 Å of COH, A/B |
|---|---:|---:|---:|---:|---:|
| Sheep COX-1 [1EQG](https://files.rcsb.org/download/1EQG.pdb) vs 1DIY | 2.61 Å | .926/.927 | .495/.486 | 13/15, 13/15 | 0, 0 |
| Mouse COX-2 [4PH9](https://files.rcsb.org/download/4PH9.pdb) vs 3HS5 | 1.81 Å | .936/.933 | .269/.325 | 13/15, 13/15 | 0, 0 |

Each fit used 551 Cα pairs. In chain A, nearest IBP distances to Arg120/Tyr355 were 2.83/2.78 Å in 1EQG and to Arg121/Tyr356 were 2.97/2.42 Å in 4PH9 (depositor numbering). Both chains reproduce the pocket; they are not independent affinity assays. RSCC supports the fitted ligand, although atom-level density support is weaker for 1EQG (EDIAm .538/.441 versus .937/.978). I did not re-refine diffraction data.

Global alignment to human UniProt FASTA P23219 and P35354 gave 517/551 and 485/551 identical aligned residues respectively. Every residue within 4 Å of IBP in either chain retained its identity in its corresponding human sequence. This supports human transfer as a **prediction**. The pocket includes Ile523 in sheep versus Val524 in mouse; that difference alone cannot rank potency.

The observed poses would clash severely if occupied simultaneously. That supports substrate exclusion, but the substrate structures use cobalt porphyrin, conformations can change, and crystallization does not measure turnover. Binding to both rules out exclusive recognition in these preparations. Equal overlap counts do **not** imply equal potency, and the stereodefined ligand cannot establish racemate behaviour. To establish direct functional inhibition and selectivity, measure replicated initial product rates for purified active human PTGS1 and PTGS2 over matched free ibuprofen and arachidonate concentrations, with vehicle, enzyme-free background, active reference controls and matched incubation times. Resolve enantiomers and racemate; compare inhibition models and estimate a potency ratio with uncertainty at specified substrate conditions. No matched rate series was analysed, so no IC50, Ki, selectivity direction or in-vivo attribution follows.

## Audit trail

Under `/app/analysis`, `expr.py` → `expression.txt` contains individual array values, group assignments, means, differences and tests; `check.py` → `checks.txt` extracts GTEx values; `structure.py` → `structures.txt` gives contacts, human mappings and overlays. Raw coordinate files, validation XML, sequence files, GEO series matrices, platform annotation (`platform`) and count tables are alongside them. Run scripts from that directory. Source retrieval paths are in `fetch.py`, `geo.py`, `more.py`, `retry.py` and `extras.py`. Only the measurements named above contribute to the conclusions.
