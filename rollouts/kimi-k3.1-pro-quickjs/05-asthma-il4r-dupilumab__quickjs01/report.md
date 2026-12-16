# IL4R–asthma and dupilumab engagement: an unsuccessful-pilot report

## Scope and important limitation

This local pilot did **not** establish either link. The only relevant primary datum obtained was the reviewed UniProt IL4R sequence (P24394), retrieved as `rest.uniprot.org/uniprotkb/P24394.fasta` (941 bytes). The deposited protein is named **Interleukin-4 receptor subunit alpha**, organism *Homo sapiens*, gene **IL4R**. Its sequence starts with a signal-peptide-like segment, contains the N-terminal receptor sequence `KVLQEPTCVSDYMSISTCEWKMNGPTNCSTELRLLYQLVFLLSEAHTCIPENNGG...`, and the returned sequence has a transmembrane/cytoplasmic region and a long C-terminal tail. This is direct sequence-level evidence for the identity and topology of IL‑4Rα, **not evidence for asthma causation or dupilumab binding**.

No valid dupilumab–IL‑4Rα complex coordinates, asthma genotype/eQTL/GWAS data, transcriptomic data, or perturbation measurements were retrieved and analysed. Consequently, there is no basis here for claiming independent convergence, Mendelian-randomization causality, Th2/IL‑4/IL‑13 mediation, antibody engagement, epitope overlap, or competition with either cytokine.

## What was executed

* `P24394.fasta` was obtained from UniProt and inspected directly. This verifies the target identifier and supplies a receptor sequence for future mapping.
* Four guessed PDB downloads were checked against their **own deposited mmCIF metadata**, rather than presumed relevant:
  * **6W2M**: X-ray diffraction, 1.9980 Å; title concerns a DNA-polymerase abortive complex; entity metadata is DNA polymerase beta and DNA strands.
  * **7R40**: electron microscopy; spike glycoprotein and 87G7 antibody variable regions.
  * **8I83**: X-ray diffraction, 2.62 Å; “Crystal Structure of phosphinothricin dehydrogenase.”
  * **6W8S**: “Crystal structure of metacaspase 4 from Arabidopsis.”

All four are irrelevant and are explicitly excluded from the evidence. In particular, the coordinate counts first observed for 6W2M were not interpreted as IL4R or antibody evidence. These rejected probes illustrate why a PDB identifier or structural score alone would be inadequate.

## Link 1: genetic regulation of IL4R → asthma through Th2/IL‑4/IL‑13

**Evidence strength in this pilot: absent (not an association, MR result, or causal result).**

UniProt identity/sequence data cannot test whether IL4R regulatory variation influences asthma. There is no executed variant-to-expression association, asthma association, colocalization, Mendelian randomization, mediation analysis, or perturbation with controls. No valid quantitative claim is made about effect direction, variants, tissues, effect sizes, or pathway mediation.

The decisive missing observations would be matched raw variant/eQTL and asthma GWAS data, followed by colocalization and appropriately sensitivity-tested MR. Even that would support genetically instrumented causation only if its assumptions held. Establishing the **Th2/IL‑4/IL‑13 route**, rather than a non-Th2 mechanism, would additionally require allele-aware IL4R perturbation with negative controls and readouts of IL‑4 and IL‑13 signalling and downstream Th2 biology (for example receptor phosphorylation/STAT6 transcriptional response), ideally linked to an asthma-relevant cell or tissue phenotype.

## Link 2: dupilumab → extracellular IL‑4Rα and masking of the shared IL‑4/IL‑13 interface

**Evidence strength in this pilot: absent (no binding or interface measurement).**

The relevant receptor sequence was retrieved, but no dupilumab antibody sequence or relevant complex was obtained. Therefore I did not calculate contacts, buried surface area, epitope residues, ligand-interface overlap, or steric occupancy. No docking result is offered as binding evidence.

The most direct missing observation would be experimental dupilumab(or Fab)–IL‑4Rα ectodomain complex coordinates, verified from their deposited metadata and analysed for heavy/light-chain contacts with IL‑4Rα and geometric overlap with experimentally determined IL‑4 and IL‑13 receptor-binding interfaces. Structural overlap would demonstrate epitope/interface masking in that construct, while direct biophysical engagement would require a controlled binding assay (e.g. labelled IL‑4Rα with increasing antibody and an irrelevant-antibody control). Competitive masking of each cytokine would require separate competition/occupancy experiments or rigorously matched structural comparisons; binding to some part of the ectodomain alone would not establish that both cytokine interfaces are masked.

## Conclusion

The full requested causal/engagement chain is **not established by this limited pilot**. The only support obtained is direct verification of the human IL4R/IL‑4Rα sequence record. The strongest honest classification is that both disease-target and target-drug links remain **untested here**, rather than weakly positive. The rejected, unrelated structures must not be counted as negative biological evidence either: they merely show that no valid drug–target structural analysis was completed.