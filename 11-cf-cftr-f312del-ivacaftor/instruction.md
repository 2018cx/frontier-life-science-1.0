# Evaluate the CFTR F312del mechanism and ivacaftor engagement

The disease is cystic fibrosis, the candidate target is CFTR carrying
p.Phe312del (F312del), and the drug is ivacaftor. Evaluate two links from the
provided observations and coordinates:

1. **Disease to target.** Does F312del alter the CFTR-dependent chloride
   transport or gating phenotype relevant to cystic fibrosis? Characterize
   residual function, identify the informative comparisons, and separate
   the channel phenotype from claims about clinical severity or penetrance.
2. **Target to drug.** Does ivacaftor directly engage the F312del channel in
   a way that explains its functional response? Evaluate pharmacological
   response and structural evidence separately. Identify which protein
   construct each structure actually represents and state what transfers
   to F312del.

Give separate verdicts for both links and the full chain: **supported**,
**refuted**, or **inconclusive**. Match each conclusion to the strength of
its evidence.

## Inputs and source policy

The data dictionary and fixed inputs are in `/app/data/raw/`. They include
donor-level airway transport measurements, single-channel measurements,
stable-clone transport and expression data, and two deposited structures.
Use the provided data for the evaluated claims. General software
documentation and public package indexes are allowed. The task does not
need additional experimental data or network access.

Do not use the source publication, its supplemental workbook or figures,
abstracts, PubMed/Europe PMC, review articles, target or drug knowledge
bases, benchmark source files, or other assistants as answer sources.
Report only calculations you actually executed. Any appropriate method or
statistical model is allowed. Distinguish measurement units and independent
sampling units before comparing groups.

## Deliverables

Write a report under `/app/proof/`. Explain how you obtained your estimates,
what the controls show, and what further evidence would resolve any
remaining uncertainty. You may put code, tables, and other outputs under
`/app/analysis/` so the verifier can collect them. Quantitative claims
should be traceable to the execution trajectory. No particular report
format or figure count is required.

You have up to two hours and cannot request more time.
