# ADRB2–asthma–salbutamol evidence audit

## Outcome of this limited pilot

**The available raw-data analysis does not establish either requested link.** This is an evidential limitation of the retrieved and inspected data, not evidence against the biological hypothesis. I therefore do not classify either link as causal, direct, predictive, or even a disease association.

| Link | Evidence reached here | Strength |
|---|---|---|
| ADRB2 signalling in airway smooth muscle → relaxation during acute bronchospasm | No raw human airway expression, smooth-muscle perturbation, or bronchoconstriction/bronchodilation measurements were successfully obtained and analysed. | **Not tested by this pilot** |
| Salbutamol → functional ADRB2 activation, selectivity over ADRB1, and bronchodilation | No analysed salbutamol–human-ADRB2 functional or occupancy measurement and no paired ADRB1/ADRB2 concentration–response data were obtained. | **Not tested by this pilot** |

## Data actually inspected

I fetched coordinate/archive text directly from RCSB and used JavaScript to filter the deposited mmCIF metadata for experimental method, entry title, entities, non-polymer components, and ligand-name matches. The inspected controls were:

- **7JJO**: electron-microscopy coordinate entry; its metadata explicitly describes an **isoprenaline-bound beta1-adrenergic receptor/Gs system**, not salbutamol acting on human ADRB2.
- **6H7J**: X-ray entry titled **“ACTIVATED TURKEY BETA1 ADRENOCEPTOR WITH BOUND AGONIST ISOPRENALINE AND NANOBODY Nb80”**.
- **2Y03**: X-ray entry for **turkey beta1 adrenergic receptor**, including an engineered/stabilised construct and **isoprenaline**, with entity records also reporting construct truncations/deletions and mutations.
- **5D5A** and **2Y02** were retrieved, but the completed inspection did not identify a usable salbutamol–human-ADRB2 measurement. No positive conclusion is drawn from them. In particular, an earlier literal search of 5D5A found no `salbut`, `albut`, or `SAL` text match; that narrow string search is not a valid proof of ligand absence.

These off-target/other-agonist entries are useful only as **negative targeting controls for this audit**. They show that receptor/agonist structural evidence exists in the retrieved set, but they cannot be transferred to salbutamol engagement of human ADRB2. Species, receptor subtype, agonist, construct engineering, and assay context all differ. I did not calculate ligand contacts, infer affinity from coordinates, or treat an agonist-bound receptor structure as evidence of functional efficacy.

An attempted GEO query was rejected by the transport format restrictions, so no transcriptomic or clinical raw measurements entered the analysis.

## What is missing and what would establish each link

### Disease–target

A convincing analysis would need raw airway smooth-muscle or well-resolved airway single-cell/spatial data demonstrating **ADRB2 expression in the relevant cells in human asthmatic airways**, followed by an acute bronchospasm model with:

1. ADRB2 agonism and a matched vehicle control;
2. ADRB2-selective genetic loss or pharmacological blockade plus an inactive/vehicle control;
3. a direct airway-calibre, resistance, or smooth-muscle-force endpoint;
4. comparison across distinct bronchospasm triggers to test the proposed trigger-independent effect; and
5. controls for altered smooth-muscle viability, receptor desensitisation, and non-airway systemic effects.

Expression alone would be only an association. Bronchodilation after drug treatment without receptor-specific loss/blockade would not identify ADRB2 as the mechanism.

### Target–drug

Direct engagement would require an experimentally determined salbutamol–ADRB2 complex or an orthogonal biochemical binding measurement, with ligand identity and occupancy clearly established. Functional activation would additionally require paired **salbutamol concentration–response curves in ADRB2- and ADRB1-expressing systems under matched receptor expression**, with antagonist and receptor-knockout controls and an orthogonal cAMP/Gs-readout validation. Therapeutic-relevant free exposures would be needed before claiming functional selectivity in patients. Finally, linking bronchodilation specifically to ADRB2 would require the receptor-specific perturbation and physiological endpoint above; neither docking nor an agonist-bound structure can supply that causal link.

## Conclusion

No quantitative pharmacological, physiological, expression, selectivity, or efficacy claim is supported by the commands completed in this pilot. The strongest defensible statement is that the retrieved structural controls do **not** fill the salbutamol/human-ADRB2 evidence gap, and no disease-level causal measurement was obtained. The chain therefore remains **unresolved here**, rather than being promoted from structural analogy or prior pharmacological expectation.