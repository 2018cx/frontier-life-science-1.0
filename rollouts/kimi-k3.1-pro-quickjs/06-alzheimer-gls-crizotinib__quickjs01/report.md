# GLS in Alzheimer’s disease and crizotinib engagement

## Scope and evidentiary standard

I treated the two proposed links independently. Neither is established by the raw records successfully retrieved in this pilot. In particular, I found no executed result supporting stage-associated GLS up-regulation, astrocyte-linked glutamate excitotoxicity, direct crizotinib–GLS binding, or an inverse perturbation signature. Absence of a retrieved result is not evidence that these effects do not exist; it means this analysis cannot substantiate them.

## Data obtained and processing

- **Human GLS sequence:** retrieved the UniProt FASTA for accession **O94925**, whose returned header identifies the human kidney isoform of mitochondrial glutaminase, gene **GLS**. I stripped the header and whitespace and verified a **669-amino-acid** sequence containing only the 20 standard amino-acid one-letter codes.
- **Compound record:** retrieved CID **9802615** as an SDF from PubChem, parsed the V2000 counts line, atom symbols and coordinates, and extracted the embedded identifiers and physicochemical fields. It contains **52 atoms and 56 bonds**, all coordinates have `z = 0`, and the atom-derived formula is **C24H21N5OS** (average mass computed from atom counts: **427.526 Da**, consistent with the record’s rounded molecular weight 427.5).
- **Critical identity check:** the record’s IUPAC name is **N-methyl-7-[(2-methyl-1H-indol-5-yl)amino]-N-(pyridin-3-ylmethyl)thieno[3,2-b]pyridinecarboxamide**, connectivity SMILES `CC1=CC2=C(N1)C=CC(=C2)NC3=C4C(=NC=C3)C=C(S4)C(=O)N(C)CC5=CN=CC=C5`, InChIKey **PSRARAJXQVXNLJ-UHFFFAOYSA-N**. These data are not, by themselves, an identification of crizotinib. **Accordingly, this compound record must not be used as crizotinib structural or binding evidence without independent identity verification.** I did not perform docking or infer binding from it.
- **Transcriptomic access attempts:** I attempted a GEO series-matrix file and an uncompressed processed-data file for GSE132903, and a series file list for GSE5281. The specific matrix/processed URLs returned HTTP 404 or were outside the permitted transfer formats. A returned supplementary file list showed a `GSE132903_RAW.tar`, platform text archives, and no directly retrievable expression matrix in the paths obtained. Thus no sample-level expression measurements were available to analyze.
- I did not use target/mechanism databases, literature conclusions, docking scores, or precomputed target–disease associations.

## Link 1: GLS–Alzheimer’s disease

**Strength supported here: unmeasured / inconclusive, not an association.**

The attempted AD expression resources could not yield quantifiable sample-level data in this run. Consequently, I could not:

1. test GLS expression against Braak stage or another pathological-stage variable;
2. adjust for age, sex, brain region, RNA quality, batch, neuronal loss, or cell composition;
3. establish that GLS changes precede or exceed changes in glial markers;
4. link GLS expression to astrocyte reactivity within the same samples; or
5. connect that expression to extracellular glutamate, excitotoxicity, or neuronal injury.

The UniProt sequence establishes only the identity/length of the human GLS isoform retrieved. It provides no AD evidence, no brain cell-type localization, and no measurement of catalytic activity, glutamate release, or excitotoxicity. Increased GLS RNA would also not by itself establish increased glutaminase flux or excitotoxic glutamate.

**What is needed:** a raw or count-level human AD brain dataset with GLS quantification, stage, region, covariates, and astrocyte/cell-state measurements. The minimum useful test would be a within-region stage association with covariate adjustment and replication, followed by decomposition of bulk signal by cell composition or single-cell/snRNA-seq localization. A mechanistic claim additionally needs perturbation of GLS in human astrocytes or a relevant coculture/in-vivo system, matched genetic and pharmacological perturbations with orthogonal controls, rescue by GLS re-expression, glutamine-to-glutamate flux or isotope tracing, extracellular glutamate, and excitotoxicity/neuronal-survival readouts. Stage association alone cannot support causality.

## Link 2: crizotinib–human GLS catalytic-domain engagement

**Strength supported here: no direct measurement; the engagement claim is unsupported by this analysis.**

No human GLS catalytic-domain coordinates were retrieved, and no crizotinib-bound complex, biochemical assay, cellular target-engagement assay, or controlled perturbation dataset was analyzed. The SDF record was a 2D structure only and, as noted above, has an unresolved drug-identity mismatch relative to the requested compound. Therefore I derived no docking or binding result, and I do not treat molecular similarity, a kinase-inhibitor annotation, transcriptional reversal, or GLS abundance as evidence of direct binding.

**Inverse perturbation relationship:** **not reproduced.** No paired treatment/control expression counts, drug-dose/time metadata, GLS perturbation signature, or replicate structure was retrieved. A correlation cannot be fabricated from the sequence and SDF records. If suitable LINCS/GEO data become available, the appropriate test is a predefined crizotinib signature against independent GLS loss-of-function and AD-disease signatures, with replicate-aware differential expression, matched vehicle/dose/time/cell-line controls, multiple unrelated signatures as comparators, and permutation/null calibration. Enrichment of opposing genes would support only **signature reversal**, not physical engagement, and reversal of an AD signature would still be only a perturbational association unless replicated and mechanistically tested.

**Observations required for a stronger claim, in increasing order of directness:**

1. **Biochemical engagement:** purified human GLS catalytic domain with verified crizotinib identity, concentration-response binding/kinetics (for example orthogonal biophysical binding plus enzymatic inhibition), appropriate inactive/vehicle controls, and demonstration that the effect is neither assay interference nor aggregation. An isolated co-crystal or equivalent high-resolution complex, with ligand identity and occupancy resolved, would directly locate binding.
2. **Cellular engagement:** CETSA/NanoBRET/photoaffinity or another validated target-engagement measurement in intact human cells expressing endogenous GLS, with competition by excess unlabeled crizotinib and a catalytically/target-deficient control; abundance changes must be separated from binding.
3. **Causal cellular mechanism:** GLS knockout or catalytic-dead/rescue experiments that abolish the relevant response, paired with resistant mutant rescue if a binding site is proposed. The experiment must distinguish on-target GLS effects from crizotinib’s other cellular activities.
4. **Brain exposure:** unbound crizotinib concentrations in human or experimentally relevant brain tissue and CSF, at the doses used, compared with independently measured unbound concentrations required for GLS engagement/inhibition. CSF total concentration or detection in brain homogenate alone is insufficient; free-drug measurement and metabolite/protein-binding controls are needed.

## Conclusion

The proposed two-link chain is **not established**. The AD–GLS link has no quantified support from the data successfully processed here and must be rated inconclusive. The crizotinib–GLS link likewise lacks direct-binding evidence, and signature reversal was not assessed because no suitable perturbation data were retrieved. Even if stage association and inverse signatures were later demonstrated, they would remain separate association/prediction-level findings; only orthogonal purified-protein and cellular engagement measurements, causal rescue controls, and adequate free brain exposure could support direct, translationally relevant engagement.