# Gastric H+/K+-ATPase (ATP4A/ATP4B) in peptic ulcer disease / GERD, and omeprazole engagement

**Status of this report: no evidence could be collected. Neither link could be evaluated.**

## What happened

Every outbound connection from the analysis sandbox failed for the whole session
(2026-12-14 22:44 UTC to 2026-12-15 00:19 UTC, the last time I checked). The sandbox reaches
the internet only through an egress proxy at `192.168.64.1:17897`. The proxy accepts the
`CONNECT` request immediately, but closes the tunnel about 15 s later, before any TLS
handshake completes, for every host that was tried:

| Host | Purpose | Result |
|---|---|---|
| rest.uniprot.org, www.uniprot.org, ftp.uniprot.org | sequences | tunnel closed |
| files.rcsb.org, search.rcsb.org, data.rcsb.org | PDB structures | tunnel closed |
| pubchem.ncbi.nlm.nih.gov | compound identity records, SDF | tunnel closed |
| storage.googleapis.com (GTEx v8 bucket) | GTEx median TPM | tunnel closed |
| eutils.ncbi.nlm.nih.gov, ftp.ncbi.nlm.nih.gov | GEO, ClinVar | tunnel closed |
| www.ebi.ac.uk, alphafold.ebi.ac.uk | EBI / AlphaFold DB | tunnel closed |
| gnomad.broadinstitute.org | gnomAD API | tunnel closed |
| pypi.org, files.pythonhosted.org, deb.debian.org | packages (e.g. AutoDock Vina) | tunnel closed |
| 33 other hosts (GitHub, Zenodo, Figshare, HuggingFace, Wikipedia, ...) | connectivity test | tunnel closed |

The background probe `/app/analysis/net_probe.sh` logged **385 consecutive failed requests**
(HTTP status `000`, zero bytes) to the six primary hosts between 22:53:19 and 00:18:42 UTC
(`/app/analysis/net_probe.log`; `awk '{print $2}' net_probe.log | sort | uniq -c` gives
`385 000/0`). A direct connection without the proxy also fails (no route; DNS cannot resolve
any name), so there is no alternative path from this sandbox. No user-supplied mirror or
local copy of the data exists (`/app/data/raw` is empty).

Because no raw data could be downloaded, **I produced no measurement of my own for either
link**. I did not fill the gap with remembered sequences, remembered compound structures or
literature statements. One attempt to type a structure from memory gave a wrong molecule
(RDKit computed C19H21N3O3S for what was meant to be omeprazole, which does not contain the
expected benzimidazole ring), which illustrates why that route is not acceptable; that
output was deleted and is not used here.

## The analysis that is prepared but was not run

The code is in `/app/analysis/` and is written to run end-to-end once the archives are
reachable. None of the scripts below has produced output, so nothing in this section is a
result; it is a description of the planned test and of what each output would mean.

| Step | Script | Raw input | Planned measurement |
|---|---|---|---|
| 1. Acquisition | `01_fetch.sh` | GTEx v8 gene median TPM (54 tissues), UniProt canonical FASTA for ATP4A, ATP4B, ATP12A, ATP2A1-3, ATP1A1-4, ATP6V1B2, ATP6V0A4, HRH1/2, CHRM1/3, CCKBR, GAST, SST, KCNQ1, SLC26A9, CFTR, CA2; ATP4A orthologs from chimp, pig, rabbit, rat, mouse, chicken; the RCSB search hits for every PDB entry containing P20648 or P51164; PubChem name→CID for omeprazole, esomeprazole, lansoprazole, pantoprazole, rabeprazole, vonoprazan, SCH28080, famotidine; AlphaFold DB model of P20648 | files with logged HTTP status and byte size |
| 2. Dependent acquisition | `02_fetch_dependent.py` | mmCIF + entry metadata for each PDB hit; PubChem 3-D SDF and computed properties; AlphaFold PDB; GEO DataSets search JSON for `omeprazole`, `stomach single cell`, `parietal cell`, `ATP4A`, `ATP4B`, `acid secretion`; gnomAD v4 constraint (pLI, LOEAF) and ClinVar record counts | verbatim archive records |
| 3. Disease-target: expression | `03_gtex_expression.py` | GTEx median TPM | stomach TPM of ATP4A and ATP4B, their rank among the 54 tissues, stomach/max-other-tissue ratio, the rank of each gene among all genes in stomach, and how many genes are at least as stomach-specific. Comparators: ATP12A (the non-gastric H/K-ATPase), SERCA1-3, Na/K-ATPase, the V-ATPase subunits, and the receptors for the three secretagogues (HRH2, CHRM3, CCKBR) |
| 4. Disease-target: sequence | `04_sequence.py` | UniProt FASTA | global alignment identity of ATP4A to ATP2A1/2/3, ATP12A and ATP1A1; position of the P-type catalytic motifs (DKTGT phosphorylation site, TGES actuator, KGAPE, DPPR) in each paralog; cysteine count and cross-species conservation of each ATP4A cysteine; N-glycosylation sequons of ATP4B |
| 5. Target-drug: structure | `05_structure.py` | PDB mmCIF + RCSB metadata | for every PDB entry with the pump: method and resolution; chains assigned to alpha/beta by sequence identity to the human proteins; every non-polymer ligand and the protein residues within 4 Å; for every cysteine of the alpha and beta chain its burial (heavy atoms within 8 Å), its distance to each ligand and its distance to the catalytic Asp, with human numbering from the alignment |
| 6. Target-drug: chemistry | `06_chemistry.py` | PubChem 3-D SDF + property records | formula, MW, XLogP3, TPSA, HBD/HBA, rotatable bonds, formal charge, InChIKey (RDKit recomputation compared with the PubChem value), stereocentres (omeprazole vs esomeprazole), presence of the sulfoxide / benzimidazole / pyridine substructures, Morgan Tanimoto similarity among the PPIs |
| 7. Target-drug: docking (prediction only) | `07_dock.py` | PDB alpha chain + PubChem omeprazole | AutoDock Vina score of omeprazole in a 24 Å box centred on a co-crystallised ligand. Requires the `vina` wheel from PyPI |

## Evidence for and against each link

### Link 1. Disease → target ("H+/K+-ATPase is the terminal step of acid secretion")

**Strength that this session reached: none.** No data were obtained, so I have no basis to
rate this link.

What the planned data can and cannot establish, stated in advance so the claim is not
inflated after the fact:

* GTEx stomach-specific expression of ATP4A/ATP4B (step 3) would be an **association**: the
  pump is present where acid is made. It cannot show that acid secretion depends on it.
* Stomach expression of HRH2, CHRM3 and CCKBR alongside ATP4A/ATP4B would show that the
  histamine, acetylcholine and gastrin receptors are made in the same tissue; it would be
  consistent with convergence on a common final step but would not prove it. A stomach
  single-cell dataset showing all four genes in parietal cells would sharpen this to the
  cell type; that dataset was to be located through GEO (step 2) and has not been obtained.
* Low ATP12A and SERCA expression in stomach would rule out an alternative pump of the same
  family as a comparable acid pathway (sequence step 4 defines which paralogs are comparable).
  V-type ATPases would need separate treatment.
* The catalytic-motif analysis (step 4) would show ATP4A is a P-type ATPase with an
  aspartyl-phosphate site; this is structural annotation, not a disease link.
* gnomAD/ClinVar constraint (step 2) would test whether humans tolerate loss of ATP4A/ATP4B
  function. Few predicted loss-of-function variants in a well-covered gene would be
  **genetic association evidence** that the gene is required; it would still not tie the
  requirement to acid or to ulcer/GERD.

**Missing observation for a causal rating:** a perturbation of ATP4A/ATP4B with a readout of
acid secretion under each stimulus separately. The design would be parietal cells or gastric
organoids with CRISPR knockout or a validated inhibitory antibody against ATP4B, acid
secretion measured with a pH-sensitive dye or [14C]-aminopyrine uptake, stimulated
independently with histamine, carbachol and gastrin, with wild-type cells and a
stimulus-free control in the same experiment. A result in which every stimulus loses its
effect when the pump is removed would be **perturbation with controls**; without it the
claim stays at association. No public dataset of this design was available to me in this
session, and I could not search for one.

### Link 2. Target → drug ("omeprazole directly inhibits the pump under physiological
conditions")

**Strength that this session reached: none.**

What each planned step would have been worth:

* PubChem identity + RDKit descriptors (step 6): **direct measurement of the compound's
  structure only.** It would show omeprazole is an uncharged sulfoxide with a benzimidazole
  and a pyridine, and that esomeprazole is one stereoisomer of it. It says nothing about
  the protein.
* PDB cysteine and ligand-pocket mapping (step 5): **independent structural data** on the
  protein. It would list which cysteines of the alpha chain sit in the luminal vestibule
  and how buried each one is. It would not show that omeprazole binds there, because no
  omeprazole complex was expected among the entries (the RCSB search was to confirm this
  either way).
* Docking (step 7): **prediction.** A favourable Vina score would not be evidence of
  binding; the task explicitly forbids promoting docking to binding. It was included only
  to see whether the parent sulfoxide can physically reach the vestibule region.

**Missing observations for a direct rating:** (a) an acid-activation measurement, i.e. the
rate constant for conversion of omeprazole to its sulfenamide at pH 1–3 versus pH 7, since
the parent compound is not the species that reacts; (b) a direct engagement measurement,
e.g. time- and pH-dependent inhibition of H+/K+-ATPase activity in isolated gastric
membrane vesicles (ATPase assay or 86Rb+ uptake) with omeprazole, a non-acid-activated
control compound and a Cys-mutated pump; (c) in intact parietal cells, acid secretion
inhibited by omeprazole with an IC50 that shifts when the drug is applied at neutral pH
versus after acidification, plus rescue by a reducing agent such as mercaptoethanol, which
would distinguish a covalent from a reversible mode. None of these exists as public raw data
that I could reach; the GEO search for omeprazole perturbation datasets (step 2) was never
executed.

## Conclusion

I cannot report any evidence, for or against, on either link. Everything that would have
been measured is listed above as a planned test with an explicit ceiling on its strength.
The disease-target link would at best have reached association (expression, genetics)
without the perturbation experiment; the target-drug link would at best have reached
prediction (docking) plus structural context, without an acid-activation assay or a direct
engagement measurement. No number in this report derives from biological data.

## What remains uncertain

Everything about the two links. In addition, the following are unverified because the
archives were unreachable: the exact GTEx tissue ranking, the set of PDB entries for the
pump and which ligands they contain, whether any GEO dataset of omeprazole-treated acid-
secreting cells exists, and whether gnomAD/ClinVar carry loss-of-function or pathogenic
variants in ATP4A/ATP4B.

## Files

* `/app/analysis/net_probe.sh`, `/app/analysis/net_probe.log` - reachability probe, 385
  failed requests (all `000/0`) over about 85 minutes.
* `/app/analysis/01_fetch.sh`, `02_fetch_dependent.py` - acquisition (never ran
  successfully; `/app/data/raw` is empty).
* `/app/analysis/03_gtex_expression.py`, `04_sequence.py`, `05_structure.py`,
  `06_chemistry.py`, `07_dock.py` - analysis, written and syntax-checked, never executed on
  data. `07_dock.py` additionally requires `pip install vina`.
