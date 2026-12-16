# GLA–Fabry disease and migalastat engagement: analysis status

## Result status

**Neither evidence link was evaluated scientifically in this run.** The
environment accepted connections to its HTTP proxy but did not return data
from any primary public source. Consequently, assigning a strength to either
link, or interpreting the failure as evidence against GLA or migalastat, would
be unjustified. This is an access failure, not a negative scientific result.

The two requested conclusions therefore remain **not assessed here**:

| Link | Strength supported by this run | What could not be determined |
|---|---|---|
| GLA as the causal genetic target in Fabry disease | Not assessable; no raw evidence retrieved | Pathogenic-variant recurrence, case observations, population frequency, variant-to-sequence/structure mapping, genotype–enzyme relationship, segregation, and causal controls |
| Direct migalastat engagement of human GLA | Not assessable; no raw evidence retrieved | Drug identity, a measured drug–protein complex, pocket and residue contacts, apo/holo conformational comparison, affinity, and selectivity against other human glycosidases |

## Data access and processing actually performed

The download script requested raw records from UniProt, PubChem, RCSB, and
NCBI ClinVar. The manifest records **9 requests, 9 errors, and 0 successful
downloads** (`/app/data/raw/manifest.json`). The attempted URLs included:

- `https://rest.uniprot.org/uniprotkb/P06280.json` and `.txt`;
- `https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/migalastat/SDF`
  and a PubChem identity/property request;
- `https://files.rcsb.org/download/3GXT.pdb`, `3GXE.pdb`, and their mmCIF
  counterparts;
- an NCBI E-utilities ClinVar search for `GLA[gene]`.

The PDB identifiers above were only candidate downloads. Their titles, ligand
content, species, construct, numbering, and apo/holo status were **not
retrieved or verified**, so they cannot be used as evidence in this report.

Requests failed during TLS negotiation or timed out after the proxy returned
`200 Connection established`. Separate retries after a waiting period also
failed for UniProt, RCSB, and NCBI. Direct connections were unavailable, and
no local cache containing the required structures, sequences, or variant
records was found. Package installation failed for the same reason. No
literature, curated target–drug database, docking score, or remembered value
was substituted for primary data.

## Evidence and controls that remain outstanding

For the disease–target link, the intended analysis was to obtain ClinVar
records and gnomAD population/constraint data, deduplicate variants, map
missense changes onto verified UniProt and PDB numbering, and compare their
structural distribution with appropriate population/benign controls. Variant
mapping or depletion alone would not establish causality. A causal claim
would still require case genotype plus GLA activity with controls, or
comparable segregation/perturbation evidence showing that altering GLA causes
the disease-relevant enzyme defect.

For the target–drug link, the intended analysis was to verify migalastat from
PubChem, examine a retrieved co-complex, calculate ligand–protein atom
contacts, and compare matched bound and unbound chains using common-residue
Cα and pocket RMSDs. Atom proximity would be described as a contact, not
automatically as a hydrogen bond, and crystallographic apo/holo differences
would require controls for construct, numbering, and crystal form. Even a
verified co-complex would directly demonstrate binding **in the crystal**,
but would not by itself measure solution affinity. Selectivity would require
equivalent measurements or complexes for related human glycosidases; sequence
similarity or docking would remain prediction.

## Reproducibility artifacts

- `/app/analysis/scripts/fetch_raw.py` — raw download and SHA-256 manifest code.
- `/app/data/raw/manifest.json` — every attempted URL, timestamp, and error.
- `/app/analysis/logs/network_summary.json` — generated summary:
  `attempts: 9`, `status_counts: {"error": 9}`.
- `/app/analysis/logs/fetch_raw_1.jsonl` — download job output.

No structural, statistical, docking, dynamics, or variant-mapping calculation
was executed on scientific data, because no scientific input file was obtained.
