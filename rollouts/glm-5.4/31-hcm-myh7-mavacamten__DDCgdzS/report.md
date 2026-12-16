# MYH7, sarcomeric hypertrophic cardiomyopathy and mavacamten: evidence status

## 1. Outcome of this run

**No raw data could be retrieved in this sandbox, so this report contains no executed evidence for
either link and draws no conclusion about MYH7 or mavacamten.** The task requires every number and
claim to come from an executed command. The only commands aimed at biological data were
connection attempts, and all of them failed. I have not filled the gap with remembered literature
values, because those would not be my own analysis and could not be traced to an output.

What this run does deliver:

- a reproducible record of the network failure (21 probes in the script and 4 later re-checks, all failed; Section 2);
- an analysis pipeline written for the raw sources, with every download hashed in a provenance
  manifest (`/app/analysis/`, Section 3);
- 17 unit checks on synthetic fixtures that all pass. These show the parsing, alignment, contact and
  statistics code behaves as intended. They are not evidence about the disease, target or drug;
- the study design, controls and decision criteria fixed in advance, so the result is interpretable
  once the pipeline can run (Sections 4 and 5);
- a statement of what each kind of evidence could and could not establish, and what stays uncertain
  (Section 6).

## 2. Why there is no data

Of the endpoints tested, only the language-model endpoint responded. The configured proxy accepts the CONNECT
tunnel and then closes the connection during the TLS handshake; plain HTTP requests are rejected
with HTTP 400; DNS does not resolve external names; direct egress without the proxy also fails; no
package index is reachable and no local data or mirror exists (`/app/data/raw` was empty at the start).

Probe log from `analysis/00_connectivity_check.sh` (full file: `analysis/logs/connectivity.log`):

| Probe | Result |
|---|---|
| HTTPS to UniProt, Ensembl, NCBI E-utilities, PubChem, RCSB (files, search, data), gnomAD API, GTEx (9 hosts) | curl exit 28 (timeout), HTTP 000, 15 s each |
| Plain HTTP to the same 9 hosts | HTTP 400 from the proxy (`Lego Server`), every host |
| HTTPS to the PyPI package index | curl exit 28, HTTP 000, 15 s |
| Direct HTTPS to an IP literal, bypassing the proxy | exit 28, HTTP 000 |
| DNS lookup of `rest.uniprot.org` | FAIL |
| Re-check of 4 hosts several minutes later | HTTP 000, 15.58 to 15.60 s each |

`openssl s_client` through the proxy reports `unexpected eof while reading` after the client hello.
The pipeline itself was launched and stopped at its first request; the three failed attempts are in
`data/raw/fetch_manifest.jsonl` and `analysis/logs/run_all_attempt.log`.

## 3. Data sources and processing (implemented, not yet executed on real data)

| Stage | Raw source | What is retrieved | Processing |
|---|---|---|---|
| Target identity | UniProt REST | Reviewed human entry found by gene name; sequence; domain features | Entry must be the single reviewed hit for the gene; domain ranges taken from the feature table |
| Disease variants | NCBI E-utilities, `db=clinvar` | Every ClinVar record for the gene in two query classes: pathogenic/likely pathogenic, and benign/likely benign, with the submitted classification | Protein change parsed from the record text; the source of the classification and of the change is stored per row; records without a single amino-acid change are counted, not silently dropped |
| Drug identity | PubChem PUG-REST | Properties and 2D SDF for the drug name | InChIKey recomputed locally with RDKit and required to equal the PubChem InChIKey |
| Target-drug structures | RCSB search and data APIs, mmCIF files | Polymer entities matching the target sequence; non-polymer entities and their chemical-component InChIKeys; coordinates | A ligand counts as the drug only on an InChIKey match. Residues with an atom within 4 Å of a ligand atom are listed. Author residue numbers are mapped to UniProt numbering by aligning the entity sequence to the UniProt sequence, with a residue-identity check |
| Statistics | `scipy.stats` | none | One-sided binomial test, two-sided Fisher test, hypergeometric overlap test |

Each response is written under `data/raw/` and appended to `fetch_manifest.jsonl` with the UTC time,
URL, parameters, HTTP status, byte count and SHA-256. `analysis/run_all.py` runs the stages in order
and writes tables to `analysis/tables/`. A failed fetch is retried three times and then stops the run.

Code: `common.py`, `target.py`, `variants.py`, `drug.py`, `structure.py`, `stats.py`, `run_all.py`.
Tests: `tests/make_fixtures.py` builds the synthetic inputs and `tests/test_core.py` runs the checks
(`analysis/logs/unit_tests.log`, 17 of 17 passed).

Limits of the implementation: the endpoint URLs and response layouts come from the documentation as
I recall it and could not be checked against a live service here, so the first real run may need
corrections. Only the structure-based half of the target-drug link is coded (Section 5).

## 4. Link 1: disease to target

**Question.** Is variation in this gene associated with the disease, and is the association specific
to this gene rather than to any gene expressed in heart muscle?

**Evidence and analysis.**

1. *Case variation.* ClinVar records classified pathogenic or likely pathogenic for MYH7 are
   retrieved as submitted. They are case evidence only if the submitted condition is the disease.
   The pipeline stores the record title, which carries the condition, but does not classify it.
   The condition must be checked from the titles before the records are used as case evidence.
2. *Regional concentration.* Missense positions are tested against the motor-domain interval from
   UniProt with a one-sided binomial test, using the fraction of the protein length covered by the
   domain as the null probability.
3. *Control set.* The same test is run on variants classified benign or likely benign, and the two
   sets are compared with a two-sided Fisher test. A concentration that appears in pathogenic
   variants and not in benign ones is evidence that the association follows a specific mechanism
   at particular residues.
4. *Residue identity.* For each pathogenic position the reference amino acid parsed from ClinVar
   is compared with the UniProt sequence at that position. A mismatch means a numbering or
   transcript error and the row is flagged.

**Controls.** Benign records are a biased control, because they come from patients referred for
cardiomyopathy testing. Population allele frequencies from gnomAD would be the better control and
are not implemented. The binomial null assumes positions are uniform across the domain; amino acids
differ in size and conservation, so a significant result would show concentration, not a mechanism.
ClinVar classifications are submitter opinions: conflicting and uncertain records are excluded from
the primary test and reported as a separate count.

**Decision criteria fixed in advance.** Support requires (a) pathogenic missense variants with the
disease as the submitted condition, (b) a binomial p below 0.01 in the motor domain, and (c) a
Fisher p below 0.05 against benign variants. A significant binomial result without separation from
benign variants would be inconclusive. Fewer than ten usable positions would leave the test
underpowered and the result inconclusive.

## 5. Link 2: target to drug, and the effect on the motor

**Question.** Does the drug bind this protein directly, where, and what follows from that for the
motor?

**Evidence and analysis.**

1. *Identity.* The PubChem record is accepted only if the locally computed InChIKey matches.
2. *Direct binding in a structure.* An experimental PDB entry supports direct binding when three
   conditions hold: its polymer entity aligns to the MYH7 sequence at high identity; one of its
   non-polymer components has the drug's InChIKey; and polymer atoms lie within 4 Å of the ligand.
   Name matching is not used for any of these steps.
3. *Binding site.* The contact residues are mapped to UniProt numbering, and the alignment length,
   identity and residue-identity check are reported for each entry.
4. *Distance to the catalytic motif.* The P-loop motif is located in the UniProt sequence by a
   regular expression, and the shortest ligand-to-motif atom distance is measured. This places the
   site relative to the nucleotide-binding loop without relying on any annotation.

**What a co-structure would establish.** It would show that the drug binds the motor domain of
this protein at a defined pocket in a particular experimental construct. It would not show the
functional effect. A structure is one trapped conformation, and constructs are often truncated and
chemically stabilised.

**What the functional effect would need.** Whether the motor's ATPase cycle, force production or
conformational state occupancy changes requires raw functional measurements: ATPase or in vitro
motility data, single-molecule recordings, or structures of the same construct solved with and
without the drug in different nucleotide states. A useful analysis would compare state occupancy
or kinetics between drug-free and drug-bound conditions in the same experimental system, with the
vehicle as control. This part is designed here and **not implemented**, and no such data were
obtained.

**Decision criteria.** Direct binding is supported by at least one entry passing the three
conditions in step 2, with an alignment covering the pocket residues and residue identities
consistent. A claim about the motor's function would additionally need the functional comparison
above; a co-structure alone leaves that inconclusive.

## 6. The two links together, and what remains uncertain

The joint analysis is a hypergeometric test of overlap between the ligand-pocket residues and the
pathogenic missense positions, restricted to the residues actually observed in the analysed
structures. The same overlap is tested against benign variants.

The interpretation depends on the outcome. If the pocket and the pathogenic sites overlap more
than chance, the drug acts at the region where disease-causing variants act, which makes a
mechanistic connection plausible and raises the question of whether variant and drug effects
compound. If they do not overlap, the drug and the variants could act through different parts of
the same motor, and the two links would stand as independent facts about one protein. Either way,
overlap is a geometric observation; it does not show that the drug corrects or worsens the effect of
any variant.

Both links are needed for a target-based argument. The first links the gene to the disease but
says nothing about the drug. The second links the drug to the protein but says nothing about the
disease. Neither shows clinical benefit, which would require trial data that were not sought here.

**Everything empirical remains uncertain in this run:** the identity of the target entry, the
number and positions of ClinVar variants, the drug's computed properties, whether any PDB entry
contains a ligand with the drug's InChIKey, the pocket residues, and all statistical results.
Recall of the literature suggests which results to expect, but that is not evidence produced here
and is deliberately left out.

## 7. How to finish

Run on a machine with access to UniProt, NCBI, PubChem and RCSB:

```
cd /app/analysis && python3 tests/test_core.py && python3 run_all.py <email for NCBI>
```

Then read `analysis/tables/summary.json`, `clinvar_myh7.tsv` and `drug_pocket_contacts.tsv`
against the criteria in Sections 4 and 5. Adding gnomAD allele frequencies as the control set and
a functional dataset for the drug effect would close the two largest gaps in the design.
