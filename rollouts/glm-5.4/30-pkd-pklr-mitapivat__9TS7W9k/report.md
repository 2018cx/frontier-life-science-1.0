# PKLR, pyruvate kinase deficiency and mitapivat: evidence report

## Status: analysis could not be carried out (no raw data obtained)

**No evidence for either link was evaluated in this run, and I make no claim about
either link.** The task requires rebuilding the evidence from raw data with my own
analysis, and every permitted source (UniProt, Ensembl, ClinVar/gnomAD, RCSB, PubChem,
GEO/HPA/GTEx) is only reachable over the network. Outbound network from the container
was down for the entire session, so no raw data was downloaded and no analysis result
exists. Below I document what was done (connectivity diagnosis), what is prepared, and
what the planned analysis would test. Nothing in the "planned analysis" section is a
result.

## What happened

The container has no direct route to the internet and DNS resolution fails outside
the configured proxy. All traffic must go through the proxy at 192.168.64.1:17897.
That proxy accepts the tunnel but passes no data:

- A raw `CONNECT host:443` returns `HTTP/1.1 200 Connection established` in ~2 ms,
  after which the TLS handshake hangs and the proxy closes the connection after
  ~15 s (`SSLEOFError` / `TimeoutError`). This held for rest.uniprot.org,
  eutils.ncbi.nlm.nih.gov, files.rcsb.org, api.pubchem…, pypi.org, files.pythonhosted.org,
  github.com, api.openai.com, www.ebi.ac.uk, ftp.ncbi.nlm.nih.gov, example.com and
  the literal IP 1.1.1.1, so it is an upstream outage at the proxy, not a blocked host.
- Plain HTTP through the proxy is rejected by the proxy itself (`400 invalid header`).
- A scan of the gateway found only two open ports: 17897 (the dead proxy) and 18856
  (the model API endpoint, which is not a general web route).
- No local data cache exists: `/app/data/raw` was empty, the pip cache is empty, and a
  filesystem search found no structure, sequence, variant or expression files.
- `pip download` also fails, so no additional tooling (e.g. a docking engine) could be installed.

Connectivity was probed every 20–60 s from 00:27 to 01:03 UTC on 2026-12-15
(131 probe lines, all `TimeoutError`); the log is `analysis/logs/net_probe.log`.
An async question about an alternate route was sent to the user during the run and no
answer had arrived when this report was written.

Because no number or claim below this point comes from executed analysis on real
data, I deliberately do not restate anything remembered about PKLR, pyruvate kinase
deficiency or mitapivat from literature or curated databases. Doing so would violate
the rule that every reported claim must be traceable to a command and its output.

## What is prepared (code, not yet run on data)

All code is in `/app/analysis/` and parses; it has not been executed against data
because the download step cannot complete. `README.md` gives the run order.

| Step | Script | Purpose |
|---|---|---|
| 1 | `fetch.py` | Download primary records only: UniProt/Ensembl sequences, ClinVar VCV XML, gnomAD constraint and per-variant allele counts, RCSB mmCIF for entries matching P30613, PubChem identity/SDF for mitapivat, GEO series search results, HPA/GTEx expression matrices. |
| 2 | `parse_clinvar.py` | Flatten each ClinVar record to variant id, protein change, molecular consequence, significance, review status, condition. |
| 3 | `vep_map.py` | Map gnomAD variant ids to PKLR protein changes via Ensembl VEP. |
| 4 | `structure.py` | Align each deposited chain to UniProt P30613, list non-polymer ligands, compute protein–ligand contacts (<4 Å), ligand solvent-accessibility burial, and per-residue distance to each ligand. |
| 5 | `integrate.py` | Site-level table of ClinVar missense variants against gnomAD allele frequency; Fisher test for depletion of pathogenic sites from gnomAD; export for structure-distance tests. |

## Planned analysis (design only; no results)

**Link 1, disease–target.** Count ClinVar variants in PKLR by significance and review
status and by reported condition; test whether the amino acid substitutions classified
as pathogenic are depleted from gnomAD relative to other missense sites (Fisher's exact
test, with the residue count of the protein as the background); compare PKLR's gnomAD
loss-of-function and missense constraint with PKM and other glycolytic genes and with
the genome-wide ranking; check erythroid specificity of PKLR expression against PKM in
single-cell and differentiation datasets. Missense positions would also be mapped onto
PKLR structures to see whether they cluster at the active site, the allosteric site or
subunit interfaces.

**Link 2, target–drug.** Establish mitapivat's identity from PubChem (InChIKey from the
SDF) and match it by InChIKey to the chemical component bound in a PDB entry whose
polymer sequence aligns to P30613. From the mmCIF coordinates I would then compute the
binding pocket myself (contacting residues, whether the pocket is formed by one or two
chains, fraction of ligand surface buried), rather than relying on any annotation.
Whether the compound activates or inhibits the enzyme cannot be settled by a structure
alone; that would require either a comparison of ligand-bound and unbound structures
(tetramer assembly, domain arrangement) or kinetic data, and would be reported as
inconclusive unless such data were obtained and analysed.

**Both links together.** Test whether disease-associated missense residues lie closer
to the drug pocket than other missense residues in the protein, which would indicate
that the drug acts on the same functional surface that the disease variants disrupt.

## Conclusion

The work is incomplete: the environment's network outage prevented any raw data from
being obtained, so neither link could be evaluated. The download and analysis code is
in place and can be run with `python3 analysis/fetch.py …` followed by the scripts in
`analysis/README.md` as soon as the proxy passes traffic or an alternate route is supplied.
