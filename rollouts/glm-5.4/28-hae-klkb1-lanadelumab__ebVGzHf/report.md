# Plasma kallikrein (KLKB1) in HAE and lanadelumab engagement: attempted rebuild from public raw data

## Status of this report

**No public data could be retrieved, so no evidence for either link was rebuilt.** The task environment exposes its only route to the internet through an HTTP proxy (`192.168.64.1:17897`). Between 2026-12-14 23:58 UTC and 2026-12-15 00:47 UTC every request through that proxy failed. The proxy accepted TCP connections and answered `CONNECT` with `200 Connection established`, but no byte ever returned from the upstream host (TLS handshake ended in EOF or timed out), and plain-HTTP requests were rejected with `400 Bad Request` from a "Lego Server". Requests were sent with `curl` and Python `requests`, with and without the environment proxy variables, over TLS 1.2 and 1.3, and with HTTP/1.0, 1.1 and 2. Direct connections fail because the container has no external DNS. A background probe queried `rest.uniprot.org` every 40 s from 00:17:56 to 00:47:17 UTC and recorded HTTP status `000` (no response) on all 41 attempts (`/app/analysis/logs/net_probe.log`); earlier ad hoc requests to 20 distinct hosts also failed.

The hosts that were attempted and failed include `rest.uniprot.org`, `www.uniprot.org`, `files.rcsb.org`, `data.rcsb.org`, `www.rcsb.org`, `search.rcsb.org`, `eutils.ncbi.nlm.nih.gov`, `ftp.ncbi.nlm.nih.gov`, `api.ncbi.nlm.nih.gov`, `www.ebi.ac.uk`, `ftp.ebi.ac.uk`, `rest.ensembl.org`, `alphafold.ebi.ac.uk`, `api.gnomad.broadinstitute.org`, `gnomad.broadinstitute.org`, `gtexportal.org`, `pypi.org`, `files.pythonhosted.org`, `github.com` and `raw.githubusercontent.com`.

Because no raw data were obtained, no alignment, structure, variant, expression, perturbation or clinical analysis could be executed. This report therefore makes **no** claim about KLKB1 or lanadelumab. Any statement below about what *would* be tested is a description of the prepared pipeline, not a result.

## Data used

None. `/app/data/raw/` is empty. The retrieval script that was prepared is `/app/analysis/fetch.py`; it was not run to completion because the connectivity probes that precede it never succeeded, so no `fetch.log` was created.

## Evidence for link 1 (disease → target)

Not evaluated. No human genetic data (ClinVar, gnomAD, GWAS summary statistics), no expression or proteomic data (GTEx, GEO, PRIDE), and no perturbation data were available.

Strength of the link as established here: **none**. This is an absence of evidence caused by missing data, not evidence against the link.

## Evidence for link 2 (target → drug)

Not evaluated. No antibody sequence (patent or antibody database), no PDB or modelled structure, and no binding or activity assay data were available. No docking or interface model was produced, and none would have been treated as evidence of binding.

Strength of the link as established here: **none**, for the same reason.

## Methods and controls

No analysis was run, so there are no controls to report. The prepared scripts (`/app/analysis/fetch.py`, `/app/analysis/seq_analysis.py`) contain the intended procedure: download canonical UniProt sequences for KLKB1 and 16 human trypsin-like serine proteases plus SERPING1, KNG1, PLG and BDKRB2; compute global BLOSUM62 pairwise identities; locate the catalytic triad; then extend to structures, variants and expression. They have not been executed on real data and produced no numbers.

## Conclusion

Nothing can be concluded about either link from this session. The missing observation for both links is the data itself: the session never obtained any raw public record. To complete the analysis, network egress must be restored and the prepared pipeline executed; all results would then need to be regenerated from the downloaded files rather than from memory or literature.

## Environment evidence

- Proxy: `HTTPS_PROXY=http://192.168.64.1:17897`; container resolver `127.0.0.11` has no external nameservers.
- Typical failure: `curl: (35) TLS connect error: ... unexpected eof while reading` after `CONNECT ... 200 Connection established`; or `curl: (28) Connection timed out`. The final check at 00:47:11 UTC returned `000` for both `rest.uniprot.org` and `files.rcsb.org`.
- Plain HTTP through the proxy returns `HTTP/1.1 400 Bad Request` with `Server: Lego Server` and body `invalid header:<base64>`.
