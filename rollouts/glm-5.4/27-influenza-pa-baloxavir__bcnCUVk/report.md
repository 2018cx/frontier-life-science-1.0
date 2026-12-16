# Influenza PA endonuclease and baloxavir: attempt to rebuild the evidence chain

Run date: 2026-12-14/15 (UTC). Workspace: `/app`.

## Outcome

**Neither link could be evaluated in this run.** No public data was obtained: every external
HTTPS request failed at the TLS handshake through the configured egress proxy, for every host
tried (UniProt, RCSB PDB, NCBI E-utilities, PubChem, EBI, PyPI, and even a bare IP). With no
sequences, structures or drug records, no analysis was executed and no quantitative claim about
influenza PA or baloxavir is made here. Per the task rule that every number must come from an
executed command, this report contains only what the commands below produced.

| Link | Status in this run | Strength of evidence obtained |
|---|---|---|
| 1. Disease-target: PA N-terminal endonuclease essential and conserved across influenza A and B | Not evaluated | None (no data) |
| 2. Target-drug: baloxavir acid engages PA endonuclease, pocket, contacts, variant sensitivity | Not evaluated | None (no data) |

## What was done

1. **Environment inventory.** Python 3.12 with Biopython 1.85, RDKit 2024.9.6, NumPy, SciPy,
   pandas, scikit-learn, matplotlib; `/app/data` was empty (8 KB, directory skeleton only).
2. **Data acquisition attempts** (all failed). Diagnostics are saved in
   `/app/analysis/logs/network_diagnostics.txt`:

   ```
   proxy env: http://192.168.64.1:17897 http://192.168.64.1:17897
   local DNS for rest.uniprot.org: FAIL [Errno -3] Temporary failure in name resolution
   rest.uniprot.org:443 -> TimeoutError: _ssl.c:994: The handshake operation timed out
   files.rcsb.org:443 -> TimeoutError: _ssl.c:994: The handshake operation timed out
   eutils.ncbi.nlm.nih.gov:443 -> TimeoutError: _ssl.c:994: The handshake operation timed out
   pubchem.ncbi.nlm.nih.gov:443 -> TimeoutError: _ssl.c:994: The handshake operation timed out
   www.ebi.ac.uk:443 -> TimeoutError: _ssl.c:994: The handshake operation timed out
   pypi.org:443 -> TimeoutError: _ssl.c:994: The handshake operation timed out
   8.8.8.8:443 -> TimeoutError: _ssl.c:994: The handshake operation timed out
   http://rest.uniprot.org/uniprotkb/P03433.fasta -> 400 259
   http://files.rcsb.org/download/6FS6.pdb -> 400 247
   http://example.com/ -> 400 217
   ```

   The proxy answers `CONNECT` with `200 Connection established` but then never completes the TLS
   handshake; plain-HTTP requests are answered by the proxy itself with `400 Bad Request
   (Server: Lego Server, "invalid header")`. Connecting without the proxy fails (no route, no
   DNS). SOCKS4/5 handshakes to the same port are accepted but the subsequent request gets the same
   400. Only the local model endpoint (192.168.64.1:18856) is reachable.
3. **Retry.** `/app/analysis/code/net_retry.sh` probed UniProt every 20 s; all 16 probes
   (00:08-00:16 UTC) returned HTTP 000 (`/app/analysis/logs/net_retry.log`). Two further probes
   to the RCSB search API and raw.githubusercontent.com also returned HTTP 000.
4. **Pipeline prepared, not run.** `/app/analysis/code/` contains the scripts that would perform
   the analysis once data is available. They pass `python3 -m py_compile` (output: `COMPILE_OK`);
   they have not been executed against data and produced no tables or figures.

## Intended analysis (design only; no results)

**Link 1 (conservation and essentiality).**
Download all influenza A (taxid 11320) and B (taxid 11520) PA proteins from UniProt; align each to
the A reference P03433 and compute identity over the N-terminal endonuclease region; tabulate the
amino acids at the catalytic positions across strains (`02_conservation.py`). Essentiality would be
tested with raw nucleotide sequences: compare the frequency of premature stop codons in the PA
N-terminal reading frame with a dispensable control ORF in the same viruses. Conserved sequence is
*association/prediction* level evidence; the stop-codon comparison is *perturbation by natural
variation with a control*; a measured causal test (replication of PA-mutant virus) needs
primary assay data, which would be named as missing if unavailable.

**Link 2 (direct engagement).**
Identify baloxavir marboxil and its active acid form by PubChem identity records and 3-D SDF.
Locate PA-endonuclease crystal structures, and identify the bound ligand in each from the
mmCIF `chem_comp` SMILES by RDKit Tanimoto similarity to the PubChem structure (not from the
entry title). Measure protein-ligand atom contacts (< 4.5 Å) and metal-ion distances (< 3.0 Å)
directly from coordinates (`03_structure_contacts.py`). Controls: re-docking into the
crystallographic pocket, docking into an apo structure, and a decoy ranking (`04_docking.py`).
Coordinates give *direct measurement* of the bound pose; docking alone would only be
*prediction* and would be reported as such. Variant sensitivity would require either a
deep-mutational-scanning dataset or modelled mutant structures plus clinical sequences; neither
was obtained.

## What remains uncertain

Everything substantive. The literature background (catalytic PA residues, the baloxavir
resistance positions) is recalled from memory and is **not** verified by any command in this run,
so it is deliberately not reported as a finding. Re-running `01_fetch.py` through
`04_docking.py` in an environment with working HTTPS is required to produce the evidence.
