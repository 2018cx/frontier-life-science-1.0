# Maintainer evidence pilot: tasks 30 and 31

These tasks start from the `pkd-pk-mitapivat` and `ohcm-myosin-mavacamten` rows in
the [v21 seed table](https://github.com/scalingx666-ai/disease-target-drug-db/blob/main/data/triples_v21.csv).
The seed table was used for curation, not as evidence. Task 30 specifies erythrocyte
PKLR; task 31 tests the MYH7-related component of sarcomeric HCM, not all etiologies
of HCM or clinical efficacy in all genotypes.

Run the reviewer-side pilot from the repository root:

```bash
python3 bench/pilot_pklr_myh7.py --cache /tmp/fls-pklr-myh7-pilot
```

It retrieves NCBI ClinVar records, RCSB PDB coordinate files and UniProt FASTA
records, and prints URLs and SHA-256 hashes. Keep the cache to reproduce the same
snapshot. Live ClinVar counts can change. This is a feasibility check, not a model
rollout or a prescribed solver method. Data and pilot code are not in the task
containers.

## 30: Red-cell pyruvate kinase deficiency / PKLR / mitapivat

- **Disease-target (evidence-strength reference: level 4 under the former v6 cap; v7 scores this raw).** The pilot retrieves 145 PKLR records via the two
  pathogenicity search filters. Of these, 52 meet the single-variant, single-gene,
  aggregate P/LP and matched-trait checks; 23 have multiple submitters with no
  conflict or expert-panel review. This route gives candidates for
  condition-specific segregation or functional corroboration, not case counts,
  penetrance, or per-trait classification from a multi-trait record.
- **Target-drug (evidence-strength reference: level 4 under the former v6 cap; v7 scores this raw).** [8XFD](https://www.rcsb.org/structure/8XFD) models
  mitapivat at a PKLR subunit interface, with 19 and 17 residues within 4 A in the
  two occupied sites. The nearest modeled FBP atom is 24.566 A from a drug atom.
  The deposited polymer sequence matches PKL (543 aa). Its 541-residue shared
  C-terminal sequence with erythrocyte PKR (574 aa) covers all the drug-contact
  residues found in the pilot. Coordinate-derived transfer is evidence for a
  conserved site, not a measurement on a mutant PKR protein or a test of activation.
  Direct enzyme or red-cell assays would strengthen the functional claim.

## 31: Hypertrophic cardiomyopathy / MYH7 / mavacamten

- **Disease-target (evidence-strength reference: level 4 under the former v6 cap; v7 scores this raw).** The same filters retrieve 468 MYH7 records, of
  which 232 have an aggregate P/LP classification and a matched HCM trait; 138
  have multiple submitters with no conflict or expert-panel review. Variant-level
  evidence supports follow-up of the MYH7-related subtype. It is not a prevalence
  estimate or evidence that all HCM is caused by MYH7.
- **Target-drug (evidence-strength reference: level 4 under the former v6 cap; v7 scores this raw).** The human MYH7 heavy-chain constructs in
  [9GZ1](https://www.rcsb.org/structure/9GZ1) and
  [9GZ2](https://www.rcsb.org/structure/9GZ2) contain modeled mavacamten in the
  interacting-heads motif and primed motor state, respectively. The pilot finds
  10, 11 and 10 heavy-chain contact residues for the three ligands, at a 4 A cutoff,
  and the nearest modeled ADP atoms are more than 24 A away in both entries.
  The two structures come from the same study. Contacts in distinct states
  support engagement and a site distinct from the nucleotide pocket; they do not
  establish state populations, motor kinetics, variant rescue, or clinical mediation.
