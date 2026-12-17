# Influenza PA endonuclease and baloxavir acid

## Evidence and data

I analyzed deposited protein sequences and crystallographic coordinates, rather than using database target summaries or a published mechanism as the result. The raw sequence query was NCBI Protein: `Influenza A virus[Organism] AND polymerase acidic protein[Title]` and the corresponding influenza B query. I excluded PDB-derived records, noncanonical/ambiguous sequences, and sequences not matching the full-length modal size (716 aa for A; 726 aa for B), then collapsed exact duplicate sequences. This left 1,243 A records / 785 distinct sequences and 51 B records / 27 distinct sequences. Each unique sequence was globally aligned to an A or B reference with BLOSUM62 (gap open −10; extension −0.5) to count residues at aligned pocket positions. The B pocket numbering is +1 at four catalytic positions relative to A. The downloaded sets are [A FASTA](/app/data/raw/influenza_A_pa.fasta), [B FASTA](/app/data/raw/influenza_B_pa.fasta), and their [A query record](/app/data/raw/influenza_A_pa_esearch.json) and [B query record](/app/data/raw/influenza_B_pa_esearch.json).

The drug-engagement analysis used the coordinate files for [6FS6](https://files.rcsb.org/download/6FS6.cif), [6FS7](https://files.rcsb.org/download/6FS7.cif), [6FS8](https://files.rcsb.org/download/6FS8.cif), and [6FS9](https://files.rcsb.org/download/6FS9.cif). I parsed non-hydrogen atom coordinates, measured the minimum ligand-to-residue distances, and compared each wild-type structure with its I38T structure after Kabsch superposition of common Cα atoms 10–160. To identify the crystallographic ligand independently, I compared the RCSB component [E4Z](https://files.rcsb.org/ligands/download/E4Z.cif) with [PubChem baloxavir acid (CID 124081876)](https://pubchem.ncbi.nlm.nih.gov/compound/124081876). Both report formula C24H19F2N3O4S and InChIKey `FIDLLEYNNRGVFR-CTNGQTDRSA-N`.

The sequence files and structures are in `/app/data/`. Processing scripts are in `/app/analysis/`; the per-position counts, contact distances, metal geometry, structure metadata, and variant comparison are in `/app/analysis/tables/`. The [data manifest](/app/analysis/tables/data_manifest.json) records file sizes and SHA-256 hashes. For example, see [the sequence analysis](/app/analysis/analyze_pa_sequence_conservation.py), [sequence frequency table](/app/analysis/tables/pa_natural_residue_frequencies.csv), [ligand contact table](/app/analysis/tables/structure_ligand_contacts.csv), [metal contacts](/app/analysis/tables/ligand_metal_contacts.csv), and [I38T structural comparison](/app/analysis/tables/variant_structure_comparison.csv).

## Disease to target: conservation is supported; essentiality is not directly tested here

The sampled full-length sequences show a highly conserved endonuclease pocket in both virus types. In influenza A, I38 occurred in 782/785 unique sequences, H41 in 785/785, E80 in 784/785, D108 in 784/785, E119 in 783/785, and K134 in 784/785. In influenza B, I38, H41, D109, E120, and K135 occurred in all 27 unique sequences; E81 occurred in 26/27. These are sequence observations, not estimates of population prevalence: the record set is not strain-balanced, and the B sample is small.

The structures independently place these conserved residues around a two-metal active site in both A and B. The corresponding B positions are H41, E81, D109, E120, and K135. This agreement between sequence constraint and A/B structures supports a conserved PA endonuclease target across the sampled strains.

It does not, by itself, demonstrate that this domain is essential for infection. Conservation is compatible with functional constraint, but does not distinguish essential catalytic activity from other evolutionary constraints. I did not analyze a controlled PA deletion, catalytic-site mutant, minigenome, virus-rescue, or replication dataset. Therefore the strength for **conservation** is strong within these sequence samples, while the strength for **essentiality** is prediction/inference only—not a perturbation result or causal demonstration. A matched reverse-genetics or minigenome experiment in A and B, with wild type, catalytic mutants, revertant/rescue, and PA expression/folding controls, is the missing observation needed to establish essentiality directly.

## Target to drug: direct structural engagement by baloxavir acid

All four X-ray structures contain the E4Z ligand, chemically matching baloxavir acid, in the isolated PA endonuclease domain. The resolutions reported in the coordinate-entry metadata are 2.291 Å (A wild type, 6FS6), 1.96 Å (A I38T, 6FS7), 1.8 Å (B wild type, 6FS8), and 2.28 Å (B I38T, 6FS9). The ligand is modeled at occupancy 1.0 in the deposited structures; this is crystallographic model occupancy, not a solution affinity measurement. These co-complex coordinates are **direct structural evidence of engagement**, with convergence across two virus types and the I38T variant structures. They are not a docking prediction.

The binding mode is centered on the two Mn ions. In chain A of the A wild-type structure, ligand O1 and O2 are 2.25 and 2.38 Å from one Mn, while O2 and O3 are 2.26 and 2.17 Å from the second. Across chain A of all four structures, the corresponding ligand-oxygen/Mn distances span approximately 2.08–2.46 Å. The ligand therefore occupies and chelates the metal-dependent catalytic pocket. The protein side of that site is also directly visible: for example, A H41, E80, D108, and E119 lie 2.32, 2.38, 2.04, and 2.31 Å from a coordinating Mn in 6FS6. The B structure shows the homologous H41/E81/D109/E120 arrangement.

Nearest ligand-to-protein heavy-atom distances in one wild-type chain per subtype show the local contacts (Å):

| Influenza A, 6FS6 | Distance | Influenza B, 6FS8 | Distance |
|---|---:|---|---:|
| E80 | 2.55 | E81 | 2.96 |
| K134 | 2.77 | K135 | 3.02 |
| E119 | 2.93 | E120 | 2.92 |
| D108 | 3.13 | D109 | 3.08 |
| I38 | 3.60 | I38 | 3.73 |
| Y24 | 3.39 | F24 | 3.12 |
| I120 | 3.09 | V121 | 2.97 |

These are minimum heavy-atom distances, not automatically hydrogen bonds; the scripts do not assign protonation, bond directionality, or interaction energy. They show that the acidic metal-chelating end of the molecule sits at the catalytic center and the rest of the scaffold extends into the nearby pocket, including the region around residue 38.

## Variant sensitivity and limits

The I38T structures retain a modeled baloxavir-acid pose. The coordinates establish the substitution, but do not establish whether it arose under drug selection. After fitting common Cα atoms 10–160, the ligand heavy-atom RMSD is 0.16 Å for A wild type versus I38T and 0.37 Å for B wild type versus I38T. The nearest ligand-to-residue-38 distance changes from 3.60 to 3.70 Å in A and 3.73 to 3.86 Å in B. The two structures therefore show no large displacement of the crystallographic ligand pose, despite the side-chain change. This does **not** establish unchanged potency: modeled occupancy in a ligand-bound crystal cannot quantify solution affinity or inhibition, and each comparison is a single chain pair from different crystal datasets. These four structures are all ligand-bound; they provide no apo, inactive-ligand, or unsoaked negative-control structure.

Natural sequence variation is also present at some nearby pocket positions. In A, residue 20 is A in 632/785 sequences and T in 150/785; residue 37 is A in 735/785 and S in 49/785; residue 120 is I in 778/785 and V in 7/785. In B, M34V occurs in 2/27 and E81D in 1/27. I38T was not present among the selected full-length sequence sets. I did not build or experimentally test the natural substitutions, so their effect on the structure or drug response remains unknown.

Overall, the target–drug link is **directly measured at the structural level** and supported by independent A/B co-complex structures. The disease–target link is **strong for conservation but only predictive for essentiality** in this analysis. The missing pharmacology is a purified-enzyme concentration-response/affinity measurement and a controlled viral or minigenome assay for wild type and variants. The current structures establish that baloxavir acid can bind the isolated domain, but do not supply Kd/Ki/IC50 values, prove intracellular target engagement, or quantify how I38T or naturally occurring pocket variants change inhibition; they also omit the intact polymerase complex context.
