# CTSS in osteoarthritis and riluzole engagement — evidence assessment

(Draft in progress; Link 1 numbers pending pipeline completion.)

## Scope and evidence rules

Two mechanistic links were evaluated independently from raw public data:

1. **Disease–target:** is CTSS (cathepsin S; UniProt P25774) enriched in chondrocytes /
   catabolic cell populations of osteoarthritic (OA) cartilage, and is its expression
   associated with extracellular-matrix (ECM) degradation?
2. **Target–drug:** does riluzole (PDB chemical component `657`) directly engage the human
   CTSS catalytic pocket — measured binding/inhibition, or only a predicted pose?

No curated target/drug databases (Open Targets, ChEMBL, DrugBank, BindingDB, DGIdb,
STRING/KEGG/Reactome, Wikipedia) and no literature conclusions were used. Every number below
is produced by commands executed in this analysis; intermediates live under
`/app/analysis/`.

Strength labels used: **association** (co-variation in raw data), **prediction** (computed
model without measurement), **perturbation with controls**, **direct measurement**,
**independent convergence** (same direction from independent datasets/methods).

## Link 2 — does riluzole directly engage the CTSS catalytic pocket?

### Data and structural pipeline

- Target: human cathepsin S, UniProt **P25774**, catalytic nucleophile **Cys25** (papain
  numbering; the catalytic dyad is Cys25/His164).
- Ligand identity was taken from the PDB Chemical Component Dictionary entry **657**
  (riluzole), not from a drug database. The prepared 3-D ligand
  (`/app/analysis/link2_struct/ligands_3d/657.sdf`) was re-verified with RDKit:
  SMILES `Nc1nc2ccc(OC(F)(F)F)cc2s1`, formula **C8H5F3N2OS**, InChIKey
  **FTALBRSUTCGOEG-UHFFFAOYSA-N**, 15 heavy atoms.
- 62 human CTSS entries were enumerated from the RCSB PDB and triaged
  (`link2_struct/ctss_pdb_ids.txt`, `pdb_triage.json`). Three high-resolution receptors were
  prepared (chain A, protonation/tautomer cleanup, PDBQT with meeko/AutoDock Vina toolchain):
  - **2F1G** (1.90 Å) with noncovalent inhibitor GNF;
  - **6YYP** with inhibitor Q1H — note the catalytic cysteine is oxidized here (**CSO27**,
    mature-chain numbering, +2 vs papain numbering; catalytic HIS166), verified geometrically
    as the sulfur closest to the bound ligand;
  - **3OVX** (1.49 Å) with covalent aldehyde inhibitor O64.
- Docking: AutoDock Vina, exhaustiveness 32, 10 modes, grid centered on each co-crystallized
  ligand; riluzole was run with 4 random seeds per receptor and a second conformer (the
  experimental riluzole pose extracted from PDB 7BNJ) as a conformer control.

### Controls

1. **Self-docking (protocol validation).** Each native ligand was re-docked into its own
   receptor and heavy-atom RMSD to the crystal pose computed with RDKit `GetBestRMS`:
   | ligand (receptor) | pose-1 RMSD | best RMSD (rank) | poses < 2 Å |
   |---|---|---|---|
   | Q1H (6YYP) | 0.48 Å | 0.48 Å (1) | 20/20 |
   | O64 (3OVX) | 2.00 Å | 0.46 Å (2) | 20/20 |
   | GNF (2F1G) | 3.67 Å | 1.56 Å (10) | 1/20 |
   The protocol recovers rigid fused-ring poses well (Q1H, O64) but ranks the flexible GNF
   poorly — a documented Vina ranking failure that bounds how much weight score ranking
   deserves. Riluzole is a rigid fused bicyclic, closer to the Q1H/O64 regime.
2. **Positive controls** (known CTSS ligands from the same structures): GNF, Q1H, O64.
3. **Comparator small molecules** with no CTSS structural evidence, chosen for chemical
   diversity: aspirin (AIN), ibuprofen (IBP), naproxen (NPX), caffeine (CFF). These are
   scoring comparators, not independently proven non-binders.
4. **No measured complex exists.** A live RCSB search for entries containing component 657
   returned 8 structures — 5V02 (SK2 channel), 7BNJ (Notum), 7WDB (TRPC5), 8S6J (NavMs),
   8THG (Nav1.7), 9F2H (SARS-CoV-2 N protein), 9LZY/9LZZ (TRPC) — none is cathepsin S.
   Zero of the 62 CTSS structures contain 657. There is therefore no public co-crystal and no
   structural measurement of a CTSS–riluzole interaction to compare against.

### Results (all from `link2_struct/score_pivot.csv`, `riluzole_pose_geometry.csv`)

Best Vina affinity (kcal/mol), mean over the three receptors:

| ligand | class | 2F1G | 6YYP | 3OVX | mean |
|---|---|---|---|---|---|
| riluzole (657) | query | -6.11 | -6.15 | -6.10 | **-6.12** |
| GNF | positive | -7.62 | -7.26 | -7.51 | -7.46 |
| Q1H | positive | -7.28 | -7.24 | -7.20 | -7.24 |
| O64 | positive | -7.06 | -7.24 | -6.77 | -7.02 |
| naproxen | comparator | -7.52 | -7.70 | -6.83 | -7.35 |
| ibuprofen | comparator | -6.85 | -6.66 | -6.59 | -6.70 |
| aspirin | comparator | -6.42 | -6.37 | -6.44 | -6.41 |
| caffeine | comparator | -5.39 | -5.50 | -5.32 | -5.41 |

- Riluzole's score is highly reproducible: per-receptor multi-seed SD 0.006–0.011 kcal/mol,
  and the independent 7BNJ conformer scores -6.02 to -6.06.
- It is **weaker than all three positive controls** on every receptor (mean gap
  +1.12 kcal/mol, i.e. less favorable), and weaker than 3 of 4 comparators (aspirin,
  ibuprofen, naproxen) on every receptor; only caffeine scores worse. The mean comparator
  score (-6.47) is slightly more favorable than riluzole (-6.12). The score does not
  distinguish the proposed ligand from unrelated generic molecules.
- Pose geometry: in 2F1G the best riluzole pose reaches 3.92 Å of the Cys25 SG and contacts
  catalytic-site residues (CYS25, HIS164, GLY69, TRP26, GLY165, PHE70, PHE211, MET71, THR72,
  GLU115, GLY137, ASN163); in 6YYP its centroid lies 1.69 Å from the native Q1H centroid
  (same pocket) but stays 5.11 Å from CSO27; in 3OVX it is 6.33 Å from Cys25 SG and 5.30 Å
  from the native O64 centroid with only 7 contact residues — a peripheral, inconsistent pose.

### Link 2 conclusion — strength: **prediction (weak, negative-leaning)**

Docking supports only that a rigid riluzole molecule can be geometrically placed in the CTSS
active-site pocket of two of three receptor structures, with a reproducible score. It provides
no evidence of specific engagement: (i) no co-crystal or measured CTSS–riluzole complex exists
in the PDB; (ii) the docking score is unexceptional and fails to separate riluzole from generic
comparator molecules, three of which score better; (iii) pose proximity to the catalytic
cysteine is receptor-dependent (3.9–6.3 Å) and never shows a covalent-warhead geometry
(riluzole has no warhead). This is a predicted pose, not measured binding or inhibition, and
it must not be promoted to either.

**Missing observation needed for "direct measurement":** a biochemical inhibition curve
(recombinant human CTSS + fluorogenic peptide substrate, dose-response yielding IC50/Ki with
vehicle and known-inhibitor controls), ideally corroborated by a biophysical binding assay
(SPR/ITC/DSF) and/or a CTSS–riluzole co-crystal. Without these, target engagement remains
unestablished.
