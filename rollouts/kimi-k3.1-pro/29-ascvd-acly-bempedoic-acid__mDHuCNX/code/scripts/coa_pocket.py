from pathlib import Path
import gemmi
import pandas as pd

root = Path('/app/analysis')
st = gemmi.read_structure(str(root / 'data/pdb/6HXM.cif'))
model = st[0]
assert st.resolution == 1.3
ligands = [(chain.name, residue) for chain in model for residue in chain if residue.name in ['COA', 'FLC']]
print('PDB 6HXM X-ray; model 1; resolution', st.resolution, 'Angstrom')
print('Instances', [(chain, residue.name, residue.seqid.num) for chain, residue in ligands])
rows = []
for chain_name, ligand in ligands:
    if ligand.name != 'COA':
        continue
    for sulfur in (a for a in ligand if a.element == gemmi.Element('S')):
        conformer = sulfur.altloc if sulfur.altloc.strip() else '-'
        print('CoA', chain_name, 'S atom', sulfur.name, 'altloc', conformer, 'occupancy', sulfur.occ)
        for chain in model:
            for residue in chain:
                if residue.name in ['HOH', 'FLC', 'COA']:
                    continue
                for atom in residue:
                    if atom.element == gemmi.Element('H'):
                        continue
                    distance = atom.pos.dist(sulfur.pos)
                    if distance <= 5:
                        rows.append({'ligand_chain': chain_name, 'CoA_altloc': conformer,
                            'ligand_atom': sulfur.name, 'protein_chain': chain.name,
                            'residue': residue.name, 'residue_seq': residue.seqid.num,
                            'atom': atom.name, 'distance_A': distance, 'S_occupancy': sulfur.occ})
records = pd.DataFrame(rows).sort_values(['CoA_altloc', 'distance_A'])
records.to_csv(root / 'tables/6HXM_CoA_S_neighborhood.tsv', sep='\t', index=False)
for conformer, frame in records.groupby('CoA_altloc'):
    print(conformer, '5A residues', sorted(set(zip(frame.residue, frame.residue_seq))), 'contacts', len(frame))
    print('nearest', frame.iloc[0].to_dict())
print('Each distance is between measured modelled coordinates; no pose or affinity for bempedoic acid was modelled.')
