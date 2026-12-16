from pathlib import Path
from Bio.PDB import MMCIFParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from scipy.spatial.distance import cdist

path = Path(__file__).with_name('6E3Y.cif')
metadata = MMCIF2Dict(str(path))
for ident, chain, ref in zip(metadata['_entity.pdbx_description'], metadata['_entity_poly.pdbx_strand_id'], metadata['_struct_ref.pdbx_db_accession']):
    print(chain, ident, ref)
model = MMCIFParser(QUIET=True).get_structure('6E3Y', path)[0]
ligand = [a for a in model['P'].get_atoms() if a.element not in ('H', 'D')]
for chain in ('R', 'E'):
    receptor = [a for a in model[chain].get_atoms() if a.element not in ('H', 'D')]
    distance = cdist([a.coord for a in ligand], [a.coord for a in receptor])
    print(chain, 'min heavy-atom distance in A', round(float(distance.min()),2),
          'peptide residues within 4 A', len({a.parent.id for a, close in zip(ligand, (distance<4).any(axis=1)) if close}),
          'receptor residues within 4 A', len({a.parent.id for a, close in zip(receptor, (distance<4).any(axis=0)) if close}))
