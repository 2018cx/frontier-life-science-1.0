from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from collections import defaultdict
import numpy as np

for entry, chain, ligand in [('8yn2','R','HSM'),('7dfl','R','HSM'),('8x63','B','Y5E'),('8x64','B','Y5R')]:
    d = MMCIF2Dict(entry+'.cif')
    fields = ['group_PDB','type_symbol','auth_asym_id','auth_seq_id','label_comp_id','label_atom_id','Cartn_x','Cartn_y','Cartn_z']
    groups, lig = defaultdict(list), []
    for kind, elem, c, i, comp, atom, *xyz in zip(*(d['_atom_site.'+k] for k in fields)):
        if elem == 'H' or c != chain:
            continue
        xyz = np.array(xyz,dtype=float)
        if comp == ligand:
            lig.append((atom,xyz))
        elif kind == 'ATOM':
            groups[int(i),comp].append((atom,xyz))
    contacts = {}
    for (i,comp), atoms in groups.items():
        dist,a,b = min((np.linalg.norm(x-y),a,b) for a,x in atoms for b,y in lig)
        if dist <= 4:
            contacts[i,comp] = dist,a,b
    assert (107,'ASP') in contacts
    print(entry,chain,ligand,d['_em_3d_reconstruction.resolution'][0],len(contacts),'residues <=4 Angstrom')
    for (i,comp),(dist,a,b) in sorted(contacts.items(),key=lambda x:x[1][0]):
        print(f'  {comp}{i} {a}-{b} {dist:.2f}')
