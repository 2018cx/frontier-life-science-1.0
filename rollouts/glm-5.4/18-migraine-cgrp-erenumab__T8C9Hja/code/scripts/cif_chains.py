"""Print polymer entities (description, canonical sequence, chains) of an mmCIF file."""
import sys
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
d=MMCIF2Dict(sys.argv[1])
ent={}
for id_,desc,seq in zip(d['_entity_poly.entity_id'],d['_entity.pdbx_description'],d['_entity_poly.pdbx_seq_one_letter_code_can']):
    ent.setdefault(id_,[desc,seq.replace("\n","")])
chains={}
for id_,c in zip(d['_struct_asym.entity_id'],d['_struct_asym.id']):
    if id_ in ent: chains.setdefault(id_,[]).append(c)
for id_,(desc,seq) in ent.items():
    print(id_,desc[:70],len(seq),"chains",chains.get(id_))
    print("   ",seq)
