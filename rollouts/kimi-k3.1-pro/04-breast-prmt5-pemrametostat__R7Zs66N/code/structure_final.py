from Bio.PDB import MMCIFParser
import numpy as np,pandas as pd,json,hashlib,pathlib
root=pathlib.Path('/app/analysis/structure_9mgl')
s=MMCIFParser(QUIET=True).get_structure('9mgl',root/'9MGL.cif');model=s[0]
for chain in model:
 print('CHAIN',chain.id,'residues',len([r for r in chain if r.id[0]==' ']))
lig=next(r for r in model['A'] if r.resname=='A1BLM')
mta=next(r for r in model['A'] if r.resname=='MTA')
polar=[]
for a in lig:
 if a.element=='H':continue
 for chain in model:
  for rr in chain:
   if rr==lig or rr.id[0]=='W':continue
   for b in rr:
    if b.element=='H':continue
    dist=float(np.linalg.norm(a.coord-b.coord))
    if dist<4:polar.append({'ligand':f'{lig.resname}:{a.name}','chain':chain.id,'residue':f'{rr.resname}:{rr.id[1]}','neighbor_atom':b.name,'distance_A':dist})
p=pd.DataFrame(polar);p.to_csv(root/'all_heavy_atom_contacts_under_4A.csv',index=False)
print('CLOSE CONTACTS')
for residue,g in p.groupby(['chain','residue']):
 print(residue,'nearest',g.sort_values('distance_A').iloc[0].to_dict())
print('PRMT5-MTA ligand min any atom',min(float(np.linalg.norm(a.coord-b.coord)) for a in lig for b in mta))
# human matches input: align 637 aa model one letter with reference after excluding eight aligned fusion residues
from Bio import SeqIO,Align
entry=json.load(open(root/'polymer_entity.json'))
seq=entry['entity_poly']['pdbx_seq_one_letter_code_can'];print('SEQ',seq[:70],len(seq),'native_length',637,'offset',len(seq)-637)
print('STRUCTURE_MD5',hashlib.md5((root/'9MGL.cif').read_bytes()).hexdigest())
print('ligand formula(values)',lig.resname,len(lig),'occupancy',set(a.occupancy for a in lig),'Bstats',np.median([a.bfactor for a in lig]))
# label residues located under 6A of ligand heavy atoms
for chainid,rid in [('A',444),('A',309),('A',577),('A',578),('A',579),('A',580),('A',327),('A',577),('A',330)]:
 rr=model[chainid][rid];ds=[np.linalg.norm(a.coord-b.coord) for a in lig if a.element!='H' for b in rr if b.element!='H'];print('RESIDUE_CONTACT',chainid,rr.resname,rid,float(min(ds)))
