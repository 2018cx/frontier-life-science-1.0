import json,collections,numpy as np
from pathlib import Path
from Bio.PDB import MMCIFParser
lines=Path('/app/data/raw/8j79.cif').read_text().splitlines()
start=next(i for i,x in enumerate(lines) if x.strip()=='_atom_site.group_PDB')
headers=[]
for s in lines[start:]:
 if not s.startswith('_'):break
 headers.append(s)
rows=[]
print('HEADERS',headers)
for s in lines[start+len(headers):]:
 if s.startswith('#'):break
 f=s.split();rows.append(dict(zip([x.strip().split('.')[-1] for x in headers],f)))
print('FIRST ROW',rows[:2])
lig=[r for r in rows if r['label_comp_id']=='141']
mo=[r for r in rows if r['label_comp_id']=='ZXF' and r['label_atom_id']=='MO']
results=[]
for ls in lig:
 if ls['label_atom_id']!='N8':continue
 for ms in mo:
  if ls['auth_asym_id']==ms['auth_asym_id']:
   lpos=np.array([float(ls['Cartn_'+a]) for a in 'xyz']);mpos=np.array([float(ms['Cartn_'+a]) for a in 'xyz'])
   record={'pdb':'8J79','chain':ls['auth_asym_id'],'lig_alt':ls['label_alt_id'],'mo_alt':ms['label_alt_id'],'lig_occ':float(ls['occupancy']),'mo_occ':float(ms['occupancy']),'N8_Mo_A':float(np.linalg.norm(lpos-mpos))}
   if record['N8_Mo_A']<8:
    print('PAIR',record);results.append(record)
for pdb in ['3bdj','8j79']:
 s=MMCIFParser(QUIET=True).get_structure(pdb,'/app/data/raw/'+pdb+'.cif');model=next(s.get_models())
 for chain in model:
  contacts=collections.defaultdict(lambda:999.)
  for ligand in [r for r in chain if r.resname=='141']:
   for a in ligand:
    for residue in chain:
     if residue.id[0]!=' ':continue
     for atom in residue:
      d=float(atom-a)
      if d<4:contacts[(residue.resname,residue.id[1],atom.name)]=min(d,contacts[(residue.resname,residue.id[1],atom.name)])
  print('CONTACTS',pdb,chain.id,sorted([(v,k) for k,v in contacts.items()])[:35])
json.dump(results,open('/app/analysis/tables/8J79_ligand_moco_distances.json','w'),indent=2)
