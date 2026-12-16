from Bio.PDB import MMCIFParser
from Bio.PDB.Polypeptide import is_aa
import math,json
cfg={
'7DHI':['R'], '6H7M':['A','B'], '2Y04':['A','B'],
'7DHR':['R']
}
ligs={'7DHI':'68H','6H7M':'68H','2Y04':'68H','7DHR':'5FW'}
out={}
for pdb,rec_chains in cfg.items():
 s=MMCIFParser(QUIET=True).get_structure(pdb,f'/app/data/{pdb}.cif'); model=next(s.get_models())
 lig_res=[]
 for c in model:
  for r in c:
   if r.resname==ligs[pdb]: lig_res.append((c.id,r))
 res={}
 for recid in rec_chains:
  rch=model[recid]; lr=next(r for c in model for r in c if r.resname==ligs[pdb] and (c.id==rch.id or c.id in ['F']))
  # BioPDB sometimes ligand is same auth chain; select all matching residue names
  all_lig=[r for c in model for r in c if r.resname==ligs[pdb]]
  # choose ligand closest to receptor chain
  r_bb=[a for r in rch if is_aa(r,standard=False) for a in r]
  best=None
  for l in all_lig:
   ds=[math.dist(a.coord,b.coord) for a in l for b in r_bb if a.element!='H' and b.element!='H']
   mind=min(ds)
   if best is None or mind<best[0]: best=(mind,l)
  lr=best[1]; lig_atoms=[a for a in lr if a.element!='H']; contact=[]
  for r in rch:
   if not is_aa(r,standard=False): continue
   ratoms=[a for a in r if a.element!='H']
   if not ratoms: continue
   d=min(math.dist(a.coord,b.coord) for a in lig_atoms for b in ratoms)
   if d<=4.5:
    nn=min(math.dist(a.coord,b.coord) for a in lig_atoms if a.element in ['N','O'] for b in ratoms if b.element in ['N','O']) if any(a.element in ['N','O'] for a in lig_atoms) and any(b.element in ['N','O'] for b in ratoms) else 99
    contact.append({'res':f'{r.resname}{r.id[1]}','min_dist':round(d,3),'polar_dist':round(nn,3)})
  contact.sort(key=lambda x:x['min_dist'])
  res[recid]={'ligand':lr.resname,'ligand_resseq':lr.id[1],'contact_count_4_5':len(contact),'contacts':contact}
 out[pdb]=res
 print('\n###',pdb,ligs[pdb])
 for cid,x in res.items():
  print('chain',cid,'contacts',x['contact_count_4_5'],x['contacts'])
open('/app/data/pdb_contacts.json','w').write(json.dumps(out,indent=2))
