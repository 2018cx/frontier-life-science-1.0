from Bio.PDB import PDBParser
import numpy as np, json
P='/app/analysis/pdb/'; parser=PDBParser(QUIET=True)
entries={'GLA_WT':'3S5Y','GLA_D170A':'3TV8','GLB1':'3THD','NAGA':'4DO5','MYORG':'7QQG'}
out={}
for label,pid in entries.items():
 st=parser.get_structure(pid,P+pid+'.pdb'); chains=[]
 for c in st[0]:
  lig=[a for r in c if r.resname=='DGJ' for a in r]
  if not lig: continue
  contacts=[]
  for r in c:
   if r.id[0]!=' ' or r.resname=='DGJ': continue
   md=min(float(np.linalg.norm(a.coord-l.coord)) for a in r for l in lig)
   if md<=4: contacts.append({'residue':r.id[1],'aa':r.resname,'min_d':md})
  chains.append({'chain':c.id,'contacts':contacts,'ligand_atoms':len(lig)})
 out[label]={'pdb':pid,'chains':chains}
 print(label,pid,[(x['chain'],len(x['contacts']),[(z['residue'],z['aa'],round(z['min_d'],2)) for z in x['contacts']]) for x in chains])
json.dump(out,open('/app/analysis/selectivity_structures.json','w'),indent=2)
