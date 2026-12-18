from collections import defaultdict
from Bio.PDB import PDBParser
import math,json,sys
p=PDBParser(QUIET=True).get_structure('x',sys.argv[1])[0]
res=defaultdict(list)
ligs=list(p['A'][('H_STI',201,' ')])
for r in p['A']:
 if r.id[0]!=' ': continue
 for at in r:
  for la in ligs:
   if at.element=='H' or la.element=='H':continue
   d=at-la
   if d<=4.0:
    res[(r.id[1],r.resname)].append((float(d),at.name,la.name,'polar' if at.element in 'NO' and la.element in 'NO' else 'heavy'))
contacts=[]
for k,v in sorted(res.items()):
 v=sorted(v)
 contacts.append({'resi':k[0],'resn':k[1],'min_A':round(float(v[0][0]),2),'closest':v[:4]})
print(json.dumps({'ligand_heavy_atoms':len(ligs),'contacts_4A':contacts},indent=2))
