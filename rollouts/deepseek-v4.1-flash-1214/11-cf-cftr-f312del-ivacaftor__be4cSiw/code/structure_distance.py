from Bio.PDB import MMCIFParser
from math import dist
s=MMCIFParser(QUIET=True).get_structure('x','/app/analysis/6O2P.cif')[0]
chain=s['A']
lig=[r for r in chain if r.resname=='VX7']
print('ligands',[(r.id,[a.coord for a in r]) and len(list(r)) for r in lig])
for residue_id in [312]:
 r=chain[(' ',residue_id,' ')]
 vals=[]
 for la in lig[0]:
  if not la.element or la.element=='H': continue
  for a in r:
   if a.element=='H': continue
   vals.append((dist(a.coord,la.coord),a.name,la.name))
 vals.sort()
 print('F%d closest heavy-atom distance %.2f A (%s/%s)'%(residue_id,vals[0][0],vals[0][1],vals[0][2]))
print('residues contacting ligand <=5A')
out=[]
for r in chain:
 if r.resname=='VX7' or 'H_' in r.resname: continue
 vals=[dist(a.coord,la.coord) for a in r if a.element!='H' for la in lig[0] if la.element!='H']
 if vals and min(vals)<=5:
  out.append((r.resname+str(r.id[1]),round(min(vals),2)))
print(out)
