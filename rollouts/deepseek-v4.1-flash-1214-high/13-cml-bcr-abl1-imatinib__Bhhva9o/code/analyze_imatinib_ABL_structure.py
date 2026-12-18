from Bio.PDB import PDBParser
from Bio.PDB.vectors import calc_dihedral
from collections import defaultdict
import math,json
p=PDBParser(QUIET=True).get_structure('x','analysis/sources/2HYY.pdb')[0]
out={'contacts':{},'DFG_torsions':{}}
for chain in p:
 lig=None
 for r in chain:
  if r.resname=='STI': lig=r
 if lig is None:continue
 contacts=defaultdict(list); polar=[]
 for r in chain:
  if r.id[0]!=' ':continue
  for at in r:
   for la in lig:
    if at.element=='H' or la.element=='H':continue
    dist=float(at-la)
    if dist<=4.0:contacts[(r.id[1],r.resname)].append((dist,at.name,la.name))
    if dist<=3.5 and at.element in 'NO' and la.element in 'NO':polar.append((dist,r.id[1],r.resname,at.name,la.name))
 out['contacts'][chain.id]={'residues':[{'resi':k[0],'resn':k[1],'min_A':round(min(x[0] for x in v),2)} for k,v in sorted(contacts.items())], 'polar_N_O_le_3.5A':[{'A':round(x[0],2),'resi':x[1],'resn':x[2],'protein_atom':x[3],'ligand_atom':x[4]} for x in sorted(polar)]}
 d=chain[381]; f=chain[382]
 def a(res,names):return round(math.degrees(calc_dihedral(*[res[x].get_vector() for x in names])),1)
 out['DFG_torsions'][chain.id]={'Asp381_chi2_CA-CB-CG-OD1':a(d,['CA','CB','CG','OD1']),'Phe382_chi2_CA-CB-CG-CD1':a(f,['CA','CB','CG','CD1'])}
print(json.dumps(out,indent=2))
