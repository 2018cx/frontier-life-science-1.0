from Bio.PDB import PDBParser
from Bio.PDB.vectors import calc_dihedral
import math,json
p=PDBParser(QUIET=True);out={}
for fn in ['1IEP','2GQG']:
 s=p.get_structure(fn,f'analysis/sources/{fn}.pdb')[0]['A']; d=s[381]; f=s[382]
 def a(res,names): return round(math.degrees(calc_dihedral(*[res[x].get_vector() for x in names])),1)
 out[fn]={'DFG_residues':[(x.id[1],x.resname) for x in [d,f,s[383]]], 'Asp381_chi1_N-CA-CB-CG':a(d,['N','CA','CB','CG']),'Asp381_chi2_CA-CB-CG-OD1':a(d,['CA','CB','CG','OD1']),'Phe382_chi1_N-CA-CB-CG':a(f,['N','CA','CB','CG']),'Phe382_chi2_CA-CB-CG-CD1':a(f,['CA','CB','CG','CD1'])}
print(json.dumps(out,indent=2))
