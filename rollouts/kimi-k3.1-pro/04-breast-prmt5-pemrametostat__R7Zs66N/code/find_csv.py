from Bio.PDB import MMCIFParser
from pathlib import Path
s=MMCIFParser(QUIET=True).get_structure('9MGL','/app/analysis/structure_9mgl/9MGL.cif')
for model in s:
 for chain in model:
  rs=list(chain.get_residues());print(chain.id,len(rs),rs[0],rs[-1])
  hetero=sorted(set(r.id[0]+':'+r.resname for r in rs if r.id[0]!=' '));print(' HET',hetero)
print('MODELS',len(list(s)))
