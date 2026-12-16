from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1
import sys
for pdb in ['4OGX','4OGY','4PUB']:
 s=PDBParser(QUIET=True).get_structure(pdb,f'/app/analysis/raw/pdb/{pdb}.pdb')
 print('\n',pdb,'models',len(list(s.get_models())))
 for m in s:
  for c in m:
   aa=[r for r in c if r.id[0]==' ']
   het=[r for r in c if r.id[0]!=' ']
   print(' chain',c.id,'nAA',len(aa),'first/last',(aa[0].id[1],aa[-1].id[1]) if aa else None,'het',[(r.resname,len(r)) for r in het[:10]])
