from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1
import sys
p=PDBParser(QUIET=True)
for fn in sys.argv[1:]:
 s=p.get_structure(fn.split('/')[-1],fn)
 print('\n',fn)
 for m in s:
  for c in m:
   aa=[r for r in c if r.id[0]==' ']
   het=[r for r in c if r.id[0]!=' ' and r.resname!='HOH']
   seq=''.join(seq1(r.resname) for r in aa)
   print(c.id,'residues',len(aa),'range',aa[0].id[1] if aa else None,aa[-1].id[1] if aa else None,'het',[(r.resname,r.id[1]) for r in het][:10], 'seq',seq[:80])
