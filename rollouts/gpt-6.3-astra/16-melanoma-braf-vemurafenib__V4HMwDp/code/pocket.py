from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1
from rdkit import Chem
import gzip,xml.etree.ElementTree as ET
k=Chem.MolToInchiKey(Chem.SDMolSupplier('cid.sdf')[0]);print(k,k in open('032.cif').read())
s=''.join(open('braf').read().splitlines()[1:]);print(s[599])
for pdb,v in [('3og7','val'),('wt','wtval')]:
 m=PDBParser(QUIET=True).get_structure('',pdb+'.pdb')[0];print(pdb)
 for c in m:
  aa=[r for r in c if r.id[0]==' '];print(c.id,len(aa),[(r.id[1],r.resname) for r in aa if 449<=r.id[1]<=720 and s[r.id[1]-1]!=seq1(r.resname)],'600',c[600].resname if 600 in c else 'unresolved')
  for l in c:
   if l.resname!='032':continue
   d={r.resname+str(r.id[1]):round(float(min(a-b for a in l for b in r)),2) for r in aa};print(len(l),{i:j for i,j in d.items() if j<=4 or i.endswith('600')})
 for x in ET.parse(gzip.open(v+'.gz')).iter('ModelledSubgroup'):
  if x.get('resname')=='032':print([x.get(i) for i in ['chain','rscc','rsr','avgoccu']])
