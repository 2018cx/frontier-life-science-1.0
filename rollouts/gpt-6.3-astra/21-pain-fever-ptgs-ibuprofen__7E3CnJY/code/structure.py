from Bio.PDB import PDBParser,Superimposer
from Bio.SeqUtils import seq1
from Bio import Align,SeqIO
import numpy as np
from scipy.spatial.distance import cdist
def chain(f,c):return PDBParser(QUIET=True).get_structure(f,f+'.pdb')[0][c]
def atoms(c,name):return np.array([a.coord for r in c if r.resname==name for a in r if a.element!='H'])
for f,s,h in [('1EQG','1DIY','P23219'),('4PH9','3HS5','P35354')]:
 for ch in 'AB':
  c=chain(f,ch);x=atoms(c,'IBP');rs=[r for r in c if r.id[0]==' ' and 'CA' in r];seq=''.join(seq1(r.resname) for r in rs);hu=str(SeqIO.read(h+'.fa','fasta').seq);al=Align.PairwiseAligner(match_score=2,mismatch_score=-1,open_gap_score=-10,extend_gap_score=-.5).align(seq,hu)[0];mp={a:b for a,b in al.indices.T if min(a,b)>=0};print(f,ch,h,sum(seq[i]==hu[j] for i,j in mp.items()),len(mp));contacts=[]
  for i,r in enumerate(rs):
   d=cdist(x,[a.coord for a in r if a.element!='H']).min()
   if d<=4:contacts.append((seq[i]+str(r.id[1]),round(float(d),2),hu[mp[i]]+str(mp[i]+1)))
  print(contacts)
  b=chain(s,'B' if s=='3HS5' else 'A');br=[r for r in b if r.id[0]==' ' and 'CA' in r];common=[(i,j) for i,j in Align.PairwiseAligner(match_score=2,mismatch_score=-1,open_gap_score=-10,extend_gap_score=-.5).align(seq,''.join(seq1(r.resname) for r in br))[0].indices.T if min(i,j)>=0];fit=Superimposer();fit.set_atoms([rs[i]['CA'] for i,j in common],[br[j]['CA'] for i,j in common]);fit.apply(list(b.get_atoms()));print(s,b.id,len(common),round(fit.rms,3))
  for l in ['ACD','COH']:
   ds=cdist(x,atoms(b,l)).min(1);print(l,len(ds),sum(ds<2),round(ds.min(),2))
