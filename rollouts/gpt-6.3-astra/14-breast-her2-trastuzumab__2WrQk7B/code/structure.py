from Bio.PDB import PDBParser,ShrakeRupley
from Bio.SeqUtils import seq1
from scipy.spatial import cKDTree
import numpy as np,gemmi,copy
ref=''.join(open('her2.fa').read().splitlines()[1:]);grid=gemmi.read_ccp4_map('emmap.gz').grid
seqs=[];ep=[]
for name,rc,fab,off in [('1n8z','C','AB',22),('6oge','A','DE',0),('6oge','A','BC',0)]:
 s=PDBParser(QUIET=True).get_structure(name,name+'.pdb')[0]
 for c in list(s):
  if c.id not in fab+rc:s.detach_child(c.id);continue
  for r in list(c):
   if r.id[0]!=' ':c.detach_child(r.id)
 def seq(c):return ''.join(seq1(r.resname) for r in s[c])
 seqs.append([seq(i) for i in fab]);print(name,rc,fab,[len(seq(i)) for i in rc+fab], 'mismatches',[(r.id[1]+off,seq1(r.resname),ref[r.id[1]+off-1]) for r in s[rc] if seq1(r.resname)!=ref[r.id[1]+off-1]])
 def atoms(cs):return [a for c in cs for a in s[c].get_atoms() if a.element!='H']
 def xyz(a):return np.array([i.coord for i in a])
 x,y=atoms(rc),atoms(fab);X,Y=xyz(x),xyz(y);dist=cKDTree(X).sparse_distance_matrix(cKDTree(Y),5,output_type='dict');print('min',min(dist.values()))
 for cutoff in [3.5,4,4.5,5]:
  pairs=[(i,j) for (i,j),d in dist.items() if d<=cutoff];rs={x[i].parent.id[1]+off for i,j in pairs};ab={(y[j].parent.parent.id,y[j].parent.id[1]) for i,j in pairs};print(cutoff,len(pairs),len(rs),len(ab))
  if cutoff==4.5:
   ep.append(rs);print(sorted(rs),sorted(ab));
   if name=='6oge':
    for arr,ii in [(X,{i for i,j in pairs}),(Y,{j for i,j in pairs})]:
     coords=arr[sorted(ii)];vals=lambda v: grid.interpolate_position_array(np.asarray(v,dtype='float64')).mean();print('interface density vs six 8A axial shifts',vals(coords),[round(float(vals(coords+u)),2) for u in np.vstack([np.eye(3),-np.eye(3)])*8])
 def area(chains):
  a=copy.deepcopy(s)
  for c in list(a):
   if c.id not in chains:a.detach_child(c.id)
  ShrakeRupley(n_points=200).compute(a);return sum(i.sasa for i in a.get_atoms())
 print('half burial', (area(rc)+area(fab)-area(rc+fab))/2)
for i in [1,2]:
 print('ep overlap',len(ep[0]&ep[i]),len(ep[0]|ep[i]));print('Fv first 100 aligned positions', [sum(a==b for a,b in zip(x[:100],y[:100])) for x,y in zip(seqs[0],seqs[i])]);print('full', [sum(a==b for a,b in zip(x,y)) for x,y in zip(seqs[0],seqs[i])])
