import os,json,numpy as np
from Bio.PDB import PDBParser
from Bio import Align
from scipy.spatial import cKDTree
up=json.load(open('/app/data/ERBB2_uniprot.json')); seq=up['sequence']['value']; aa3={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}
p=PDBParser(QUIET=True)
S={'1N8Z':('C',['A','B']),'6OGE':('A',['D','E']),'8PWH':('E',['A','B']),'7MN8':('B',['C','D']),'6BGT':('C',['A','B']),'1S78':('A',['C','D'])}
def contacts(pdb,her2ch,abchs):
 m=p.get_structure(pdb,f'/app/data/pdb/{pdb}.pdb')[0]; res=[r for r in m[her2ch] if r.id[0]==' ']; nums=[r.id[1] for r in res]; hseq=''.join(aa3.get(r.resname,'X') for r in res)
 al=Align.PairwiseAligner(); al.mode='global'; al.match_score=2; al.mismatch_score=-1; al.open_gap_score=-5; al.extend_gap_score=-0.5; a=al.align(seq,hseq)[0]; mapping={}
 for (s1,e1),(s2,e2) in zip(a.aligned[0],a.aligned[1]):
  if s1 is not None and s2 is not None:
   for i in range(e1-s1): mapping[nums[s2+i]]=int(s1+i+1)
 A=[(r,at) for r in res for at in r.child_list if getattr(at,'element',None) not in ['H','D']]; B=[]
 for ch in abchs:
  B += [(r,at) for r in m[ch] if r.id[0]==' ' for at in r.child_list if getattr(at,'element',None) not in ['H','D']]
 cb=np.array([x[1].get_coord() for x in B]); tree=cKDTree(cb); pairs=set()
 for r,at in A:
  for z in tree.query_ball_point(at.get_coord(),4.0): pairs.add((r.id[1],B[z][0].id[1]))
 return mapping, sorted(set(mapping[r] for r,_ in pairs if r in mapping))
for pdb,(h,abs_) in S.items():
 mp,ep=contacts(pdb,h,abs_); print(pdb,'HER2 chain',h,'AB',abs_,'n_contacts(UniProt)',len(ep),'positions',','.join(map(str,ep)))
