import requests,json,re
from Bio.PDB import PDBParser
from scipy.spatial import cKDTree
import numpy as np
# UniProt sequence
u=json.load(open('/app/data/ERBB2_uniprot.json'))
seq=u['sequence']['value']; print('UniProt len',len(seq),seq[:50])
# parse insertions and unresolved residues: use PDB residue numbering for 1N8Z; read SEQRES vs ATOM to map missing residues in chain C
path='/app/data/pdb/1N8Z.pdb'; p=PDBParser(QUIET=True); m=p.get_structure('x',path)[0]
for ch in ['C']:
 res=[r for r in m[ch] if r.id[0]==' ']; nums=[r.id[1] for r in res]; print('chain',ch,'residues',len(res),'first,last',nums[0],nums[-1])
 # seq from residues
 pdbseq=''.join({'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}.get(r.resname,'X') for r in res)
 print('pdbseq first',pdbseq[:60]); print('matches positions in uniprot',seq.find(pdbseq[:30]),seq.find(pdbseq[-30:]))
# check sequence alignment offsets using pairwise2? Use Bio.Align
from Bio import Align
al=Align.PairwiseAligner(); al.mode='global'; al.match_score=2; al.mismatch_score=-1; al.open_gap_score=-5; al.extend_gap_score=-.5
align=al.align(seq,pdbseq)[0]; print(align)
# Get exact mapping by alignment blocks
mapping={}
for (s1,e1),(s2,e2) in zip(align.aligned[0],align.aligned[1]):
 if s1 is not None and s2 is not None:
  for i in range(e1-s1): mapping[nums[s2+i]]=s1+i+1
print('mapped',len(mapping),'560->',mapping.get(560),'557->',mapping.get(557))
# interface contacts from 1N8Z
from Bio.PDB import Selection
def contact_res(c1,c2,cut=4.0):
 A=[(r,a) for r in c1 if r.id[0]==' ' for a in r.child_list if getattr(a,'element',None) not in ['H','D']]
 B=[(r,a) for r in c2 if r.id[0]==' ' for a in r.child_list if getattr(a,'element',None) not in ['H','D']]
 cb=np.array([x[1].get_coord() for x in B]); tree=cKDTree(cb); out={}
 for r,a in A:
  near=tree.query_ball_point(a.get_coord(),cut)
  if near:
   for z in near:
    rb=B[z][0]; d=np.linalg.norm(a.get_coord()-B[z][1].get_coord()); out[(r.id[1],rb.id[1])]=min(out.get((r.id[1],rb.id[1]),99),d)
 return out
for ab in ['A','B']:
 con=contact_res(m['C'],m[ab]); byH={}
 for (c,abres),d in con.items(): byH[c]=min(byH.get(c,99),d)
 print('\nHER2 residues contacting',ab,'(1N8Z numbering -> UniProt):')
 for r,d in sorted(byH.items()): print(r,res_probe:=m['C'][r].resname,'->',mapping.get(r), 'min',round(d,2))
# domain map from UniProt
for f in u['features']:
 if f['type']=='Domain' or f['type']=='Topological domain' or f['type']=='Transmembrane':
  print(f['type'],f['location']['start']['value'],f['location']['end']['value'],f.get('description'))
