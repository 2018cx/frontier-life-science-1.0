import os,json,numpy as np
from Bio.PDB import PDBParser
from Bio import Align
from scipy.spatial import cKDTree
# definitions verified from PDB COMPND + RCSB entity metadata fetched in trajectory
structs={
 '1N8Z': {'her2':'C','tzb':['A','B'],'drug':'trastuzumab'},
 '6OGE': {'her2':'A','tzb':['D','E'],'drug':'trastuzumab'},
 '8PWH': {'her2':'E','tzb':['A','B'],'drug':'trastuzumab'},
 '7MN8': {'her2':'B','tzb':['C','D'],'drug':'trastuzumab'},
 '6BGT': {'her2':'C','tzb':['A','B'],'drug':'trastuzumab mutant'},
 '1S78': {'her2':'A','tzb':['C','D'],'drug':'pertuzumab'},
}
up=json.load(open('/app/data/ERBB2_uniprot.json')); seq=up['sequence']['value']
aa3={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}
p=PDBParser(QUIET=True)
all_ep={}
for pdb,info in structs.items():
 path=f'/app/data/pdb/{pdb}.pdb'
 if not os.path.exists(path): continue
 m=p.get_structure(pdb,path)[0]
 if info['her2'] not in m: print('missing chain',pdb); continue
 her=m[info['her2']]; residues=[r for r in her if r.id[0]==' ']
 nums=[r.id[1] for r in residues]; hseq=''.join(aa3.get(r.resname,'X') for r in residues)
 al=Align.PairwiseAligner(); al.mode='global'; al.match_score=2; al.mismatch_score=-1; al.open_gap_score=-5; al.extend_gap_score=-0.5
 a=al.align(seq,hseq)[0]; mapping={}
 for (s1,e1),(s2,e2) in zip(a.aligned[0],a.aligned[1]):
  if s1 is not None and s2 is not None:
   for i in range(e1-s1): mapping[nums[s2+i]]=s1+i+1
 # contacts to antibody chains at 4.0A
 A=[(r,at) for r in residues for at in r.child_list if getattr(at,'element',None) not in ['H','D']]
 B=[]; abchainres={}
 for ch in info['tzb']:
  for r in m[ch]:
   if r.id[0]==' ': B += [(r,at) for at in r.child_list if getattr(at,'element',None) not in ['H','D']]
 if not A or not B: print('no atoms',pdb); continue
 cb=np.array([x[1].get_coord() for x in B]); tree=cKDTree(cb); con={}
 for r,at in A:
  near=tree.query_ball_point(at.get_coord(),4.0)
  for z in near:
   rb=B[z][0]; d=np.linalg.norm(at.get_coord()-B[z][1].get_coord())
   con[(r.id[1],rb.id[1])]=min(con.get((r.id[1],rb.id[1]),99),d)
 byr={}
 for (cr,abr),d in con.items(): byr[cr]=min(byr.get(cr,99),d)
 epoxy=sorted(set(mapping.get(r) for r in byr if mapping.get(r)))
 print(pdb,info['drug'],'HER2 residues',len(residues),'contact atom pairs',len(con),'HER2 contact residues',len(byr),'UniProt positions',epoxy)
 all_ep[pdb]=set(epoxy)
# epitope convergence
sets=list(all_ep.values()); union=set().union(*sets)
print('\nUnion epitope',sorted(union),'n',len(union))
for pdb,s in all_ep.items(): print(pdb,'overlap with union',len(s),'of',len(union))
tz=[s for pdb,s in all_ep.items() if pdb!='1S78']
print('Trastuzumab structures union',len(set().union(*tz)),'intersection of all',sorted(set.intersection(*tz)))
print('Pairwise Jaccard:')
for i,a in enumerate(tz):
 for b in tz[i+1:]:
  print([k for k,v in all_ep.items() if v is a][0],[k for k,v in all_ep.items() if v is b][0],round(len(a&b)/len(a|b),3))
