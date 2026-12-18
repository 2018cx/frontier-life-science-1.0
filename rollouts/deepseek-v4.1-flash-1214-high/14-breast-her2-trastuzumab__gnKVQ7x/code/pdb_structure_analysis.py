import os,math,numpy as np,pandas as pd
from Bio.PDB import PDBParser,PPBuilder
from Bio.PDB.SASA import ShrakeRupley
from Bio.SeqUtils.ProtParam import ProteinAnalysis
p=PDBParser(QUIET=True)
for fn in ['1N8Z','6OGE','8PWH','9QBF','9QBG','1S78']:
 path='/app/data/pdb/'+fn+'.pdb'
 if not os.path.exists(path): continue
 s=p.get_structure(fn,path); m=s[0]
 print('\n###',fn,'models',len(s),'chains',[(c.id,len(c)) for c in m])
 # identify chains by sequence match to HER2 extracellular (UniProt 23-652)
 chains={c.id:' '.join(r.get_resname() for r in c if r.id[0]==' ')[:0] for c in m}
 # labels
 for c in m:
  aa=''.join([res.get_resname() for res in c if res.id[0]==' '])
  print('chain',c.id,'aa len',len(aa),'first20',aa[:20])
 # Use interface contacts at 4.0A between protein chains
 atoms=[]
 for c in m:
  cs=[(res,atom) for res in c if res.id[0]==' ' and hasattr(res,'child_dict') for atom in res.child_list if getattr(atom,'element',None) not in ['H','D']]
  if cs: atoms.append((c.id,cs))
 for i in range(len(atoms)):
  for j in range(i+1,len(atoms)):
   a,b=atoms[i],atoms[j]
   # fast subset if small enough
   if len(a[1])*len(b[1])>8e7: continue
   ca=np.array([x[1].get_coord() for x in a[1]]); cb=np.array([x[1].get_coord() for x in b[1]])
   # scipy cKDTree
   from scipy.spatial import cKDTree
   tree=cKDTree(cb); hits=[]
   for k,coord in enumerate(ca):
    near=tree.query_ball_point(coord,4.0)
    if near: hits.append((k,near))
   if hits:
    pairs=set((a[1][k][0].id,b[1][z][0].id) for k,near in hits for z in near)
    # only include residues with sidechain? report min dist and n residue pairs, interface atoms
    resa=set(x[0] for x in pairs); resb=set(x[1] for x in pairs)
    print('interface',a[0],b[0],'contacts<=4A atom_pairs',sum(len(n) for _,n in hits),'resA',len(resa),'resB',len(resb))
# specific interface for 1N8Z chain C (HER2) vs A/B, identify residue indices and epitope region
s=p.get_structure('1N8Z','/app/data/pdb/1N8Z.pdb'); m=s[0]
from scipy.spatial import cKDTree
def contacts(c1,c2,cut=4.0):
 A=[(r,a) for r in c1 if r.id[0]==' ' and hasattr(r,'child_dict') for a in r.child_list if getattr(a,'element',None) not in ['H','D']]; B=[(r,a) for r in c2 if r.id[0]==' ' and hasattr(r,'child_dict') for a in r.child_list if getattr(a,'element',None) not in ['H','D']]
 cb=np.array([x[1].get_coord() for x in B]); tree=cKDTree(cb); out=[]
 for r,a in A:
  near=tree.query_ball_point(a.get_coord(),cut)
  for z in near: out.append((r.id[1],r.resname,B[z][0].id[1],B[z][0].resname,np.linalg.norm(a.get_coord()-B[z][1].get_coord())))
 return out
for ab in ['A','B']:
 con=contacts(m['C'],m[ab]); print('\n1N8Z HER2 chain C vs',ab,'n contact atoms',len(con),'min',min(x[4] for x in con),'HER2 residues',sorted(set(x[0] for x in con)),'AB residues',sorted(set(x[2] for x in con)))
 # chain C residue positions in UniProt: crystallized starts? print sequential
 for c in m:
  if c.id==ab:
   print('AB chain',ab,'first res',list(c)[0].resname,list(c)[0].id, 'last',list(c)[-1].resname,list(c)[-1].id)
# interface burried area via delta SASA
sr=ShrakeRupley()
m_copy=s.copy(); 
def complex_sasa(chs):
 s2=p.get_structure('x','/app/data/pdb/1N8Z.pdb'); mm=s2[0]
 for c in list(mm):
  if c.id not in chs: mm.detach_child(c.id)
 sr.compute(mm,level='C'); return sum(c.sasa for c in mm.get_chains())
s_her=complex_sasa('C'); s_fab=complex_sasa('AB'); s_both=complex_sasa('ABC')
print('\nSASA 1N8Z HER2 alone',s_her,'Fab alone',s_fab,'complex',s_both,'buried interface A2',(s_her+s_fab-s_both))
# Heavy/light chains in newer structures and contact residues
