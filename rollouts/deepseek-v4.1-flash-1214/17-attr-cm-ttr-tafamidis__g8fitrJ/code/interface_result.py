import sys,numpy as np
from scipy.spatial.distance import cdist
sys.path.insert(0,'/app/analysis')
# avoid importing side-effect script: duplicate minimal via runpy? just parse coords with Bio
from Bio.PDB import MMCIFParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
id='3TCT';s=MMCIFParser(QUIET=True).get_structure(id,f'/app/analysis/structures/{id}.cif')[0];d=MMCIF2Dict(f'/app/analysis/structures/{id}.cif');ops=[]
for j in range(len(d['_pdbx_struct_oper_list.id'])):
 R=np.array([[float(d[f'_pdbx_struct_oper_list.matrix[{i}][{k}]'][j]) for k in range(1,4)] for i in range(1,4)])
 t=np.array([float(d[f'_pdbx_struct_oper_list.vector[{i}]'][j]) for i in range(1,4)]);ops.append((R,t))
C={}
for oi,(R,t) in enumerate(ops,1):
 for c in s:
  A=np.array([a.coord for r in c if r.id[0]==' ' for a in r if a.element!='H'])@R+t;C[f'{c.id}{oi}']=A
for a in C:
 for b in C:
  if a>=b:continue
  D=cdist(C[a],C[b]);print(a,b,'heavy pairs<=4A',int((D<=4).sum()),'residue-contact union',len(set(np.where(D<=4)[0])))
