#!/usr/bin/env python3
from Bio.PDB import MMCIFParser
import numpy as np, json
p=MMCIFParser(QUIET=True)
def load(i):return {r.id[1]:r for r in p.get_structure('x',f'/app/data/raw/{i}.cif')[0]['A'] if r.id[0]==' ' and 'CA' in r}
s={i:load(i) for i in ['8HEZ','7YNK','7YNJ','9KKW','9KKQ','9KMN']}
C=list(range(276,548));N=list(range(23,218))
commonC=[k for k in C if all(k in s[i] for i in s)];commonN=[k for k in N if all(k in s[i] for i in s)]
C=commonC;N=commonN
A_c=np.array([s['8HEZ'][k]['CA'].coord for k in C]);A_n=np.array([s['8HEZ'][k]['CA'].coord for k in N]);out={}
for i in s:
 if i=='8HEZ':continue
 B_c=np.array([s[i][k]['CA'].coord for k in C]);ca=A_c.mean(0);cb=B_c.mean(0);U,sv,Vt=np.linalg.svd((A_c-ca).T@(B_c-cb));R=Vt.T@U.T
 if np.linalg.det(R)<0:Vt[-1]*=-1;R=Vt.T@U.T
 c_rms=float(np.sqrt((((A_c-ca)@R.T+cb-B_c)**2).sum(1).mean()))
 B_n=np.array([s[i][k]['CA'].coord for k in N]);n_shift=float(np.linalg.norm(((A_n-ca)@R.T+cb).mean(0)-B_n.mean(0)))
 n_rms=float(np.sqrt((((((A_n-ca)@R.T+cb)-B_n)**2).sum(1)).mean()))
 out[i]={'C_axis_CA_RMSD_A':round(c_rms,3),'N_centroid_shift_after_Calign_A':round(n_shift,2),'N_CA_RMSD_after_Calign_A':round(n_rms,3)};print(i,out[i])
json.dump(out,open('/app/analysis/tables/conformation_compare.json','w'),indent=2)
