from Bio.PDB.MMCIFParser import MMCIFParser
import glob,os,numpy as np,pandas as pd
# collect first ligand per pdb, heavy atoms by name
lig={}
for f in sorted(glob.glob('/app/data/raw/pdb/assembly/*.cif')):
 pdb=os.path.basename(f).split('-')[0]
 s=MMCIFParser(QUIET=True).get_structure(pdb,f)
 for c in s[0]:
  for r in c:
   if r.resname=='3MI':
    d={a.get_name():a.coord for a in r.get_atoms() if a.element!='H'}
    lig.setdefault(pdb,d); break
  if pdb in lig: break
ref='3TCT'; common=set(lig[ref])
rows=[]
for pdb,d in lig.items():
 names=sorted(common & set(d))
 A=np.array([lig[ref][n] for n in names]); B=np.array([d[n] for n in names])
 # Kabsch B->A
 ca=A.mean(0); cb=B.mean(0); X=B-cb; Y=A-ca
 U,S,Vt=np.linalg.svd(X.T@Y); R=U@Vt
 if np.linalg.det(R)<0: U[:,-1]*=-1; R=U@Vt
 Bfit=X@R+ca
 rmsd=np.sqrt(((Bfit-A)**2).sum(1).mean())
 rows.append({'pdb':pdb,'n_common_atoms':len(names),'rmsd_to_3TCT_A':rmsd,'centroid_shift_A':np.linalg.norm(B.mean(0)-A.mean(0))})
print(pd.DataFrame(rows).to_string(index=False)); pd.DataFrame(rows).to_csv('/app/analysis/tables/tafamidis_pose_rmsd.tsv',sep='\t',index=False)
