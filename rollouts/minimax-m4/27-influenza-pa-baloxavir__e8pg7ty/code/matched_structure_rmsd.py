import sys,csv
sys.path.insert(0,'.')
from Bio.PDB import PDBParser
import numpy as np
AA={'ALA','ARG','ASN','ASP','CYS','GLN','GLU','GLY','HIS','ILE','LEU','LYS','MET','PHE','PRO','SER','THR','TRP','TYR','VAL'}
p=PDBParser(QUIET=True)
def load(pid,ligid):
 c=next(p.get_structure(pid,f'rcsb/pdb/{pid}.pdb').get_models())['A'];ca={r.id[1]:a.coord for r in c if r.resname in AA for a in r if a.name=='CA' and a.get_altloc() in (' ','A')};lig=[r for r in c if r.resname=='E4Z' and r.id[1]==ligid][0];la={a.get_name().strip():a.coord for a in lig if a.element!='H' and a.get_altloc() in (' ','A')};return ca,la
def kabsch(P,Q):
 Pc=P.mean(0);Qc=Q.mean(0);U,S,Vt=np.linalg.svd((P-Pc).T@(Q-Qc));D=np.diag([1,1,np.sign(np.linalg.det(Vt.T@U.T))]);R=Vt.T@D@U.T;return R,Qc-R@Pc
def rms(P,Q):return float(np.sqrt(((P-Q)**2).sum(1).mean()))
rows=[]
for a,la,b,lb in [('6FS6',903,'6FS7',903),('7K0W',201,'7KAF',201),('7K0W',201,'7KBC',201),('7K0W',201,'8T5V',303),('7K0W',201,'8T5W',303),('6FS8',201,'6FS9',203)]:
 ca,liga=load(a,la);cb,ligb=load(b,lb);keys=sorted(set(ca)&set(cb));P=np.array([cb[k] for k in keys]);Q=np.array([ca[k] for k in keys]);R,t=kabsch(P,Q);names=sorted(set(liga)&set(ligb));LP=np.array([ligb[n] for n in names])@R.T+t;LQ=np.array([liga[n] for n in names]);rows.append(dict(reference=a,variant=b,n_ca=len(keys),ca_rmsd_A=rms(P@R.T+t,Q),ligand_rmsd_A=rms(LP,LQ)))
with open('matched_structure_rmsd.tsv','w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
for r in rows:print(r)
