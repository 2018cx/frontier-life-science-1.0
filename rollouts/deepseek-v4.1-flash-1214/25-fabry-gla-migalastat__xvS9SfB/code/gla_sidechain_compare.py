from Bio.PDB import PDBParser
import numpy as np,json
from scipy.stats import mannwhitneyu
P=PDBParser(QUIET=True)
S1=P.get_structure('bound','/app/analysis/3S5Y.pdb'); S0=P.get_structure('apo','/app/analysis/3GXN.pdb')
AA={'ALA','ARG','ASN','ASP','CYS','GLN','GLU','GLY','HIS','ILE','LEU','LYS','MET','PHE','PRO','SER','THR','TRP','TYR','VAL'}
def residues(s): return {r.id[1]:r for r in s[0]['A'] if r.id[0]==' ' and r.resname in AA}
def atomdict(r,side=False): return {a.name:a.coord for a in r if a.element!='H' and a.get_altloc() in (' ','A') and (not side or a.name not in ('N','CA','C','O'))}
def kabsch(M,R):
 cm=M.mean(0); cr=R.mean(0); X=M-cm; Y=R-cr; U,S,Vt=np.linalg.svd(X.T@Y); d=np.sign(np.linalg.det(Vt.T@U.T)); rot=Vt.T@np.diag([1,1,d])@U.T
 return rot,cm,cr
bh=residues(S1); ap=residues(S0); common=sorted(set(bh)&set(ap))
M=np.array([bh[n]['CA'].coord for n in common]); R=np.array([ap[n]['CA'].coord for n in common])
lig=[r for r in S1[0]['A'] if r.resname=='DGJ'][0]; lc=np.array([a.coord for a in lig if a.element!='H'])
pocket=set()
for n in common:
 co=np.array([a.coord for a in bh[n] if a.element!='H'])
 if np.min(np.linalg.norm(co[:,None,:]-lc[None,:,:],axis=2))<=12: pocket.add(n)
core=[n for n in common if n not in pocket]
rot,cm,cr=kabsch(np.array([bh[n]['CA'].coord for n in core]),np.array([ap[n]['CA'].coord for n in core]))
vals={}
for n in common:
 h=atomdict(bh[n],True); a=atomdict(ap[n],True); names=sorted(set(h)&set(a))
 if not names: continue
 X=np.array([h[x] for x in names]); Y=np.array([a[x] for x in names])
 X=(X-cm)@rot.T+cr
 vals[n]=float(np.sqrt(np.mean(np.sum((X-Y)**2,axis=1))))
contacts=[47,92,93,134,142,168,170,203,207,227,231]
cv=[vals[n] for n in contacts if n in vals]; pv=[vals[n] for n in pocket if n in vals]; bv=[vals[n] for n in common if n not in pocket and n in vals]
out={'definition':'heavy side-chain atom RMSD after superposition on CA atoms of 313 core residues >12 A from DGJ',
     'contact_residues':{str(n):vals[n] for n in contacts if n in vals},
     'contact_median':float(np.median(cv)),'contact_mean':float(np.mean(cv)),
     'pocket12_median':float(np.median(pv)),'pocket12_mean':float(np.mean(pv)),
     'outside_median':float(np.median(bv)),'outside_mean':float(np.mean(bv)),
     'MWU_contact_vs_outside':[float(x) for x in mannwhitneyu(cv,bv,alternative='two-sided')]}
json.dump(out,open('/app/analysis/gla_sidechain_results.json','w'),indent=2); print(json.dumps(out,indent=2))
