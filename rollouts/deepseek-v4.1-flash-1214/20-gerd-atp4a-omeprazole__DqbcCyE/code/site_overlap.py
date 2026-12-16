import numpy as np,json

def atoms(path):
 out=[]
 for l in open(path,errors='ignore'):
  if l.startswith(('ATOM  ','HETATM')):
   try: out.append({'rec':l[:6].strip(),'atom':l[12:16].strip(),'resname':l[17:20].strip(),'chain':l[21],'resid':int(l[22:26]),'xyz':np.array([float(l[30:38]),float(l[38:46]),float(l[46:54])])})
   except: pass
 return out

def kabsch(P,Q):
 # find R,t so transformed P approximates Q
 cp=P.mean(0);cq=Q.mean(0);H=(P-cp).T@(Q-cq);U,S,Vt=np.linalg.svd(H);R=Vt.T@U.T
 if np.linalg.det(R)<0:Vt[-1]*=-1;R=Vt.T@U.T
 return R,cq-R@cp

def align_atoms(A,B,site=None):
 caA={x['resid']:x['xyz'] for x in A if x['rec']=='ATOM' and x['chain']=='A' and x['atom']=='CA'}
 caB={x['resid']:x['xyz'] for x in B if x['rec']=='ATOM' and x['chain']=='A' and x['atom']=='CA'}
 ids=sorted(set(caA)&set(caB));
 if site is not None: ids=[i for i in ids if np.linalg.norm(caA[i]-site)<=18]
 P=np.array([caA[i] for i in ids]);Q=np.array([caB[i] for i in ids]);R,t=kabsch(P,Q);rmsd=float(np.sqrt(np.mean(np.sum(((P@R.T+t)-Q)**2,axis=1))))
 return R,t,rmsd,len(ids)
A=atoms('/app/analysis/data/6JXH.pdb')
# actual transport K identified by contacts with E795/E820
K=[x for x in A if x['rec']=='HETATM' and x['resname']=='K']
def close(x,row):return np.linalg.norm(x['xyz']-row['xyz'])<=4
Ksite=[x for x in K if any(r['resname']=='GLU' and r['resid'] in (795,820) and close(x,r) for r in A if r['rec']=='ATOM')]
out={}
for pid,ligcode in [('5YLU','HKT'),('5YLV','8WX')]:
 B=atoms('/app/analysis/data/'+pid+'.pdb');R,t,rmsd,n=align_atoms(A,B,Ksite[0]['xyz'])
 Bheavy=[x for x in B if x['rec']=='HETATM' and x['resname']==ligcode]
 kt=[x['xyz']@R.T+t for x in Ksite]
 ds=[[float(np.linalg.norm(k-y['xyz'])) for y in Bheavy if y['atom']!='H'] for k in kt]
 out[pid]={'alignment_ca_n':n,'alignment_rmsd_A':round(rmsd,3),'transported_K_sites':len(Ksite),'min_K_to_ligand_heavy_atom_A':round(min(min(x) for x in ds),3),'K_to_ligand_atom_distances_A':[[round(v,2) for v in x] for x in ds]}
json.dump(out,open('/app/analysis/site_overlap_results.json','w'),indent=2)
print(json.dumps(out,indent=2))
