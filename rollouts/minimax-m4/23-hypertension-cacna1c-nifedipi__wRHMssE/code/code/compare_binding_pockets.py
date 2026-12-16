#!/usr/bin/env python3
from Bio.PDB import MMCIFParser
import numpy as np, json
root='/app/analysis/data/'
parser=MMCIFParser(QUIET=True)
def load(sid,chain):
 return parser.get_structure(sid,root+sid+'.cif')[0][chain]
def ca(res,num):
 try: return res[(' ',num,' ')]['CA'].coord.astype(float)
 except Exception: return None
def kabsch(P,Q):
 # transform P onto Q
 Pc=P-P.mean(0); Qc=Q-Q.mean(0)
 H=Pc.T@Qc; U,S,Vt=np.linalg.svd(H); d=np.sign(np.linalg.det(Vt.T@U.T)); D=np.diag([1,1,d]); R=Vt.T@D@U.T
 Pt=Pc@R.T+Q.mean(0)
 return R,P.mean(0),Q.mean(0),Pt
def rmsd(P,Q): return float(np.sqrt(((P-Q)**2).sum(1).mean()))
def compare(sid1,ch1,res1,sid2,ch2,res2,label):
 A=load(sid1,ch1); B=load(sid2,ch2); P=[];Q=[];used=[]
 for n1,n2 in zip(res1,res2):
  p=ca(A,n1); q=ca(B,n2)
  if p is not None and q is not None: P.append(p);Q.append(q);used.append((n1,n2))
 P=np.array(P);Q=np.array(Q); R,t1,t2,Pt=kabsch(P,Q)
 print(label,'n',len(P),'raw_rmsd',round(rmsd(P,Q),3),'aligned_rmsd',round(rmsd(Pt,Q),3))
 return {'label':label,'n':len(P),'raw_rmsd':rmsd(P,Q),'aligned_rmsd':rmsd(Pt,Q),'pairs':used,'R':R.tolist(),'t1':t1.tolist(),'t2':t2.tolist()}
contacts=json.load(open('/app/analysis/results/structure_ligand_contacts.json'))
mapped=json.load(open('/app/analysis/results/cav11_nifedipine_contacts_mapped_to_cav12.json'))['contacts']
nif4=[r for r in mapped if r['min_distance']<=4.0]; nif5=mapped
ben4=[r for r in contacts['benidipine-Cav1.2']['contacts_le_5A'] if r['min_distance']<=4.0]; ben5=contacts['benidipine-Cav1.2']['contacts_le_5A']
setn4={r['human_resseq'] for r in nif4}; setn5={r['human_resseq'] for r in nif5}; setb4={r['resseq'] for r in ben4}; setb5={r['resseq'] for r in ben5}
print('nifedipine mapped human residues <=4A',sorted(setn4)); print('benidipine human residues <=4A',sorted(setb4)); print('overlap <=4A',sorted(setn4&setb4),len(setn4&setb4),'of',len(setn4),len(setb4))
print('overlap <=5A',sorted(setn5&setb5),len(setn5&setb5),'of',len(setn5),len(setb5))
out={}
out['nif4_vs_ben4']=compare('6JP5','A',[r['resseq'] for r in nif4],'8HMB','D',[r['human_resseq'] for r in nif4],'nifedipine Cav1.1 pocket vs benidipine Cav1.2 pocket (<=4A mapped)')
out['nif5_vs_ben5union']=compare('6JP5','A',[r['resseq'] for r in nif5],'8HMB','D',[r['human_resseq'] for r in nif5],'nifedipine Cav1.1 pocket vs same mapped residues in Cav1.2')
# same human residue pocket, benidipine-bound vs apo
union=sorted(setn5|setb5)
out['human_ben_vs_apo_union']=compare('8HMB','D',union,'8HLP','A',union,'human Cav1.2 benidipine vs apo, union pocket residues')
# same rabbit pocket, nifedipine vs apo and other ligands
rabunion=sorted({r['resseq'] for r in contacts['nifedipine-Cav1.1']['contacts_le_5A']} | {r['resseq'] for r in contacts['amlodipine-Cav1.1']['contacts_le_5A']} | {r['resseq'] for r in contacts['BayK8644-Cav1.1']['contacts_le_5A']})
out['rabbit_nif_vs_apo']=compare('6JP5','A',rabunion,'5GJV','A',rabunion,'rabbit Cav1.1 nifedipine vs apo, union DHP pocket')
out['rabbit_nif_vs_amlodipine']=compare('6JP5','A',rabunion,'7JPX','A',rabunion,'rabbit Cav1.1 nifedipine vs amlodipine, union DHP pocket')
out['rabbit_nif_vs_bayk']=compare('6JP5','A',rabunion,'6JP8','A',rabunion,'rabbit Cav1.1 nifedipine vs Bay K8644, union DHP pocket')
# ligand centroid distances after pocket alignment
pairs=[('6JP5','C5U','8HMB','A1AC8',out['nif4_vs_ben4'],'nifedipine vs benidipine'),('6JP5','C5U','7JPX','6UB',out['rabbit_nif_vs_amlodipine'],'nifedipine vs amlodipine'),('6JP5','C5U','6JP8','C8U',out['rabbit_nif_vs_bayk'],'nifedipine vs Bay K8644')]
for s1,l1,s2,l2,al,label in pairs:
 def ligcent(sid,comp):
  m=parser.get_structure(sid,root+sid+'.cif')[0]
  for ch in m:
   for r in ch:
    if r.id[0]!=' ' and r.resname==comp:
     return np.mean([a.coord for a in r.get_atoms() if a.element!='H'],axis=0)
 p=ligcent(s1,l1); q=ligcent(s2,l2); R=np.array(al['R']); pt=(p-al['t1'])@R.T+al['t2']
 d=float(np.linalg.norm(pt-q)); print(label,'centroid distance after pocket alignment',round(d,3)); out[label+'_centroid_distance']=d
json.dump(out,open('/app/analysis/results/binding_pocket_comparisons.json','w'),indent=1)
