#!/usr/bin/env python3
import csv,math
import numpy as np
from Bio.PDB import PDBParser
from Bio.Align import PairwiseAligner

AA_STANDARD={'ALA','ARG','ASN','ASP','CYS','GLN','GLU','GLY','HIS','ILE','LEU','LYS','MET','PHE','PRO','SER','THR','TRP','TYR','VAL'}
parser=PDBParser(QUIET=True)

def load(pid,chain_id,ligid=None):
 s=parser.get_structure(pid,f'rcsb/pdb/{pid}.pdb'); model=next(s.get_models()); ch=model[chain_id]
 ca={r.id[1]:a.coord for r in ch if r.resname in AA_STANDARD and r.id[0]==' ' for a in r if a.name=='CA' and a.get_altloc() in (' ','A')}
 lig=None
 for r in ch:
  if r.resname=='E4Z' and (ligid is None or r.id[1]==ligid):
   lig={a.get_name().strip():a.coord for a in r if a.element!='H' and a.get_altloc() in (' ','A')}
   break
 return ca,lig

def kabsch(P,Q):
 # transform P onto Q
 Pc=P.mean(0);Qc=Q.mean(0);X=P-Pc;Y=Q-Qc
 H=X.T@Y;U,S,Vt=np.linalg.svd(H);d=np.sign(np.linalg.det(Vt.T@U.T));D=np.diag([1,1,d]);R=Vt.T@D@U.T
 t=Qc-R@Pc
 return R,t

def rmsd(P,Q):return float(np.sqrt(((P-Q)**2).sum(1).mean()))
def align_by_residues(ref_ca,ca):
 keys=sorted(set(ref_ca)&set(ca));P=np.array([ca[k] for k in keys]);Q=np.array([ref_ca[k] for k in keys]);R,t=kabsch(P,Q);return R,t,keys,rmsd(P@R.T+t,Q)

def align_by_map(ref_ca,ca,mapab):
 keys=[(a,b) for a,b in mapab if a in ref_ca and b in ca];P=np.array([ca[b] for b in [x[1] for x in keys]]);Q=np.array([ref_ca[a] for a in [x[0] for x in keys]]);R,t=kabsch(P,Q);return R,t,keys,rmsd(P@R.T+t,Q)

refA_ca,refA_lig=load('6FS6','A',903)
refB_ca,refB_lig=load('6FS8','A',201)
jobs=[('6FS6','A',903),('6FS6','B',903),('6FS6','C',903),('6FS6','D',903),('6FS6','E',903),('6FS6','F',903),('6FS7','A',903),('6FS7','B',903),('6FS7','C',903),('6FS7','D',903),('6FS7','E',903),('6FS7','F',903),('7K0W','A',201),('7KAF','A',201),('7KBC','A',201),('8T5V','A',303),('8T5W','A',303)]
rows=[]
for pid,ch,ligid in jobs:
 ca,lig=load(pid,ch,ligid);R,t,keys,ca_rms=align_by_residues(refA_ca,ca)
 names=sorted(set(refA_lig)&set(lig));P=np.array([lig[n] for n in names])@R.T+t;Q=np.array([refA_lig[n] for n in names]);rows.append(dict(reference='6FS6_A',pdb=pid,chain=ch,n_ca=len(keys),ca_rmsd_A=ca_rms,n_ligand_atoms=len(names),ligand_rmsd_A=rmsd(P,Q)))
for pid,ch,ligid in [('6FS8','A',201),('6FS8','B',201),('6FS9','A',203)]:
 ca,lig=load(pid,ch,ligid);R,t,keys,ca_rms=align_by_residues(refB_ca,ca)
 names=sorted(set(refB_lig)&set(lig));P=np.array([lig[n] for n in names])@R.T+t;Q=np.array([refB_lig[n] for n in names]);rows.append(dict(reference='6FS8_A',pdb=pid,chain=ch,n_ca=len(keys),ca_rmsd_A=ca_rms,n_ligand_atoms=len(names),ligand_rmsd_A=rmsd(P,Q)))
# cross-type mapping from full reference sequences
def fasta(p):return ''.join(x.strip() for x in open(p) if not x.startswith('>'))
seqA=fasta('uniprot/C3W5S0.fasta');seqB=fasta('uniprot/Q5V8Z9.fasta')
al=PairwiseAligner();al.mode='global';al.match_score=2;al.mismatch_score=-1;al.open_gap_score=-5;al.extend_gap_score=-1
c=al.align(seqA,seqB)[0].coordinates;mp=[]
for i in range(c.shape[1]-1):
 a0,a1=int(c[0,i]),int(c[0,i+1]);b0,b1=int(c[1,i]),int(c[1,i+1])
 if a1>a0 and b1>b0:
  for k in range(min(a1-a0,b1-b0)):mp.append((a0+k+1,b0+k+1))
caB,ligB=load('6FS8','A',201);R,t,keys,ca_rms=align_by_map(refA_ca,caB,mp)
names=sorted(set(refA_lig)&set(ligB));P=np.array([ligB[n] for n in names])@R.T+t;Q=np.array([refA_lig[n] for n in names])
rows.append(dict(reference='6FS6_A',pdb='6FS8',chain='A',n_ca=len(keys),ca_rmsd_A=ca_rms,n_ligand_atoms=len(names),ligand_rmsd_A=rmsd(P,Q)))
with open('structure_rmsd.tsv','w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
for r in rows:print(r)
