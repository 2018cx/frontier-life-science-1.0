"""Structural comparison of the TYK2 JH2 ligand pocket with JAK1/JAK2 JH2 coordinates.
Uses UniProt-to-UniProt alignment to map corresponding residues, then maps to PDB numbering.
This is a geometry/sequence comparison, not a binding assay."""
import os
import numpy as np,pandas as pd
from Bio.PDB import PDBParser
from Bio import SeqIO
from Bio.Align import PairwiseAligner
OUT='/app/analysis/tables';os.makedirs(OUT,exist_ok=True)
parser=PDBParser(QUIET=True)
AA3={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}
seqs={a:str(SeqIO.read(f'/app/data/raw/{a}.fasta','fasta').seq) for a in ['P29597','P23458','O60674']}
aligner=PairwiseAligner();aligner.mode='global';aligner.match_score=2;aligner.mismatch_score=-1;aligner.open_gap_score=-5;aligner.extend_gap_score=-1
def map_pdb_to_uni(acc,uni,chain='A'):
 s=parser.get_structure(acc,f'/app/data/raw/pdb/{acc}.pdb');c=s[0][chain];res=[r for r in c if r.id[0]==' ' and r.resname in AA3];seq=''.join(AA3[r.resname] for r in res)
 a=aligner.align(seqs[uni],seq)[0];mp={}
 for (us,ue),(ps,pe) in zip(*a.aligned):
  for i in range(ue-us):mp[res[ps+i].id[1]]=us+i+1
 return c,res,mp
def uni_map(a,b):
 al=aligner.align(seqs[a],seqs[b])[0];mp={}
 for (as_,ae),(bs,be) in zip(*al.aligned):
  for i in range(ae-as_):mp[as_+i+1]=bs+i+1
 return mp
cT,resT,mpT=map_pdb_to_uni('6NZP','P29597');lig=[r for r in cT if r.resname=='LB7'][0];ligxyz=np.array([a.coord for a in lig.get_atoms() if a.element!='H'])
contacts=pd.read_csv(OUT+'/pdb_contact_residues.csv');pos=sorted(set(contacts[(contacts.pdb=='6NZP')&(contacts.chain=='A')].protein_resnum))
rows=[]
for acc,uni in [('4L00','P23458'),('7F7W','O60674')]:
 c,res,mp=map_pdb_to_uni(acc,uni);rev={v:k for k,v in mp.items()};u=uni_map('P29597',uni)
 def get_res(rnum):return next((r for r in res if r.id[1]==rnum),None)
 def get_t(rnum):return next((r for r in resT if r.id[1]==rnum),None)
 # pairs by corresponding UniProt positions
 pairs=[]
 for tp,tpos in mpT.items():
  jp=u.get(tpos);jr=rev.get(jp)
  if jr is None:continue
  rt=get_t(tp);rj=get_res(jr)
  if rt is None or rj is None or 'CA' not in rt or 'CA' not in rj:continue
  pairs.append((tpos,tp,jp,jr,rt['CA'].coord,rj['CA'].coord))
 def kabsch(P,Q):
  pc=P.mean(0);qc=Q.mean(0);P0=P-pc;Q0=Q-qc;U,S,Vt=np.linalg.svd(P0.T@Q0);R=U@Vt
  if np.linalg.det(R)<0:Vt[-1]*=-1;R=U@Vt
  return R,pc,qc
 for label,sel in [('all_common',pairs),('pocket_contacts',[x for x in pairs if x[0] in pos])]:
  if len(sel)<3:continue
  P=np.array([x[4] for x in sel]);Q=np.array([x[5] for x in sel]);R,pc,qc=kabsch(P,Q);Pfit=(P-pc)@R+qc;rmsd=float(np.sqrt(np.mean(((Pfit-Q)**2).sum(1))))
  Lfit=(ligxyz-pc)@R+qc;atoms=[a for r in res for a in r.get_atoms() if a.element!='H'];A=np.array([a.coord for a in atoms]);D=np.sqrt(((Lfit[:,None,:]-A[None,:,:])**2).sum(2));
  rows.append({'comparison':acc,'protein':uni,'alignment':label,'n_ca':len(sel),'ca_rmsd_A':rmsd,'ligand_min_distance_A':float(D.min()),'ligand_atom_pairs_lt2A':int((D<2.0).sum()),'ligand_atom_pairs_lt4A':int((D<4.0).sum())})
 for p in pos:
  jp=u.get(p);jr=rev.get(jp);tp=next((k for k,v in mpT.items() if v==p),None);rt=get_t(tp) if tp is not None else None;rj=get_res(jr) if jr is not None else None
  rows.append({'comparison':acc,'protein':uni,'alignment':'pocket_residue','TYK2_pos':p,'TYK2_aa':seqs['P29597'][p-1],'comparison_pos':jp,'comparison_aa':seqs[uni][jp-1] if jp else None,'pdb_TYK2_res':tp,'pdb_comparison_res':jr,'pdb_TYK2_aa':AA3.get(rt.resname) if rt else None,'pdb_comparison_aa':AA3.get(rj.resname) if rj else None})
r=pd.DataFrame(rows);r.to_csv(OUT+'/jak_pocket_structural_comparison.csv',index=False);print(r.to_string(index=False))
