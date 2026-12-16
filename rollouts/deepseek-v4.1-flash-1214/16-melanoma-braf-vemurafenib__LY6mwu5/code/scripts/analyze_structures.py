import gzip,xml.etree.ElementTree as ET
import numpy as np
from Bio.PDB import MMCIFParser
from Bio.PDB.Polypeptide import protein_letters_3to1

def kabsch(P,Q):
 # transform Q onto P (rows=N)
 pc=P.mean(0);qc=Q.mean(0);H=(Q-qc).T@(P-pc);U,S,Vt=np.linalg.svd(H);R=Vt.T@U.T
 if np.linalg.det(R)<0:Vt[-1]*=-1;R=Vt.T@U.T
 return (Q-qc)@R.T+pc

def get(pdb):
 s=MMCIFParser(QUIET=True).get_structure(pdb,f'/app/analysis/structures/{pdb}.cif')[0]
 ligs=[];prots=[]
 for ch in s:
  for r in ch:
   if r.resname=='032':ligs.append((ch.id,r))
   elif r.id[0]==' ':prots.append((ch.id,r))
 # choose first ligand and matching chain
 lc,lr=ligs[0]; prs=[r for c,r in prots if c==lc]
 lean=[a for a in lr.get_atoms() if a.element!='H']
 def atoms(r):return [a for a in r.get_atoms() if a.element!='H']
 contacts=[]
 for r in prs:
  if len(atoms(r))==0:continue
  d=np.linalg.norm(np.array([a.coord for a in lean])[:,None,:]-np.array([a.coord for a in atoms(r)])[None,:,:],axis=2).min()
  if d<=4.0:contacts.append((int(r.id[1]),r.resname,float(d)))
 root=ET.fromstring(gzip.open(f'/app/analysis/structures/{pdb.lower()}_validation.xml.gz','rb').read())
 v={e.attrib.get('chain'):e.attrib for e in root.iter() if e.attrib.get('resname')=='032' and e.attrib.get('chain')==lc}
 return s,lc,lr,prs,lean,contacts,list(root.iter())[1] if False else v

for p in ['3OG7','4RZV']:
 s,lc,lr,prs,lean,contacts,val=get(p)
 res={(c.id,int(r.id[1])):r for c in s for r in c}
 # report WT and mutant positions where present
 amino=[(i,protein_letters_3to1.get((res.get((lc,i)).resname if res.get((lc,i)) else ''),'?')) for i in [509,600]]
 print('STRUCTURE',p,'model chains',[c.id for c in s],'ligand chain',lc,'heavy atoms',len(lean),'contacts<=4A',len(contacts))
 print('residues 509,600',amino)
 print('validation',val)
 print('contact_residues', ' '.join(f'{aa}{i}:{d:.2f}' for i,aa,d in contacts))
 if p=='3OG7':mut=locals().copy()
 else:
  # Compare WT chain A to mutant chain A using pocket backbone common residues.
  wt_contacts={i for i,_,_ in contacts}; mut_contacts={i for i,_,_ in mut['contacts']}
  shared=sorted(wt_contacts & mut_contacts)
  def bb(prlist,nums):
   m={(int(r.id[1]),a.name):a.coord for r in prlist for a in r if a.name in ['N','CA','C','O']}
   return m
  a=bb(prs,shared);b=bb(mut['prs'],shared)
  keys=sorted(set(a)&set(b));P=np.array([a[k] for k in keys]);Q=np.array([b[k] for k in keys]);Qa=kabsch(P,Q)
  rms=np.sqrt(((Qa-P)**2).sum(1).mean())
  # transform mutant coordinates using same transform by recomputing full affine from function
  pc=P.mean(0);qc=Q.mean(0);H=(Q-qc).T@(P-pc);U,S,Vt=np.linalg.svd(H);R=Vt.T@U.T
  if np.linalg.det(R)<0:Vt[-1]*=-1;R=Vt.T@U.T
  mt={a.name:a.coord for a in mut['lean']};wt={a.name:a.coord for a in lean};names=sorted(set(mt)&set(wt))
  q=np.array([mt[x] for x in names]);t=(q-qc)@R.T+pc;lrms=np.sqrt(((t-np.array([wt[x] for x in names]))**2).sum(1).mean())
  print('COMPARISON WT4RZV vs V600E3OG7 chain A: shared pocket backbone residues',shared,'atoms',len(keys),'backbone RMSD',rms,'shared ligand atoms',len(names),'ligand RMSD after pocket alignment',lrms)
  print('contacts shared',len(wt_contacts&mut_contacts),'WT-only',sorted(wt_contacts-mut_contacts),'mutant-only',sorted(mut_contacts-wt_contacts))
