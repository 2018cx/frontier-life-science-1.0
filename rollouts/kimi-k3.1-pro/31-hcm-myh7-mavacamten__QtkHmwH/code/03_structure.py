#!/usr/bin/env python3
from pathlib import Path
import json
from collections import Counter
import numpy as np
import pandas as pd
import gemmi
from Bio import Align
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

ROOT=Path(__file__).resolve().parents[1]
RAW=ROOT/'data'/'raw'
TABLES=ROOT/'analysis'/'tables'
TABLES.mkdir(exist_ok=True)

# Identity from raw chemical files, not curated mechanism records.
a=Chem.RemoveHs(Chem.MolFromMolFile(str(RAW/'mavacamten.sdf')))
b=Chem.RemoveHs(Chem.MolFromMolFile(str(RAW/'XB2_ideal.sdf')))
print('mavacamten formula',rdMolDescriptors.CalcMolFormula(a),'XB2 formula',rdMolDescriptors.CalcMolFormula(b))
print('mavacamten InChIKey',Chem.MolToInchiKey(a),'XB2 InChIKey',Chem.MolToInchiKey(b))
assert Chem.MolToSmiles(a)==Chem.MolToSmiles(b)
print('mavacamten-XB2 isomeric SMILES match',Chem.MolToSmiles(a)==Chem.MolToSmiles(b))

human=json.loads((RAW/'P12883_uniprot.json').read_text())['sequence']['value']
bovine=json.loads((RAW/'Q9BE39_uniprot.json').read_text())['sequence']['value']
aligner=Align.PairwiseAligner();aligner.mode='global';aligner.open_gap_score=-8;aligner.extend_gap_score=-0.5
alignment=aligner.align(human,bovine)[0]
print('human-bovine pairwise score',alignment.score)
al=alignment.aligned
human_map={};bovine_map={};identical=0;length=0
for (hs,he),(bs,be) in zip(*al):
 for i in range(he-hs):
  hp,bp=hs+i+1,bs+i+1;length+=1
  human_map[bp]=hp
  if human[hp-1]==bovine[bp-1]:identical+=1
print('aligned human bovine identity',identical/length,'aligned residues',length)

rows=[];proteins={}
for pdb in ['8QYR','8QYP','8QYQ','9GZ1','9GZ2']:
 st=gemmi.read_structure(str(RAW/(pdb+'.cif')))
 proteins[pdb]=st
 ligands=[]
 for ch in st[0]:
  for lig in ch:
   if lig.name=='XB2':
    ligands.append((ch.name,lig))
 print(pdb,'ligand count',len(ligands),'protein chains',[c.name for c in st[0]])
 for ligchain,lig in ligands:
  contacts=[]
  for chain in st[0]:
   if chain.name not in ['A','B']:continue
   for residue in chain:
    if residue.name in ['XB2','HOH'] or len(residue)==0:continue
    distance=min(atom.pos.dist(la.pos) for atom in residue for la in lig)
    if distance<=6:
     pairs=[(atom,la,atom.pos.dist(la.pos)) for atom in residue for la in lig]
     atom,la,d=min(pairs,key=lambda x:x[2])
     contacts.append({'pdb':pdb,'ligand_chain':ligchain,'protein_chain':chain.name,'residue':residue.name,'position':residue.seqid.num,'nearest_any_atom_distance':round(d,3),'protein_atom':atom.name,'ligand_atom':la.name,'human_position':human_map.get(residue.seqid.num) if pdb in ['8QYR','8QYQ'] else residue.seqid.num,'human_residue':human[human_map[residue.seqid.num]-1] if pdb in ['8QYR','8QYQ'] and human_map.get(residue.seqid.num) else residue.name,'one_letter':gemmi.find_tabulated_residue(residue.name).one_letter_code})
  print(pdb,ligchain,'contacts <=4.5A',[(r['residue'],r['position'],r['nearest_any_atom_distance']) for r in contacts if r['nearest_any_atom_distance']<=4.5])
  rows.extend(contacts)
frame = pd.DataFrame(rows).drop_duplicates(subset=['pdb','ligand_chain','protein_chain','position'])
frame.to_csv(TABLES/'mavacamten_pdb_contacts.csv',index=False)
recurring=frame[frame.nearest_any_atom_distance<=4.5].groupby('position').agg(deposits=('pdb',lambda s:sorted(set(s))),residue=('one_letter','first'),human_position=('human_position','first'),human_residue=('human_residue','first'))
print('recurrent contact positions',recurring.to_string())
recurring.to_csv(TABLES/'mavacamten_contact_positions.csv')
for pdb in ['8QYR','8QYQ','9GZ1']:
 contacts=frame[(frame.pdb==pdb)&(frame.nearest_any_atom_distance<=6)].copy()
 if pdb in ['8QYR','8QYQ']:
  contacts['same_as_human']=[bovine[int(pos)-1]==human[int(hp)-1] for pos,hp in zip(contacts.position,contacts.human_position)]
  print(pdb,'contact loci',len(contacts),'same human/bovine',contacts.same_as_human.sum())
 else:
  print(pdb,'human PDB contact loci',len(contacts))

def ca_positions(st):
 return {r.seqid.num:[at for at in r if at.name=='CA'][0].pos
         for ch in st[0] if ch.name in ['A','B']
         for r in ch if any(at.name=='CA' for at in r)}

def kabsch(a,d):
 u,sv,vt=np.linalg.svd((d-d.mean(0)).T@(a-a.mean(0)))
 rotation=u@vt
 if np.linalg.det(rotation)<0:u[:,-1]*=-1;rotation=u@vt
 shift=a.mean(0)-d.mean(0)@rotation
 return d@rotation+shift,rotation,shift
for apo_name,drug_name in [('8QYP','8QYR'),('8QYP','8QYQ')]:
 apo_ca=ca_positions(proteins[apo_name]);drug_ca=ca_positions(proteins[drug_name])
 common=sorted(set(apo_ca)&set(drug_ca))
 a=np.array([[apo_ca[k].x,apo_ca[k].y,apo_ca[k].z] for k in common]);d=np.array([[drug_ca[k].x,drug_ca[k].y,drug_ca[k].z] for k in common])
 fitted,rotation,shift=kabsch(a,d)
 dist=np.linalg.norm(fitted-a,axis=1)
 print('apo drug C-alpha fit',apo_name,drug_name,'n',len(a),'RMSD',np.sqrt(np.mean(dist**2)),'median',np.median(dist),'p90',np.quantile(dist,.9))
 pocket_ids=sorted(set(frame[(frame.pdb==drug_name)&(frame.nearest_any_atom_distance<=4.5)].position))
 print('contact-C-alpha displacements',[(i,round(float(dist[common.index(i)]),3)) for i in pocket_ids if i in common])
 regions={'N-terminal_(1-76)':range(1,77),'upper_50kDa_(160-320)':range(160,321),'converter_(701-780)':range(701,781),'switch_II_(666-675)':range(666,676)}
 centroids={}
 for name,rr in regions.items():
  idx=np.array([i in rr for i in common]);centroids[name]=(a[idx].mean(0),fitted[idx].mean(0))
 for r1,r2 in [('N-terminal_(1-76)','converter_(701-780)'),('upper_50kDa_(160-320)','converter_(701-780)'),('switch_II_(666-675)','converter_(701-780)')]:
  print('center distance',r1,r2,'apo',np.linalg.norm(centroids[r1][0]-centroids[r2][0]),'drug',np.linalg.norm(centroids[r1][1]-centroids[r2][1]))
for pdb in ['8QYR','8QYQ','9GZ1']:
 st=proteins[pdb]
 for ch in st[0]:
  lig=[r for r in ch if r.name=='XB2'];adp=[r for r in ch if r.name=='ADP']
  if lig and adp:
   c=np.array([np.mean([[a.pos.x,a.pos.y,a.pos.z] for a in lig[0]],axis=0),np.mean([[a.pos.x,a.pos.y,a.pos.z] for a in adp[0]],axis=0)])
   print('MAV-ADP centroid distance',pdb,ch.name,np.linalg.norm(c[0]-c[1]))
