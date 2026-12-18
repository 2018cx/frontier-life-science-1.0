from Bio.PDB import MMCIFParser, Superimposer
from Bio.Align import PairwiseAligner, substitution_matrices

from pathlib import Path
import numpy as np, pandas as pd, json, requests, hashlib
raw=Path('/app/analysis/raw'); tables=Path('/app/analysis/tables')
pdb= MMCIFParser(QUIET=True)
struct={pdb.parse if False else id: pdb.get_structure(id,raw/(id+'.cif')) for id in ['8HEZ','7VSI','7YNJ','7YNK','7SL8','7SLA','7WMV','7YNI']}
model=struct['8HEZ'][0]; protein=model['A']; lig=next(r for r in protein if r.resname=='LE6')
# Declare elements, heavy-atom closest distances; H-bond candidates require donors/acceptors and <=3.5 A heavy atom gap.
don_acc={'O','N'}
rows=[]
for res in protein:
 if res.id[0]!=' ':continue
 for a in res:
  if a.element=='H':continue
  for b in lig:
   rows.append({'residue':res.id[1],'SGLT2_aa':res.resname,'protein_atom':a.name,'protein_element':a.element,'ligand_atom':b.name,'ligand_element':b.element,'distance_A':np.linalg.norm(a.coord-b.coord)})
contacts=pd.DataFrame(rows)
contacts['within_4']=(contacts.distance_A<=4)
contacts['within_3_5']=(contacts.distance_A<=3.5)
contacts['candidate_hbond']=(contacts.distance_A<=3.5)&contacts.protein_element.isin(don_acc)&contacts.ligand_element.isin(don_acc)
contacts.to_csv(tables/'8HEZ_all_atom_contacts.tsv',sep='\t',index=False)
contacts[contacts.within_4].sort_values('distance_A').to_csv(tables/'8HEZ_contacts_le4A.tsv',sep='\t',index=False)
contacts[contacts.candidate_hbond].sort_values('distance_A').to_csv(tables/'8HEZ_hbond_candidates.tsv',sep='\t',index=False)
sel=contacts[contacts.within_4].groupby(['residue','SGLT2_aa']).distance_A.min().reset_index().sort_values('residue')
sel.to_csv(tables/'8HEZ_contact_residues.tsv',sep='\t',index=False)
print('8HEZ ligand: LE6, chain A, residue 802; heavy atoms',len(lig))
print(sel.to_string(index=False))
print('Hydrogen-bond candidates (heavy atoms <=3.5 A):')
print(contacts[contacts.candidate_hbond][['residue','SGLT2_aa','protein_atom','ligand_atom','distance_A']].sort_values('distance_A').to_string(index=False))
print('No H atoms modelled:', all(a.element!='H' for a in lig))
# ligand-independent sodium localization: calculate a distinct Na2 site location from contacts
na=next(r for r in protein if r.resname=='NA')
for i in na:
 dist=np.linalg.norm(i.coord-lig.center_of_mass());print('Na-to-ligand-centroid',dist)
 for res in protein:
  if res.id[0]==' ': 
   for a in res:
    d=np.linalg.norm(i.coord-a.coord)
    if d<3.0:print('Na site atom',res.id[1],res.resname,a.name,d)
# Sequence map from full UniProt proteins and BLOSUM62 global alignment.
def fasta(id):return ''.join(l.strip() for l in open(raw/(id+'.fasta')) if not l.startswith('>'))
s2,s1=fasta('P31639'),fasta('P13866')
al=PairwiseAligner();al.mode='global';al.substitution_matrix=substitution_matrices.load('BLOSUM62');al.open_gap_score=-10;al.extend_gap_score=-.5
a=al.align(s2,s1)[0]
A,B=str(a[0]),str(a[1]);maps={};j=k=aligned=ident=0
for x,y in zip(A,B):
 if x!='-' and y!='-': maps[j]=k
 if x!='-':j+=1
 if y!='-':k+=1
 if x!='-' and y!='-':aligned+=1;ident+=(x==y)
maprows=[]
for row in sel.itertuples():
 i=row.residue-1; k=maps.get(i)
 maprows.append({'SGLT2_position':i+1,'SGLT2_aa':s2[i],'SGLT1_position':k+1 if k is not None else None,'SGLT1_aa':s1[k] if k is not None else None,'conserved':s1[k]==s2[i] if k is not None else False})
mapdf=pd.DataFrame(maprows);mapdf.to_csv(tables/'sglt1_vs_sglt2_contacts.tsv',sep='\t',index=False)
print('UniProt global alignment: identical/aligned',ident,aligned,ident/aligned)
print('Pocket-residue comparison:');print(mapdf.to_string(index=False));print('Conserved',mapdf.conserved.sum(),'/',len(mapdf))
# observed C-alpha alignment of atomic backbones. Avoid interpreting without specifying sequences, chains, mapped atoms.
def fit_transform(m,f):
 cm=m.mean(axis=0); cf=f.mean(axis=0)
 U,S,V=np.linalg.svd((m-cm).T@(f-cf))
 R=U@V
 if np.linalg.det(R)<0:
  U[:,-1]*=-1; R=U@V
 return R.T,cf-R.T@cm
def coords(chain):
 return {r.id[1]:r['CA'].coord for r in chain if r.id[0]==' ' and 'CA' in r}
common=[r+1 for r in maps.keys() if r+1 in d2 and maps[r]+1 in d1]
d2=coords(protein); d1=coords(struct['7YNI'][0]['A'])
common=[r+1 for r in maps.keys() if r+1 in d2 and maps[r]+1 in d1]
fixed=np.array([d2[p] for p in common]);mov=np.array([d1[maps[p-1]+1] for p in common])
mat,tran=fit_transform(mov,fixed);mov=np.array([mat@x+tran for x in mov]);rms=float(np.sqrt(((mov-fixed)**2).sum(axis=1).mean()))
print('7YNI SGLT1 C-alpha mapped alignment',len(common),'RMSD A',rms)
print('Single-chain internal structural comparison only; not measured selectivity or a dapagliflozin-SGLT1 interface.')
def state(id):
 c=struct[id][0]['A']; ci=coords(c); avail=[r for r in ci if r in d2 and 20<=r<=670]
 pairs=[r for r in avail if 'CA' in c[r] and 'CA' in protein[r]]
 f=np.array([d2[r] for r in pairs]);m=np.array([ci[r] for r in pairs])
 mat,tran=fit_transform(m,f);m=np.array([mat@x+tran for x in m])
 rms=float(np.sqrt(((m-f)**2).sum(axis=1).mean()))
 residdiff={'R'+str(r):float(np.linalg.norm(m[i]-f[i])) for i,r in enumerate(pairs)}
 mappedcoords={r:mat@ci[r]+tran for r in pairs}
 cds={r:float(np.linalg.norm(mappedcoords[r]-d2[r])) for r in sel.residue if r in mappedcoords}
 return {'PDB':id,'CA_pairs':len(pairs),'RMSD_A':rms,'contact_Ca_displacements_A':cds,'contact_Ca_mean_displacement_A':float(np.mean(list(cds.values())))}
print('independent-chain internal coordinate comparison; each PDB fit to 8HEZ; not an interface model')
for id in ['7VSI','7YNJ','7YNK']:print(state(id))
