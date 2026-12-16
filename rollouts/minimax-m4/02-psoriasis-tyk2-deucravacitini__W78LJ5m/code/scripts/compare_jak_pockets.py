#!/usr/bin/env python3
"""Compare the deucravacitinib-contacting TYK2 JH2 pocket with JAK1/2/3.

JAK1/JAK2 use experimental pseudokinase structures (4L00/4FVP); JAK3 uses
AlphaFold v6 because no experimental JH2 structure was found. This is a
structural compatibility analysis, not a binding measurement.
"""
import json, numpy as np
from Bio.PDB import PDBParser
from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.Data.IUPACData import protein_letters_3to1

T=PDBParser(QUIET=True)
ty=T.get_structure('ty','/app/analysis/data/6NZP.pdb')[0]
contacts=json.load(open('/app/analysis/results/6NZP_contacts.json'))
contact_ids=contacts['contact_residue_union']
# sidechain-contact flag from either 6NZP copy
side={i:False for i in contact_ids}; min_side={i:99.0 for i in contact_ids}
for cid in ['A','B']:
 ch=ty[cid]; lig=next(r for r in ch if r.resname=='LB7')
 for i in contact_ids:
  res=next(r for r in ch if r.id[0]==' ' and r.id[1]==i)
  for a in res:
   if a.element=='H' or a.get_name() in ('N','CA','C','O'): continue
   for b in lig:
    if b.element=='H': continue
    d=float(np.linalg.norm(a.coord-b.coord))
    if d<4: side[i]=True
    min_side[i]=min(min_side[i],d)

def seq_from_structure(chain,start,end):
 return ''.join(protein_letters_3to1[r.resname.capitalize()] for r in chain if r.id[0]==' ' and start<=r.id[1]<=end)
def uniprot_seq(acc):
 return json.load(open(f'/app/analysis/raw/uniprot_{acc}.json'))['sequence']['value']
tyseq=uniprot_seq('P29597')[574:869]  # residues 575-869
aligner=PairwiseAligner(); aligner.mode='global'; aligner.substitution_matrix=substitution_matrices.load('BLOSUM62'); aligner.open_gap_score=-10; aligner.extend_gap_score=-0.5

def map_positions(target_seq,target_offset,query_seq,query_offset,positions):
 al=aligner.align(target_seq,query_seq)[0]
 t2q={}
 for (ts,te),(qs,qe) in zip(*al.aligned):
  for k in range(te-ts): t2q[target_offset+ts+k]=query_offset+qs+k
 return t2q,al.score

def kabsch(P,Q):
 pc=P.mean(0);qc=Q.mean(0);H=(P-pc).T@(Q-qc);U,S,Vt=np.linalg.svd(H);D=np.eye(3)
 if np.linalg.det(Vt.T@U.T)<0:D[-1,-1]=-1
 R=Vt.T@D@U.T;t=qc-R@pc
 return R,t,float(np.sqrt(np.mean(np.sum(((P@R.T+t)-Q)**2,axis=1))))

# TYK2 reference coordinates and ligand
tyA=ty['A']; tyca={r.id[1]:r['CA'].coord for r in tyA if r.id[0]==' ' and 'CA' in r}
lig=next(r for r in tyA if r.resname=='LB7'); ligxyz=np.array([a.coord for a in lig if a.element!='H'])
specs={
 'JAK1':{'acc':'P23458','pdb':'/app/analysis/data/4L00.pdb','chain':'A','start':564,'end':850,'source':'experimental 4L00'},
 'JAK2':{'acc':'O60674','pdb':'/app/analysis/data/4FVP.pdb','chain':'A','start':536,'end':809,'source':'experimental 4FVP'},
 'JAK3':{'acc':'P52333','pdb':'/app/analysis/data/AF_P52333.pdb','chain':'A','start':513,'end':781,'source':'AlphaFold v6'},
}
out={'tyk2_contact_residues':[],'jaks':{}}
for i in contact_ids:
 r=next(x for x in tyA if x.id[0]==' ' and x.id[1]==i)
 out['tyk2_contact_residues'].append({'position':i,'residue':protein_letters_3to1[r.resname.capitalize()]+str(i),'sidechain_contact_4A':side[i],'min_sidechain_distance_A':None if min_side[i]>50 else min_side[i]})
for name,s in specs.items():
 qseq=uniprot_seq(s['acc'])[s['start']-1:s['end']]
 mp,score=map_positions(tyseq,575,qseq,s['start'],contact_ids)
 st=T.get_structure(name,s['pdb'])[0]; ch=st[s['chain']]
 # Map PDB residue numbers to UniProt positions by aligning the observed
 # coordinate sequence to the UniProt domain; author numbering is not assumed.
 obs=[r for r in ch if r.id[0]==' ' and 'CA' in r]
 obsseq=''.join(protein_letters_3to1[r.resname.capitalize()] for r in obs)
 p2u={}
 pal=aligner.align(obsseq,qseq)[0]
 for (os_,oe),(us,ue) in zip(*pal.aligned):
  for k in range(oe-os_): p2u[obs[os_+k].id[1]]=s['start']+us+k
 qca={p2u[r.id[1]]:r['CA'].coord for r in obs if r.id[1] in p2u}
 u2p={v:k for k,v in p2u.items()}
 pairs=[(i,mp[i]) for i in contact_ids if i in mp and mp[i] in qca]
 # use all aligned CA pairs for superposition, not only contacts
 al=aligner.align(tyseq,qseq)[0]; allpairs=[]
 for (ts,te),(qs,qe) in zip(*al.aligned):
  for k in range(te-ts):
   ti=575+ts+k; qi=s['start']+qs+k
   if ti in tyca and qi in qca: allpairs.append((ti,qi))
 P=np.array([qca[q] for t,q in allpairs]);Q=np.array([tyca[t] for t,q in allpairs]);R,t,rmsd=kabsch(P,Q)
 lx=ligxyz@R.T+t
 prot=[]
 for r in ch:
  if r.id[0]!=' ':continue
  for a in r:
   if a.element!='H':prot.append((a.coord,r.id[1],a.get_name()))
 pc=np.array([x[0] for x in prot]);d=np.sqrt(((lx[:,None,:]-pc[None,:,:])**2).sum(2));mind=d.min(1)
 contact_rows=[]
 for i in contact_ids:
  q=mp.get(i); aa=None; plddt=None
  if q is not None:
   aa=uniprot_seq(s['acc'])[q-1] if q is not None else None
   rr=next((r for r in ch if r.id[0]==' ' and r.id[1]==u2p.get(q)),None)
   if rr and name=='JAK3': plddt=float(np.mean([a.bfactor for a in rr if a.element!='H']))
  contact_rows.append({'tyk2_position':i,'tyk2_aa':next(x['residue'] for x in out['tyk2_contact_residues'] if x['position']==i)[0],
                       'sidechain_contact_4A':side[i],'aligned_position':q,'aligned_aa':aa,'same':aa==next(x['residue'] for x in out['tyk2_contact_residues'] if x['position']==i)[0] if aa else None,
                       'alphafold_plddt':plddt})
 side_rows=[r for r in contact_rows if r['sidechain_contact_4A']]
 out['jaks'][name]={'source':s['source'],'alignment_score':float(score),'aligned_CA_pairs':len(allpairs),'protein_CA_rmsd_A':rmsd,
  'mapped_contact_residues':len([r for r in contact_rows if r['aligned_aa']]),'contact_residue_identity':sum(bool(r['same']) for r in contact_rows if r['same'] is not None),
  'sidechain_contact_residues':len(side_rows),'sidechain_contact_identity':sum(bool(r['same']) for r in side_rows if r['same'] is not None),
  'ligand_transfer':{'min_protein_ligand_distance_A':float(mind.min()),'ligand_atoms_lt_2p0A':int((mind<2.0).sum()),'ligand_atoms_lt_2p5A':int((mind<2.5).sum()),'ligand_heavy_atoms':len(mind),
                     'median_min_distance_A':float(np.median(mind))},
  'contacts':contact_rows}
json.dump(out,open('/app/analysis/results/jak_pocket_comparison.json','w'),indent=1,default=lambda o: o.item() if hasattr(o,'item') else str(o))
print(json.dumps(out,indent=1,default=lambda o: o.item() if hasattr(o,'item') else str(o)))
