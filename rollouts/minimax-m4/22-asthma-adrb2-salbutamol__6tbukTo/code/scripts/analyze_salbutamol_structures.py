#!/usr/bin/env python3
"""Contact and pose analysis of salbutamol-bound ADRB2/ADRB1 structures."""
import sys, json
import numpy as np, pandas as pd
from Bio.PDB import MMCIFParser
from Bio import SeqIO
from Bio.Align import PairwiseAligner, substitution_matrices

structures={
 '7DHI':{'receptor_chains':['R'],'ligand':'68H','reference':'ADRB2'},
 '2Y04':{'receptor_chains':['A','B'],'ligand':'68H','reference':'ADRB1'},
 '6H7M':{'receptor_chains':['A','B'],'ligand':'68H','reference':'ADRB1'},
}
refs={}
for acc,name in [('P07550','ADRB2'),('P08588','ADRB1')]:
 rec=next(SeqIO.parse(f'analysis/raw/uniprot_{acc}.fasta','fasta')); refs[name]=str(rec.seq)
aligner=PairwiseAligner(); aligner.mode='global'; aligner.substitution_matrix=substitution_matrices.load('BLOSUM62'); aligner.open_gap_score=-10; aligner.extend_gap_score=-0.5
THREE={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}
def residue_seq(chain):
 out=[]
 for res in chain:
  if res.id[0]==' ' and res.resname in THREE:
   out.append((res,THREE[res.resname]))
 return out
def map_to_ref(pdb_residues,refseq):
 seq=''.join(aa for _,aa in pdb_residues)
 al=aligner.align(refseq,seq)[0]
 mapping={}
 for (a0,a1),(b0,b1) in zip(*al.aligned):
  for i,j in zip(range(a0,a1),range(b0,b1)):
   mapping[pdb_residues[j][0].id]=i+1
 return mapping,al.score
parser=MMCIFParser(QUIET=True)
contact_rows=[]; copy_data={}
for pid,cfg in structures.items():
 model=parser.get_structure(pid,f'analysis/raw/{pid}.cif')[0]
 for chain_id in cfg['receptor_chains']:
  chain=model[chain_id]
  ligs=[r for r in chain if r.resname==cfg['ligand']]
  if not ligs: continue
  lig=ligs[0]
  residues=residue_seq(chain)
  mapping,score=map_to_ref(residues,refs['ADRB2'])
  ligand_atoms=[a for a in lig.get_atoms() if a.element!='H']
  rows=[]; atom_pairs=[]
  for res,aa in residues:
   ratoms=[a for a in res.get_atoms() if a.element!='H']
   dists=[]
   for la in ligand_atoms:
    for ra in ratoms:
     d=np.linalg.norm(la.coord-ra.coord)
     if d<=4.0: atom_pairs.append((la.name,ra.name,d))
     dists.append(d)
   min_d=min(dists) if dists else np.inf
   if min_d<=4.0:
    refpos=mapping.get(res.id)
    rows.append({'pdb':pid,'receptor_chain':chain_id,'ligand_chain':chain_id,'ligand_residue':f'{lig.resname}{lig.id[1]}',
                 'pdb_residue':f'{res.resname}{res.id[1]}','pdb_aa':aa,'adrb2_reference_position':refpos,
                 'min_distance_A':min_d,'atom_pairs_le_4A':sum(1 for x in atom_pairs if x[1] in [a.name for a in ratoms])})
  contact_rows.extend(rows)
  copy_data[(pid,chain_id)]={'ligand':lig,'receptor_residues':residues,'mapping':mapping,'contacts':rows}
contacts=pd.DataFrame(contact_rows)
contacts.to_csv('analysis/results/salbutamol_structure_contacts.csv',index=False)
print('Contact residues within 4.0 A (heavy atoms):')
for (pid,ch),g in contacts.groupby(['pdb','receptor_chain']):
 print('\n',pid,ch,'n',len(g),'reference positions',','.join(str(int(x)) for x in g.adrb2_reference_position.dropna().astype(int)))
 print(g[['pdb_residue','pdb_aa','adrb2_reference_position','min_distance_A','atom_pairs_le_4A']].sort_values('adrb2_reference_position').to_string(index=False))
# Compare pocket positions to human ADRB1 sequence via ADRB2-reference mapping.
al=aligner.align(refs['ADRB2'],refs['ADRB1'])[0]
adrb2_to_adrb1={}
for (a0,a1),(b0,b1) in zip(*al.aligned):
 for i,j in zip(range(a0,a1),range(b0,b1)): adrb2_to_adrb1[i+1]=refs['ADRB1'][j]
pos=sorted(set(contacts.adrb2_reference_position.dropna().astype(int)))
comp=[]
for p in pos:
 row={'adrb2_position':p,'human_ADRB2':refs['ADRB2'][p-1],'human_ADRB1':adrb2_to_adrb1.get(p)}
 for (pid,ch),d in copy_data.items():
  hit=[r for r in d['contacts'] if r['adrb2_reference_position']==p]
  row[f'{pid}_{ch}_pdb']=hit[0]['pdb_residue'] if hit else ''
 comp.append(row)
comp=pd.DataFrame(comp);comp.to_csv('analysis/results/salbutamol_pocket_comparison.csv',index=False)
print('\nPocket comparison mapped to human ADRB2 positions:')
print(comp.to_string(index=False))
# Kabsch-align each ADRB1 receptor copy to 7DHI using shared pocket C-alpha atoms, then compare ligand pose.
def kabsch(P,Q):
 # transform P onto Q
 pc=P.mean(0);qc=Q.mean(0);X=P-pc;Y=Q-qc
 H=X.T@Y;U,S,Vt=np.linalg.svd(H);D=np.sign(np.linalg.det(Vt.T@U.T));R=Vt.T@np.diag([1,1,D])@U.T
 return R,pc,qc
base=copy_data[('7DHI','R')]
base_by_pos={r['adrb2_reference_position']:r for r in base['contacts']}
base_residue_by_label={f'{res.resname}{res.id[1]}':res for res,_ in base['receptor_residues']}
def ligand_atom_dict(lig): return {a.name:a.coord.copy() for a in lig.get_atoms() if a.element!='H'}
base_lig=ligand_atom_dict(base['ligand'])
pose_rows=[]
for key,d in copy_data.items():
 if key==('7DHI','R'): continue
 P=[];Q=[]
 for r in d['contacts']:
  p=r['adrb2_reference_position']
  if p in base_by_pos:
   rb=base_residue_by_label[base_by_pos[p]['pdb_residue']]
   rd=next(res for res,_ in d['receptor_residues'] if f'{res.resname}{res.id[1]}'==r['pdb_residue'])
   if 'CA' in rb and 'CA' in rd:
    P.append(rd['CA'].coord);Q.append(rb['CA'].coord)
 P=np.array(P);Q=np.array(Q);R,pc,qc=kabsch(P,Q)
 receptor_rmsd=np.sqrt(np.mean(np.sum(((P-pc)@R.T+qc-Q)**2,axis=1)))
 ld=ligand_atom_dict(d['ligand']); common=sorted(set(ld)&set(base_lig)); Lt=np.array([ld[n] for n in common]);Lb=np.array([base_lig[n] for n in common]);Lt=(Lt-pc)@R.T+qc
 lig_rmsd=np.sqrt(np.mean(np.sum((Lt-Lb)**2,axis=1)))
 pose_rows.append({'structure':key[0],'chain':key[1],'n_shared_pocket_CA':len(P),'pocket_CA_RMSD_A':receptor_rmsd,'ligand_heavy_atom_RMSD_A':lig_rmsd,'n_ligand_atoms':len(common)})
pose=pd.DataFrame(pose_rows);pose.to_csv('analysis/results/salbutamol_pose_comparison.csv',index=False)
print('\nADRB1 pose comparison after pocket-C-alpha alignment to 7DHI:')
print(pose.to_string(index=False))
