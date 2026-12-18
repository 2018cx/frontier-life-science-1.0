"""Rigid-body all-CA Kabsch control; no docking or force-field relaxation."""
import gemmi, numpy as np, pathlib, json
from Bio import Align
from Bio.SeqUtils import seq1
out=pathlib.Path('/app/analysis');out.joinpath('tables').mkdir(exist_ok=True)
def read_polymer(pdb,ch):
 s=gemmi.read_structure('/app/data/structures/'+pdb+'.cif');s.setup_entities()
 return s,[r for r in s[0][ch] if r.entity_type==gemmi.EntityType.Polymer]
def kabsch_map(ref,mob,ref_res,mob_res):
 A=np.array([[x['CA'][0].pos.x,x['CA'][0].pos.y,x['CA'][0].pos.z] for x in mob_res])
 B=np.array([[x['CA'][0].pos.x,x['CA'][0].pos.y,x['CA'][0].pos.z] for x in ref_res])
 # centered pos: moving to fixed: (x - centerA) @ R + centerB
 ca=A.mean(axis=0);cb=B.mean(axis=0);U,S,Vt=np.linalg.svd((A-ca).T@(B-cb));R=U@Vt
 if np.linalg.det(R)<0:
  U[:,-1]=-U[:,-1];R=U@Vt
 rmsd=np.sqrt(np.mean(np.sum(((A-ca)@R+cb-B)**2,axis=1)))
 transform=lambda x: (np.array(x)-ca)@R+cb
 return transform,rmsd
ref4ogy,refpoly=read_polymer('4OGY','A');ref5tjx,apopoly=read_polymer('5TJX','A')
aligner=Align.PairwiseAligner();aligner.mode='global';aligner.open_gap_score=-11;aligner.extend_gap_score=-1
ares=''.join(seq1(r.name) for r in refpoly);bres=''.join(seq1(r.name) for r in apopoly)
align=aligner.align(ares,bres)[0]
print('coordinate sequence lengths',len(ares),len(bres))
print('ap complex vs apo identity',align.counts)
pairs=[]
for aa,bb in zip(align.aligned[0],align.aligned[1]):
 pairs += [(refpoly[i],apopoly[i+j]) for i,j in zip(range(aa[0],aa[1]),range(bb[0],bb[1]))]
transform,rmsd=kabsch_map(refpoly,apopoly,[x[0] for x in pairs],[x[1] for x in pairs])
print('CDR-free all-CA superposition N',len(pairs),'RMSD',rmsd)
# Same superposition for peptide-inhibitor structure 5F8Z; chymotrypsin numbering shift maps exactly via sequence alignment.
pepst,peppoly=read_polymer('5F8Z','A')
alignp=aligner.align(ares,''.join(seq1(r.name) for r in peppoly))[0]
ppairs=[]
for aa,bb in zip(alignp.aligned[0],alignp.aligned[1]):ppairs +=[(refpoly[i],peppoly[i+j]) for i,j in zip(range(aa[0],aa[1]),range(bb[0],bb[1]))]
transformp,rmsdp=kabsch_map(refpoly,peppoly,[x[0] for x in ppairs],[x[1] for x in ppairs])
print('Peptide complex all-CA superposition N',len(ppairs),'RMSD',rmsdp,'alignment counts',alignp.counts)
# Contacts in true 4OGY complex coordinate frame for mapped entity B.
ab_atoms=[]
for ch in ['H','L']:
 for r in ref4ogy[0][ch]:
  if r.entity_type!=gemmi.EntityType.Polymer:continue
  for a in r.first_conformer():
   if a.element!=gemmi.Element('H'):ab_atoms.append((r,a))
# Convert the independently observed peptide inhibitor atoms into reference coordinates
pks=[]
pepchain=[r for r in pepst[0]['B'] if r.entity_type==gemmi.EntityType.Polymer]
print('Peptide modified residues',[(r.name,r.seqid.num,len(r)) for r in pepchain])
results=[];transformed_atoms=[]
for r in pepchain:
 for a in r:
  if a.element==gemmi.Element('H'):continue
  xyz=transform([a.pos.x,a.pos.y,a.pos.z]); transformed_atoms.append((None,r,a,xyz))
  mind=min(np.sqrt(np.sum((xyz-np.array([a2.pos.x,a2.pos.y,a2.pos.z]))**2)) for r2,a2 in ab_atoms)
  results.append({'peptide_res':f'{r.name}{r.seqid.num}','peptide_atom':a.name,'min_antibody_distance_A':mind,'clash_le2.5A':mind<=2.5})
print('PEPTIDE_ANTIBODY OVERLAP')
for r in pepchain:
 vals=[x for x in results if x['peptide_res'].startswith(r.name+str(r.seqid.num))]
 print(r.name,r.seqid.num,'closest',min(x['min_antibody_distance_A'] for x in vals),'atoms<2.5',sum(x['clash_le2.5A'] for x in vals))
# Per-atom filtering (collision with coordinate structure of 4OGY)
import pandas as pd
# Stricter object remap for supplemental PDB output
known={(pdb,ch):r.name for pdb in ['nothing'] for ch in ['nothing'] for r in []}
# Write three coordinate-sets; KIN peptide atoms are transformed to 4OGY frame
outatoms=[]
for label in list():
 pass
for label,atom in []:pass
for pair in transformed_atoms:
 (unused,r,a,xyz)=pair;outatoms.append({'res_id':f'{r.name}{r.seqid.num}','atom':a.name,'x':xyz[0],'y':xyz[1],'z':xyz[2]})
pd.DataFrame(outatoms).to_csv(out/'tables'/'peptide_antibody_frame_atoms.tsv',sep='\t',index=False)
pd.DataFrame(results).to_csv(out/'tables'/'peptide_antibody_overlap.tsv',sep='\t',index=False)
print('peptide atoms',len(results),'clashing',sum(x['clash_le2.5A'] for x in results),'fraction',np.mean([x['clash_le2.5A'] for x in results]))
print('apo vs active site contacts require separate alignment table')
# Apo-to-complex compare positions at the catalytic / interface residues to assess non-native mutants with explicit caveat
for key in [410,434,475,483,527,554,572,578,597,611]:
 print('ca',[(r.name,r.seqid.num,np.sqrt(np.sum((transform([r['CA'][0].pos.x,r['CA'][0].pos.y,r['CA'][0].pos.z])-np.array([x[0]['CA'][0].pos.x,x[0]['CA'][0].pos.y,x[0]['CA'][0].pos.z]))**2))) for x in pairs if x[1].seqid.num==key for r in [x[1]]])
