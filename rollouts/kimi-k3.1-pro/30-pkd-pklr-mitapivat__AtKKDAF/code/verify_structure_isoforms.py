from pathlib import Path
import json,gzip,re
import numpy as np
import pandas as pd
import gemmi
from Bio import SeqIO
from Bio.SeqUtils import seq1

ROOT=Path('/app')
TABLES=ROOT/'analysis/tables'
ref=json.loads((ROOT/'data/raw/ensembl/PKLR_canonical_protein.json').read_text())['seq']
liver=str(SeqIO.read(ROOT/'data/raw/uniprot/P30613_isoform_L.fasta','fasta').seq)
AA={'ALA','ARG','ASN','ASP','CYS','GLN','GLU','GLY','HIS','ILE','LEU','LYS','MET','PHE','PRO','SER','THR','TRP','TYR','VAL'}

def contacts(st):
 records=[]
 for ligand_chain in st[0]:
  for ligand in ligand_chain:
   if ligand.name!='WV2':continue
   ligand_points=np.array([[a.pos.x,a.pos.y,a.pos.z] for a in ligand if a.element.name!='H'])
   for protein_chain in st[0]:
    for residue in protein_chain:
     if residue.name not in AA:continue
     for atom in residue:
      if atom.element.name=='H':continue
      point=np.array([atom.pos.x,atom.pos.y,atom.pos.z])
      distance=np.linalg.norm(ligand_points-point,axis=1).min()
      if distance<=4.5:
       records.append({'ligand_chain':ligand_chain.name,'ligand_number':ligand.seqid.num,'protein_chain':protein_chain.name,'position':residue.seqid.num,'residue':residue.name,'atom':atom.name,'minimum_distance_A':float(distance)})
 return records

print('REFERENCE PKR',len(ref),'PKL',len(liver),'liver shared-tail check',liver[12:]==ref[43:])
for pid in ['9WDO','9WDQ','9WDT','9VXP','9WEZ']:
 st=gemmi.read_structure(str(ROOT/f'data/raw/rcsb/{pid}.cif.gz'));st.setup_entities()
 mismatches=[]
 for ch in st[0]:
  for r in ch:
   if r.name in AA and ref[r.seqid.num-1]!=seq1(r.name):mismatches.append((ch.name,r.seqid.num,r.name))
 assert not mismatches,(pid,mismatches)
 frame=pd.DataFrame(contacts(st))
 if not frame.empty:
  frame.insert(len(frame.columns),'PK_R_principal_position',frame.position)
 frame.to_csv(TABLES/f'{pid}_WV2_PKR_contacts_verified.csv',index=False)
 print(pid,'deposited resolution',st.resolution,'full reference alignment PASS','WV2 copies',len(frame.groupby(['ligand_chain','ligand_number'])) if len(frame) else 0)
 for key,group in frame.groupby(['ligand_chain','ligand_number']) if not frame.empty else []:
  print('VERIFIED_CONTACT',pid,key,'protein_chains',sorted(group.protein_chain.unique()),'n_positions',group.position.nunique(),'positions',sorted(group.position.unique()),'min',group.minimum_distance_A.min())

pid='8XFD'
st=gemmi.read_structure(str(ROOT/f'data/raw/rcsb/{pid}.cif.gz'));st.setup_entities()
entity=json.loads((ROOT/'data/raw/rcsb/entity_8XFD_1.json').read_text())
seq=entity['entity_poly']['pdbx_seq_one_letter_code_can']
align=entity['rcsb_polymer_entity_align'][0]['aligned_regions'][0]
assert seq==liver
assert align=={'entity_beg_seq_id':3,'length':541,'ref_beg_seq_id':34}
assert seq[2:]==ref[33:]
for ch in st[0]:
 mismatches=[(r.seqid.num,r.name,r.label_seq) for r in ch if r.name in AA and liver[r.seqid.num+1]!=seq1(r.name)]
 assert not mismatches,(ch.name,mismatches[:3])
print('8XFD_EXACT_ISOFORM','P30613-2 PK-L, 543 aa; deposited entity matches every coordinate; author position +2 = PK-L position; author position +33 = PK-R position')
frame=pd.DataFrame(contacts(st))
if not frame.empty:
 frame.insert(len(frame.columns),'PK_L_author_label_position',frame.position)
 frame.insert(len(frame.columns),'PK_L_principal_position',frame.position+2)
 frame.insert(len(frame.columns),'PK_R_equivalent_position',frame.position+33)
frame.to_csv(TABLES/'8XFD_WV2_PKL_contacts_verified.csv',index=False)
for key,group in ([] if frame.empty else frame.groupby(['ligand_chain','ligand_number'])):
 mapped=sorted(set(group.PK_R_equivalent_position))
 print('8XFD_CONTACT',key,'protein_chains',sorted(group.protein_chain.unique()),'n_author_labelled_positions',group.position.nunique(),'corresponding_PK_R_residues_after_offset',mapped,'min',group.minimum_distance_A.min())
