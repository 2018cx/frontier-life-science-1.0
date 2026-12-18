import gemmi,requests,json,gzip,xml.etree.ElementTree as ET
import numpy as np,pandas as pd
from pathlib import Path
raw='analysis/data/pdb/r8zmlsf.ent.gz'
s=gemmi.cif.read(raw); s=gemmi.as_refln_blocks(s)
print('SF blocks',len(s),[b.entry_id for b in s])
for k in s[0].block.get_mmcif_category_names():
 if k in ['refln','cell','symmetry']:
  print(k,s[0].block.get_mmcif_category(k))
con=gemmi.CifToMtz();mtz=con.convert_block_to_mtz(s[0])
mtz.write_to_file('analysis/data/pdb/8ZML_structure_factors.mtz')
print('MTZ columns',[(c.label,c.type,str(c.dataset_id),c.dataset_id) for c in mtz.columns])
print('cell',mtz.cell,'resolution',mtz.resolution_high(),mtz.resolution_low(), 'spacegroup', mtz.spacegroup)
st=gemmi.read_structure('analysis/data/pdb/8ZML.cif');st.setup_entities()
print('STRUCT',str(st));print('CHAINS',[(c.name,len(c)) for c in st[0]])
print('POLY_DBREF',st.make_mmcif_block().get_mmcif_category('_struct_ref_seq_dif.'))
print('POLY_REF',st.make_mmcif_block().get_mmcif_category('_struct_ref.'))
print('ENTITY',st.make_mmcif_block().get_mmcif_category('_struct_ref_seq.'))
print('MOD',st.make_mmcif_block().get_mmcif_category('_pdbx_struct_mod_residue.'))
with gzip.open('analysis/data/pdb/8zml_validation.xml.gz','rt') as f: root=ET.parse(f).getroot()
for elem in root.iter('ModelledSubgroup'):
 if elem.attrib.get('resname')=='A1D8H':print('VALIDATION_LIG',elem.attrib)
# All protein atoms within 5A of ligand, no 5A selection based on water.
import scipy.spatial.distance as distance
rows=[];lig=[];protein=[]
for chain in st[0]:
 for residue in chain:
  for atom in residue:
   if atom.element.name=='H':continue
   xyz=[atom.pos.x,atom.pos.y,atom.pos.z]
   if residue.name=='A1D8H':lig.append((chain,residue,atom,xyz))
   elif gemmi.find_tabulated_residue(residue.name).is_amino_acid():protein.append((chain,residue,atom,xyz))
   elif residue.name in ['EDO','MG']:print('COPURIFICATION',chain.name,residue,residue.seqid.num,[a.name for a in residue])
la=np.array([a[-1] for a in lig]);pa=np.array([a[-1] for a in protein])
d=distance.cdist(la,pa)
for i,(ch,res,atom,_) in enumerate(lig):
 near=np.where(d[i]<4.5)[0]
 for j in near:
  ch2,r2,a2,_=protein[j]
  rows.append({'lig_chain':ch.name,'lig_atom':atom.name,'protein_chain':ch2.name,'resname':r2.name,'seqid':r2.seqid.num,'auth_seqid':r2.label_seq,'atom':a2.name,'A':d[i,j]})
ct=pd.DataFrame(rows);ct.to_csv('analysis/results/ligand_atomic_contacts.csv',index=False)
print('CONTACTS by ligand 4.5A',ct.groupby('lig_chain').agg(n_contacts=('protein_chain','size'),n_residues=('seqid','nunique')).to_string())
print(ct[(ct.lig_chain=='C')&(ct.A<3.5)].sort_values('A').to_string(index=False))
print('POCKET 4.5A residue sets',ct.groupby('lig_chain').resname.nunique())
print('LIGAND B',[(ch.name,res.name,np.mean([a.b_iso for a in res]),np.min([a.occ for a in res])) for ch,res,atom,_ in lig if atom.name=='C10'])
