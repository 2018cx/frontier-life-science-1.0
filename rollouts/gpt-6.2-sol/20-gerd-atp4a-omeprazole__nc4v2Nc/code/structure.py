from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio import SeqIO, Align
from Bio.Align import substitution_matrices
import numpy as np
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors
from pathlib import Path
r=Path('analysis/raw')
m=Chem.SDMolSupplier(str(r/'ome.sdf'))[0]
print('PubChem CID',m.GetProp('PUBCHEM_COMPOUND_CID'),'formula',rdMolDescriptors.CalcMolFormula(m),'SMILES',Chem.MolToSmiles(m))
for pdb in ('6jxh','6jxk','5ylu'):
 d=MMCIF2Dict(str(r/f'{pdb}.cif'));print(pdb,d['_struct.title'],d.get('_refine.ls_d_res_high'),d.get('_struct_ref.pdbx_db_accession'))
 cols=['group_PDB','type_symbol','label_atom_id','label_comp_id','auth_asym_id','auth_seq_id','Cartn_x','Cartn_y','Cartn_z','occupancy']
 rows=list(zip(*(d['_atom_site.'+c] for c in cols))); a=np.array([list(map(float,z[6:9])) for z in rows]); prot=np.array([z[0]=='ATOM' for z in rows]);
 print('nonpoly',list(zip(d.get('_pdbx_entity_nonpoly.comp_id',[]),d.get('_pdbx_entity_nonpoly.name',[]))))
 print('polymer chains', sorted({z[4] for z in rows if z[0]=='ATOM'}))
 for i,z in enumerate(rows):
  if z[0]=='HETATM' and z[3] in ['K','RB']:
   dist=np.linalg.norm(a-a[i],axis=1); print('ion',z[:6],z[-1],[(rows[j][2:6],round(dist[j],2)) for j in np.where(prot&(dist<3.4))[0]])
 if pdb=='5ylu':
  ligand=np.array([z[3]=='HKT' for z in rows]); print('HKT atom count',sum(ligand),'covalent connections',[(x,y,z) for x,y,z in zip(d.get('_struct_conn.conn_type_id',[]),d.get('_struct_conn.ptnr1_label_comp_id',[]),d.get('_struct_conn.ptnr2_label_comp_id',[])) if 'HKT' in (y,z)])
  for idx,z in enumerate(rows):
   if z[0]=='ATOM' and z[3]=='CYS' and z[2]=='SG':
    dist=min(np.linalg.norm(a[ligand]-a[idx],axis=1));
    if dist<12: print('Cys sulfur near other drug',z[4:6],round(dist,2))
  pa=''.join(d['_entity_poly.pdbx_seq_one_letter_code_can'][0].split()); pb=''.join(d['_entity_poly.pdbx_seq_one_letter_code_can'][1].split());
  for name,seq in [('uni-a',pa),('uni-b',pb)]:
   human=str(SeqIO.read(r/name,'fasta').seq); al=Align.PairwiseAligner(); al.substitution_matrix=substitution_matrices.load('BLOSUM62'); al.open_gap_score=-11; al.extend_gap_score=-1; hit=al.align(seq,human)[0]; paired={j+1:k+1 for j,k in hit.indices.T if j>=0 and k>=0};
   print('alignment',name,len(seq),len(human),sum(seq[j-1]==human[k-1] for j,k in paired.items()),len(paired));
   if name=='uni-a':
    for pos in (321,813,822,892):
     for q,comp,chain,res in zip(d['_pdbx_poly_seq_scheme.seq_id'],d['_pdbx_poly_seq_scheme.mon_id'],d['_pdbx_poly_seq_scheme.pdb_strand_id'],d['_pdbx_poly_seq_scheme.pdb_seq_num']):
      if chain=='A' and res==str(pos):print('pig author position -> human',pos,comp,paired.get(int(q)),human[paired[int(q)]-1]);break
