from pathlib import Path
from Bio import SeqIO, Align
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from rdkit import Chem
from scipy.spatial.distance import cdist
import pandas as pd, numpy as np, gzip, xml.etree.ElementTree as ET
from itertools import zip_longest
p=Path('data/raw'); out=Path('analysis/tables')
a=Chem.SDMolSupplier(str(p/'osimertinib.sdf'))[0]; b=Chem.SDMolSupplier(str(p/'YY3_ideal.sdf'))[0]
keys=[Chem.MolToInchiKey(i) for i in [a,b]];print('PubChem vs CCD InChIKeys',keys); assert keys[0]==keys[1]
ref=str(SeqIO.read(p/'EGFR.fasta','fasta').seq); al=Align.PairwiseAligner();al.match_score=2;al.mismatch_score=-3;al.open_gap_score=-8;al.extend_gap_score=-0.5;al.end_gap_score=0
cols='label_asym_id auth_asym_id auth_seq_id label_seq_id label_comp_id label_atom_id type_symbol Cartn_x Cartn_y Cartn_z group_PDB label_alt_id'.split()
rows=[]
for x in ['4ZAU','6JXT','6JX0','6JX4','6JWL','6LUD','7K1H']:
 d=MMCIF2Dict(str(p/(x+'.cif'))); seq=''.join(d['_entity_poly.pdbx_seq_one_letter_code_can'][0].split()); align=al.align(ref,seq)[0]; mapping={j+1:i+1 for ai,aj in zip(*align.aligned) for i,j in zip(range(*ai),range(*aj))}; changes=[f'{ref[i-1]}{i}{seq[j-1]}' for j,i in mapping.items() if ref[i-1]!=seq[j-1]]; ix={i:seq[j-1] for j,i in mapping.items()}; del19=''.join(ix.get(i,'-') for i in range(746,751)); print(x,'sequence substitutions',changes,'746–750',del19)
 v=p/f'{x}_validation.xml.gz'; val={}
 if v.exists():
  tree=ET.fromstring(gzip.decompress(v.read_bytes()));val={m.get('said'):m for m in tree.iter('ModelledSubgroup') if m.get('resname')=='YY3'}
 t=pd.DataFrame({c:d['_atom_site.'+c] for c in cols}); t=t[t.type_symbol.ne('H')]; xyz=['Cartn_x','Cartn_y','Cartn_z'];t[xyz]=t[xyz].astype(float); prot=t[t.group_PDB.eq('ATOM')].copy(); prot['uniprot']=prot.label_seq_id.astype(int).map(mapping)
 conncols=['conn_type_id','ptnr1_label_asym_id','ptnr1_label_atom_id','ptnr1_auth_seq_id','ptnr2_label_asym_id','ptnr2_label_atom_id']
 conns=list(zip(*(d.get('_struct_conn.'+k,[]) for k in conncols)))
 for lid,g in t[t.label_comp_id.eq('YY3')].groupby('label_asym_id'):
  for chain,q in prot.groupby('auth_asym_id'):
   s=q[q.uniprot.eq(797)&q.label_atom_id.isin(['SG','OG'])]; met=q[q.uniprot.eq(793)&q.label_atom_id.eq('N')]; c9=g[g.label_atom_id.eq('C9')]; n=g[g.type_symbol.eq('N')]; mind=cdist(q[xyz],g[xyz]).min()
   if mind>4:continue
   d797=cdist(s[xyz],c9[xyz]).min() if len(s) else np.nan
   d793=cdist(met[xyz],n[xyz]).min() if len(met) else np.nan
   link=any(z[0]=='covale' and z[2]=='SG' and z[3]=='797' and z[4]==lid and z[5]=='C9' and z[1] in q.label_asym_id.unique() for z in conns)
   rows.append([x,chain,lid,d['_refine.ls_d_res_high'][0],val[lid].get('rscc') if lid in val else None,del19,ix.get(790),ix.get(797),ix.get(858),d797,d793,link,mind])
r=pd.DataFrame(rows,columns='pdb chain ligand_asym resolution rscc exon19 aa790 aa797 aa858 C797_or_S797_to_C9_A M793_N_to_nearest_lig_N_A cys_covalent_link nearest_protein_A'.split());print(r.round(3).to_string(index=False));r.to_csv(out/'crystal_contacts.tsv',sep='\t',index=False)
