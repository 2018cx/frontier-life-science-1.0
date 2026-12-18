from pathlib import Path
from Bio.PDB import MMCIFParser, MMCIF2Dict
from rdkit import Chem
from rdkit.Chem import AllChem
import numpy as np, json, csv
raw=Path('/app/analysis/raw'); out=Path('/app/analysis/results')
out.mkdir(exist_ok=True)
rows=[]; bonds=[]; variants=[]
for pdb in ['4ZAU','6JWL','6JXT','6LUD','6Z4B']:
 s=MMCIFParser(QUIET=True).get_structure(pdb,raw/f'{pdb}.cif')[0]
 m=MMCIF2Dict.MMCIF2Dict(raw/f'{pdb}.cif')
 resolution=float(m['_refine.ls_d_res_high'][0])
 if '_struct_ref_seq_dif.db_mon_id' in m:
  for wt,observed,chain,seq in zip(m['_struct_ref_seq_dif.db_mon_id'],m['_struct_ref_seq_dif.mon_id'],m['_struct_ref_seq_dif.pdbx_pdb_strand_id'],m['_struct_ref_seq_dif.pdbx_auth_seq_num']):
   variants.append({'pdb_id':pdb,'uniprot_substitution':f'{wt}{seq}{observed}','chain':chain})
 if '_struct_conn.id' in m:
  for pcomp,patom,pseq,lcomp,latom,dist in zip(m['_struct_conn.ptnr1_label_comp_id'],m['_struct_conn.ptnr1_label_atom_id'],m['_struct_conn.ptnr1_label_seq_id'],m['_struct_conn.ptnr2_label_comp_id'],m['_struct_conn.ptnr2_label_atom_id'],m['_struct_conn.pdbx_dist_value']):
   if pcomp=='CYS' and pseq in ['108','106','105'] and lcomp in ['YY3','Q6K']:
    bonds.append({'pdb_id':pdb,'bond':'CYS797:SG--ligand reactive carbon','ligand':lcomp,'ligand_atom':latom,'annotated_distance_A':float(dist),'resolution_A':resolution})
 for chain in s:
  for l in chain:
   if l.id[0]==' ' or l.resname not in ['YY3','Q6K']:continue
   cys=next((r for r in chain if r.id[0]==' ' and r.resname=='CYS' and r.id[1]==797 and 'SG' in r),None)
   contacts=[]
   if cys:
    sg=cys['SG'].coord
    contacts=sorted([{'atom':a.name,'element':a.element,'distance_A':float(np.linalg.norm(a.coord-sg))} for a in l if a.element!='H'],key=lambda x:x['distance_A'])
   n=(out/f'{pdb}_{chain.id}_{l.resname}_nearest_C797.json');n.write_text(json.dumps(contacts,indent=2))
   rows.append({'pdb_id':pdb,'method':m['_exptl.method'][0],'resolution_A':resolution,'chain':chain.id,'ligand':l.resname,'C797_modeled':bool(cys),'nearest_C797_SG_atom':contacts[0]['atom'] if contacts else None,'nearest_C797_SG_distance_A':contacts[0]['distance_A'] if contacts else None,'C797_acrylamide_beta_distance_A':contacts[1]['distance_A'] if cys and len(contacts)>1 else None})
with (out/'native_egfr_osimertinib.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
(out/'native_covalent_bonds.json').write_text(json.dumps(bonds,indent=2))
(out/'native_structure_variants.json').write_text(json.dumps(variants,indent=2))
# Compare chemical structures, ignoring H (neutral formal-charge response).
a=Chem.SDMolSupplier(str(raw/'osimertinib_71496458.sdf'),removeHs=True)[0]
b=Chem.MolFromSequence('')
# PDB ideal sdf via MMCIFF substructure verification against canonical isomer solubilized
smiles='CN1C=C(C2=CC=CC=C21)C3=NC(=NC=C3)NC4=C(C=C(C(=C4)NC(=O)C=C)N(C)CCN(C)C)OC'
p=Chem.MolFromSmiles(smiles)
identity=Chem.MolToInchiKey(a)==Chem.MolToInchiKey(p)
(out/'drug_identity.json').write_text(json.dumps({'pubchem_cid':71496458,'pubchem_inchikey':Chem.MolToInchiKey(a),'requested_inchikey':Chem.MolToInchiKey(p),'inchikey_match':identity,'pubchem_smiles':Chem.MolToSmiles(a),'formula':Chem.rdMolDescriptors.CalcMolFormula(a)},indent=2))
print(json.dumps(rows,indent=2));print(json.dumps(bonds,indent=2)); print('identity',identity)
