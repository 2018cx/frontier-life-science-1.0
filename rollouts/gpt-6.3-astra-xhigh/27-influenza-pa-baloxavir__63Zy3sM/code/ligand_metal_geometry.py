from pathlib import Path
import gemmi,numpy as np,csv,json
ROOT=Path('/app'); rows=[]
for pdb in ['6FS6','6FS7','6FS8','6FS9']:
 s=gemmi.read_structure(str(ROOT/'data'/f'{pdb}.cif')); c=s[0]['A']
 ligand=next(r for r in c if r.name=='E4Z')
 metals=[a for r in c for a in r if a.name=='MN' and a.element.name=='Mn']
 oxygens=[a for a in ligand if a.element.name=='O']
 for i,m in enumerate(metals,1):
  mp=np.array([m.pos.x,m.pos.y,m.pos.z])
  for a in oxygens:
   p=np.array([a.pos.x,a.pos.y,a.pos.z]);d=float(np.linalg.norm(p-mp))
   if d<=3.0: rows.append({'pdb':pdb,'protein_chain':'A','metal_index_by_chain':i,'ligand_atom':a.name,'element':a.element.name,'distance_A':round(d,3)})
with open(ROOT/'analysis/tables/ligand_metal_contacts.csv','w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
for pdb in ['6FS6','6FS7','6FS8','6FS9']:
 print(pdb,'; '.join(f"Mn{r['metal_index_by_chain']}--{r['ligand_atom']} {r['distance_A']:.2f} A" for r in rows if r['pdb']==pdb))
# Chemical identity from RCSB CCD entry and independently retrieved PubChem property record.
b=gemmi.cif.read_file(str(ROOT/'data/E4Z.cif')).sole_block()
ccd={k:b.find_value(k) for k in ['_chem_comp.id','_chem_comp.name','_chem_comp.formula','_chem_comp.formula_weight']}
# values are saved as supplied by PubChem PUG REST
pub=json.loads((ROOT/'data/pubchem_baloxavir_acid.json').read_text())['PropertyTable']['Properties'][0]
# CCD key can be read from the original local component file.
text=(ROOT/'data/E4Z.cif').read_text().splitlines()
key=next((line.split()[-1] for line in text if line.startswith('E4Z InChIKey ')),None)
result={'pdb_component':ccd,'pdb_component_inchikey':key,'pubchem_cid':pub.get('CID'),'pubchem_formula':pub.get('MolecularFormula'),'pubchem_inchikey':pub.get('InChIKey'),'inchikey_match':key==pub.get('InChIKey')}
(ROOT/'analysis/tables/chemical_identity.json').write_text(json.dumps(result,indent=2));print(json.dumps(result,indent=2))
