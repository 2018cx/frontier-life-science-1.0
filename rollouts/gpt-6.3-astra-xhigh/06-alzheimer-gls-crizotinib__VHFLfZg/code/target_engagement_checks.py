from pathlib import Path
import requests,json,re
R=Path('analysis/raw'); T=Path('analysis/tables'); T.mkdir(exist_ok=True)
fetch={
 'pdbe_GLS_ligands.json':'https://www.ebi.ac.uk/pdbe/graph-api/uniprot/ligands/O94925',
 'pdbe_3VP1_ligands.json':'https://www.ebi.ac.uk/pdbe/api/pdb/entry/ligand_monomers/3vp1',
 'pdbe_3VP1_mapping.json':'https://www.ebi.ac.uk/pdbe/api/mappings/uniprot/3vp1',
 'pubchem_crizotinib_properties.json':'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/11626560/property/MolecularWeight,InChIKey,CanonicalSMILES/JSON',
 'pubchem_crizotinib.sdf':'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/11626560/SDF',
 'rcsb_3VP1.json':'https://data.rcsb.org/rest/v1/core/entry/3VP1',
 'rcsb_2XP2.json':'https://data.rcsb.org/rest/v1/core/entry/2XP2',
 'pdbe_2XP2_ligands.json':'https://www.ebi.ac.uk/pdbe/api/pdb/entry/ligand_monomers/2xp2',
 'pdbe_2XP2_mapping.json':'https://www.ebi.ac.uk/pdbe/api/mappings/uniprot/2xp2'
}
for fn,u in fetch.items():
 p=R/fn
 if not p.exists():
  r=requests.get(u,timeout=20);r.raise_for_status();p.write_bytes(r.content)
lig=json.loads((R/'pdbe_GLS_ligands.json').read_text())['O94925']
pub=json.loads((R/'pubchem_crizotinib_properties.json').read_text())['PropertyTable']['Properties'][0]
text=json.dumps(lig).lower(); crizo_present=bool(re.search(r'crizotinib|11626560|kteifnkaunynju',text))
gls_ligand_rows=[]
for d in lig:
 for chemid,info in d.items():
  gls_ligand_rows.append({'chemical_component':chemid,'name':info.get('name'),'pdbs':info.get('pdbs'),'directly_interacts':info.get('directly_interacts')})
three=json.loads((R/'pdbe_3VP1_ligands.json').read_text())['3vp1']
map3=json.loads((R/'pdbe_3VP1_mapping.json').read_text())['3vp1'].get('UniProt',{}).get('O94925',{})
two=json.loads((R/'pdbe_2XP2_ligands.json').read_text())['2xp2']
map2=json.loads((R/'pdbe_2XP2_mapping.json').read_text())['2xp2'].get('UniProt',{})
result={'drug_identity':pub,'gls_direct_ligand_records':gls_ligand_rows,'crizotinib_name_or_inchikey_in_GLS_structural_ligand_records':crizo_present,'3VP1_human_GLS_mapping':map3,'3VP1_bound_ligands':[{'id':x['chem_comp_id'],'name':x['chem_comp_name']} for x in three],'2XP2_mappings':map2,'2XP2_ligands':[{'id':x['chem_comp_id'],'name':x['chem_comp_name']} for x in two]}
(R/'target_engagement_check_results.json').write_text(json.dumps(result,indent=2))
print(json.dumps(result,indent=2))
