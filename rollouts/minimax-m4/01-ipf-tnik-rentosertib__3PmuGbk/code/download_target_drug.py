#!/usr/bin/env python3
import requests,os
root='/app/data/raw/target_drug'; os.makedirs(root,exist_ok=True)
items={
'pubchem_cid164938183_properties.json':'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/164938183/property/Title,MolecularFormula,MolecularWeight,CanonicalSMILES,IsomericSMILES,InChI,InChIKey,IUPACName,Charge,ExactMass,MonoisotopicMass/JSON',
'pubchem_cid164938183_synonyms.json':'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/164938183/synonyms/JSON',
'pubchem_cid164938183_2d.sdf':'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/164938183/SDF?record_type=2d',
'pubchem_cid164938183_3d.sdf':'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/164938183/SDF?record_type=3d',
'7XZR.cif':'https://files.rcsb.org/download/7XZR.cif',
'8WM0.cif':'https://files.rcsb.org/download/8WM0.cif',
'5CWZ.cif':'https://files.rcsb.org/download/5CWZ.cif',
'5D7A.cif':'https://files.rcsb.org/download/5D7A.cif',
'8zml_full_validation.xml.gz':'https://files.rcsb.org/pub/pdb/validation_reports/8zml/8zml_full_validation.xml.gz',
'7xzr_full_validation.xml.gz':'https://files.rcsb.org/pub/pdb/validation_reports/7xzr/7xzr_full_validation.xml.gz',
'uniprot_Q9UKE5.fasta':'https://rest.uniprot.org/uniprotkb/Q9UKE5.fasta',
'uniprot_Q9UKE5.json':'https://rest.uniprot.org/uniprotkb/Q9UKE5.json',
}
for fn,u in items.items():
 p=os.path.join(root,fn)
 r=requests.get(u,timeout=180); print(fn,r.status_code,len(r.content),r.headers.get('content-type'),flush=True)
 if r.status_code==200: open(p,'wb').write(r.content)
