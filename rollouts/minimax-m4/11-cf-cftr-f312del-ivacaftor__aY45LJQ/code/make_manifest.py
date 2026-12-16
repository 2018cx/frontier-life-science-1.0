import hashlib,json,datetime
from pathlib import Path
root=Path('/app/analysis')
items=[
 ('workbook','jci.insight.148841.sdd1.xlsx','https://df6sxcketz7bb.cloudfront.net/manuscripts/148000/148841/jci.insight.148841.sdd1.xlsx'),
 ('uniprot_json','uniprot_P13569.json','https://rest.uniprot.org/uniprotkb/P13569.json'),
 ('uniprot_fasta','uniprot_P13569.fasta','https://rest.uniprot.org/uniprotkb/P13569.fasta'),
 ('pdb_6O2P_mmcif_gz','6O2P.cif.gz','https://files.rcsb.org/download/6O2P.cif.gz'),
 ('pdb_8EIQ_mmcif_gz','8EIQ.cif.gz','https://files.rcsb.org/download/8EIQ.cif.gz'),
 ('pdb_chemcomp_VX7','rcsb_chemcomp_VX7.cif','https://files.rcsb.org/ligands/download/VX7.cif'),
 ('pubchem_ivacaftor','pubchem_ivacaftor.json','https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/ivacaftor/property/Title,MolecularFormula,MolecularWeight,CanonicalSMILES,InChIKey/JSON'),
 ('rcsb_p13569_search','rcsb_search_p13569_attr_result.json','https://search.rcsb.org/rcsbsearch/v2/query'),
 ('rcsb_vx7_search','rcsb_search_vx7_attr_result.json','https://search.rcsb.org/rcsbsearch/v2/query'),
 ('rcsb_p13569_graphql','rcsb_graphql_p13569_all.json','https://data.rcsb.org/graphql'),
]
out=[]
for role,name,url in items:
 p=root/name
 out.append({'role':role,'file':str(p),'url':url,'bytes':p.stat().st_size,'sha256':hashlib.sha256(p.read_bytes()).hexdigest()})
doc={'retrieved_utc_date':'2026-12-15','sources':out}
(root/'source_manifest.json').write_text(json.dumps(doc,indent=1))
print(json.dumps(doc,indent=1))
