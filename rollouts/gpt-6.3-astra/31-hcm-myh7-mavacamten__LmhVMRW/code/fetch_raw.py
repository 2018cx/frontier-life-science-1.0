import requests
for name,url in {
'myh7.fasta':'https://rest.uniprot.org/uniprotkb/P12883.fasta',
'5n6a.pdb':'https://files.rcsb.org/download/5N6A.pdb',
'mavacamten.sdf':'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/mavacamten/SDF?record_type=3d'}.items():
 r=requests.get(url); r.raise_for_status(); open('/app/analysis/'+name,'wb').write(r.content); print(name,len(r.content),r.status_code)
