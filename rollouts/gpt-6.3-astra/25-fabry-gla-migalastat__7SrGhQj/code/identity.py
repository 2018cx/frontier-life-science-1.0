import requests
for u in ['https://rest.uniprot.org/uniprotkb/P06280.fasta','https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/migalastat/property/CanonicalSMILES,IsomericSMILES/JSON']:
 r=requests.get(u);print('\n',r.status_code,r.url,'\n',r.text[:3000])
