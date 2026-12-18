import requests
urls={
'pubchem':'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/pemrametostat/property/Title,IUPACName,MolecularFormula,CanonicalSMILES,IsomericSMILES,InChIKey/JSON',
'pdb_search':'https://search.rcsb.org/rcsbsearch/v2/query',
'depmap':'https://depmap.org/portal/api/download/files?release=DepMap%20Public%2024Q2',
'uniprot':'https://rest.uniprot.org/uniprotkb/Q14764.json'
}
for name,url in urls.items():
 try:
  r=requests.get(url,timeout=60)
  print(name,r.status_code,r.url,len(r.content),r.text[:1800])
 except Exception as e: print(name,type(e).__name__,str(e))
