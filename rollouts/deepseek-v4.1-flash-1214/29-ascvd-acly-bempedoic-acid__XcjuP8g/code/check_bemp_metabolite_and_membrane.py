import sys,requests,json; sys.path.insert(0,'/app/analysis'); import netutil; netutil.install()
# Query PrimeKG? No. Check PubChem compound names and related records (no mechanism) and ChemSpider? Use UniProt reaction? Public raw metabolite names from HMDB API perhaps.
for q in ['bempedoyl-CoA','bempedoyl coenzyme A','ETC-1002-CoA']:
 try:
  r=requests.get('https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/'+requests.utils.quote(q)+'/property/CanonicalSMILES,MolecularFormula,InChIKey/JSON',timeout=30); print(q,r.status_code,r.text[:500])
 except Exception as e:print(type(e).__name__,e)
