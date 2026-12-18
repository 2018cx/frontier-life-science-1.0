import urllib.request,json,urllib.parse,xml.etree.ElementTree as ET,os,time
origin=[]
for comp in ['allopurinol','oxypurinol']:
 src='/app/data/raw/pubchem_'+comp+'_properties.json'
 props='InChIKey,InChI,CanonicalSMILES,MolecularFormula'
 url=f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{comp}/property/{props}/JSON'
 d=json.load(urllib.request.urlopen(url,timeout=30));json.dump(d,open('/app/data/raw/pubchem_identity_'+comp+'.json','w'),indent=2)
 print(comp,d,flush=True)
ox=d['PropertyTable']['Properties'][0]
pdb=json.load(open('/app/data/raw/rcsb_chemcomp_141.json'))
print('OXIDENTITY protein-ligand formula',pdb['chem_comp']['formula'],'PubChem formula',ox['MolecularFormula'])
print('OXIDENTITY InChIKey match',pdb['rcsb_chem_comp_descriptor']['InChIKey']==ox['InChIKey'],pdb['rcsb_chem_comp_descriptor']['InChIKey'],ox['InChIKey'])
q='XDH[gene] AND (pathogenic[clinical significance] OR likely pathogenic[clinical significance])'
u='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?'+urllib.parse.urlencode({'db':'clinvar','term':q,'retmax':100,'retmode':'json'})
try:
 d=json.load(urllib.request.urlopen(u,timeout=30));json.dump(d,open('/app/data/raw/clinvar_XDH_search.json','w'))
 print('clinvar matches',d['esearchresult']['count'],d['esearchresult']['idlist'])
 ids=d['esearchresult']['idlist']
 if ids:
  u='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?'+urllib.parse.urlencode({'db':'clinvar','id':','.join(ids),'retmode':'json'})
  s=json.load(urllib.request.urlopen(u,timeout=30));json.dump(s,open('/app/data/raw/clinvar_XDH_summary.json','w'))
  for id in ids:
   x=s['result'][id];print(id,x.get('variation_name'),x.get('clinical_significance'),x.get('phenotype_list'),x.get('accession'))
except Exception as e:print('ClinVar unavailable',repr(e))
