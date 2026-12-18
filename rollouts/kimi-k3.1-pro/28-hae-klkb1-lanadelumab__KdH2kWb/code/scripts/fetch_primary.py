import json, pathlib, requests, time
out=pathlib.Path('/app/data')
s=requests.Session()
for pdb in ['4OGX','4OGY','4PUB','3BQU','2ANW','2ANY','6I44','6I58']:
 for kind,url in [('entry',f'https://data.rcsb.org/rest/v1/core/entry/{pdb}'),('cif',f'https://files.rcsb.org/download/{pdb}.cif')]:
  r=s.get(url,timeout=90)
  print(pdb,kind,r.status_code,len(r.content))
  if r.ok:
   (out/'structures'/f'{pdb}.{"json" if kind=="entry" else "cif"}').write_bytes(r.content)
for acc in ['P03952','P05155','P01042','P00747','P00734','P00480','P02751','P02748','Q14643']:
 p=out/f'{acc}.json'
 if not p.exists():
  r=s.get(f'https://rest.uniprot.org/uniprotkb/{acc}.json',timeout=90)
  print('uniprot',acc,r.status_code,len(r.content))
  if r.ok:p.write_bytes(r.content)
# Enumerate raw ClinVar records; conclusions are extracted from raw XML, not literature.
q='SERPING1[gene] AND hereditary angioedema[All Fields]'
r=s.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi',params={'db':'clinvar','term':q,'retmode':'json','retmax':500},timeout=60)
out.joinpath('clinvar_serping1_search.json').write_bytes(r.content)
print('clinvar search',r.status_code,r.text[:1000])
ids=r.json()['esearchresult']['idlist']
r=s.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi',params={'db':'clinvar','id':','.join(ids),'retmode':'json'},timeout=90)
out.joinpath('clinvar_serping1_summary.json').write_bytes(r.content)
print('clinvar summary',r.status_code,len(r.content))
