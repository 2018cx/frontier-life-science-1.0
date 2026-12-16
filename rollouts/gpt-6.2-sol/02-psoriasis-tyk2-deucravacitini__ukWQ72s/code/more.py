import requests,concurrent.futures
E='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi'
U={
'geo_drug':(E,{'db':'gds','term':'deucravacitinib OR BMS-986165','retmode':'json','retmax':30}),
'geo_variants':(E,{'db':'gds','term':'TYK2 AND (P1104A OR I684S OR A928V OR rs34536443)','retmode':'json','retmax':30}),
'ena':('https://www.ebi.ac.uk/ena/portal/api/search',{'result':'study','query':'study_title="*deucravacitinib*"','fields':'study_accession,study_title','format':'tsv'}),
'maveopen':('https://api.mavedb.org/openapi.json',None),
'panpheno':('https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_release/phenotype_manifest.tsv.bgz',None),
'fglddocs':('https://finngen.gitbook.io/documentation/methods/finemapping',None),
'ensemblfunc':('https://rest.ensembl.org/lookup/id/ENST00000525621?content-type=application/json',None),
}
def f(x):
 k,(u,p)=x
 try:
  r=requests.get(u,params=p,timeout=16); print(k,r.status_code,len(r.content),r.text[:500] if k.startswith('geo') or k=='ena' else '',flush=True)
  if r.ok:open(k+'.raw','wb').write(r.content)
 except Exception as e:print(k,e,flush=True)
with concurrent.futures.ThreadPoolExecutor() as ex:list(ex.map(f,U.items()))
