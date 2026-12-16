from pathlib import Path
import json,requests,concurrent.futures,re
root=Path('/app/data/raw')
urls={k+'.cif':f'https://files.rcsb.org/download/{k}.cif' for k in ('7YNJ','7YNK','8HB0','8HG7','9KKQ','9KKW','9KL0','9KMN','7SL8','7SLA')}
urls.update({
'LE6.sdf':'https://files.rcsb.org/ligands/download/LE6_ideal.sdf',
'MAGNet.tar':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE141nnn/GSE141910/suppl/GSE141910_RAW.tar',
'patent':'https://patents.google.com/patent/US6515117B2/en',
'clinvar2':'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=clinvar&term=SLC5A2%5Bgene%5D+AND+%22renal+glucosuria%22%5Bdisease%2Fphenotype%5D+AND+%28pathogenic%5Bclinical+significance%5D%29&retmax=100&retmode=json'})
genes={'SLC5A2':'ENSG00000140675.12','SLC5A1':'ENSG00000100170.9','NPPA':'ENSG00000175206.10','PDZK1IP1':'ENSG00000162366.7'}
for g,ens in genes.items():
 urls[g+'_tpm']='https://gtexportal.org/api/v2/expression/medianGeneExpression?datasetId=gtex_v8&gencodeId='+ens
for s in json.loads((root/'gwasmeta').read_text())['_embedded']['studies']:
 k=s['accessionId']
 if k in ['GCST90668010','GCST90654628','GCST90726620','GCST90728698','GCST90477960','GCST90668011']:
  print(k,s['reportedTrait'],s['initialSampleDescription']); urls[k]='https'+s['summaryStatistics'][4:]+'/'
def work(x):
 k,u=x
 try:
  r=requests.get(u,timeout=45); print(k,r.status_code,len(r.content));
  if r.ok:(root/k).write_bytes(r.content)
  if k.startswith('GCST'):print(k,re.findall(r'href="([^"?/][^"]+)"',r.text))
 except Exception as e:print(k,e)
with concurrent.futures.ThreadPoolExecutor(16) as p:list(p.map(work,urls.items()))
