import subprocess,json,urllib.parse
base='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
out={}
for gene in ['ATP4A','ATP4B']:
 for disease in ['gastroesophageal reflux','GERD','peptic ulcer']:
  term=f'{gene}[gene] AND "{disease}"[All Fields]'
  u=base+'esearch.fcgi?db=clinvar&term='+urllib.parse.quote(term)+'&retmax=10&retmode=json'
  j=json.loads(subprocess.check_output(['curl','-sS','--max-time','30','--resolve','eutils.ncbi.nlm.nih.gov:443:130.14.29.110',u]))
  out[f'{gene} / {disease}']={'count':int(j['esearchresult']['count']),'ids':j['esearchresult']['idlist']}
json.dump(out,open('/app/analysis/clinvar_disease_results.json','w'),indent=2)
print(json.dumps(out,indent=2))
