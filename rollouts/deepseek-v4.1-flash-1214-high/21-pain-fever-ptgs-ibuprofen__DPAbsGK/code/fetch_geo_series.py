import requests, time
for g,label in [('GSE199231','hypothalamus_NSAI'),('GSE34673','hypothalamus_IL6')]:
 d=requests.get(f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={g}&targ=self&form=text&view=brief',timeout=60).text
 open(f'/app/analysis/{g}_brief.txt','w').write(d)
 print('\n###',g,len(d))
 for l in d.splitlines():
  if l.startswith(('^SAMPLE','!Sample_title','!Sample_geo_accession','!Sample_source_name','!Sample_characteristics','!Sample_treatment_protocol','!Sample_growth_protocol','!Sample_supplementary_file')):
   print(l[:300])
