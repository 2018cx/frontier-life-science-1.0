import sys;sys.path.insert(0,'/app/analysis');import net
import requests,time
for g in ['GSE242048','GSE162120','GSE36221','GSE161245','GSE23611','GSE76262','GSE43696','GSE63142','GSE67472']:
 u=f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={g}&targ=self&form=text&view=full'
 r=requests.get(u,timeout=60)
 print('\n########',g,r.status_code,len(r.content))
 open(f'/app/analysis/data/{g}_soft_meta.txt','wb').write(r.content)
 # print sample title, source, char, treatment, platform, supp file lines
 for line in r.text.splitlines():
  if line.startswith(('!Series_title','!Series_summary','!Series_overall_design','!Series_platform_id','!Series_relation','!Sample_geo_accession','!Sample_title','!Sample_source_name_ch1','!Sample_characteristics_ch1','!Sample_treatment_protocol_ch1','!Sample_platform_id','!Series_supplementary_file')):
   print(line[:1000])
