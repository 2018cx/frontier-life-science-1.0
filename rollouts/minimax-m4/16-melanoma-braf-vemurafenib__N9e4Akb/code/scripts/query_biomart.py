import sys
sys.path.insert(0,'/app/analysis/scripts')
import dnsutil,requests
xml='''<?xml version="1.0" encoding="UTF-8"?><!DOCTYPE Query><Query virtualSchemaName="default" formatter="TSV" header="1" uniqueRows="1" count="" datasetConfigVersion="0.6"><Dataset name="hsapiens_gene_ensembl" interface="default"><Attribute name="ensembl_gene_id"/><Attribute name="external_gene_name"/><Attribute name="gene_biotype"/></Dataset></Query>'''
for host in ['https://www.ensembl.org','http://www.ensembl.org','https://asia.ensembl.org']:
 try:
  r=requests.get(host+'/biomart/martservice',params={'query':xml},timeout=300)
  print(host,r.status_code,len(r.content),r.headers.get('content-type'),r.text[:200])
  if r.status_code==200 and len(r.content)>1000:
   open('/app/analysis/data/ensembl_gene_map.tsv','wb').write(r.content);break
 except Exception as e:print(host,e)
