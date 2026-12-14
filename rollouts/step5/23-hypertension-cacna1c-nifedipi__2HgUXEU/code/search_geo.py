import requests,json,time,xml.etree.ElementTree as ET
base='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
terms={
'cav12_vsm':'CACNA1C AND (vascular smooth muscle)',
'cav1_2_bp':'(Cav1.2 OR CACNA1C) AND (blood pressure OR hypertension)',
'cacna1c_crispr':'CACNA1C AND CRISPR',
'cacna1c_sirna':'CACNA1C AND siRNA',
'cacna1c_vsmc':'(Cav1.2 OR CACNA1C) AND (VSMC OR smooth muscle cell)',
}
s=requests.Session(); s.headers.update({'User-Agent':'evidence-rebuild/1.0'})
for name,term in terms.items():
 r=s.get(base+'esearch.fcgi',params={'db':'gds','term':term,'retmode':'json','retmax':100},timeout=60); r.raise_for_status(); x=r.json()['esearchresult']
 ids=x['idlist']; print('\n===',name,'count',x['count'],'ids',ids,'===')
 if ids:
  r=s.get(base+'esummary.fcgi',params={'db':'gds','id':','.join(ids),'retmode':'json'},timeout=60); r.raise_for_status()
  json.dump(r.json(),open('/app/data/geo_'+name+'.json','w'),indent=2)
  for uid in ids:
   doc=r.json()['result'].get(uid,{})
   print(uid,'|',doc.get('accession'),'|',doc.get('gdsType'),'|',doc.get('taxon'),'|',doc.get('title'),'|',doc.get('summary'))
 time.sleep(.4)
