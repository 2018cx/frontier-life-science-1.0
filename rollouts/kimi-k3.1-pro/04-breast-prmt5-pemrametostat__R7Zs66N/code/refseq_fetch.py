from pathlib import Path
import requests,json
r=requests.post('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi',params={'db':'gene','term':'10419[uid]','retmode':'json'},timeout=25)
print('SEARCH',r.status_code,len(r.content),r.text[:600])
# NCBI efetch is direct annotation by stable accession, no prose conclusion
r=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi',params={'db':'gene','id':'10419','retmode':'xml'},timeout=45)
print('FETCH',r.status_code,len(r.content));Path('/app/analysis/geo/ncbi_prmt5.xml').write_bytes(r.content)
import xml.etree.ElementTree as ET
e=ET.fromstring(r.content)
for x in e.iter('Gene-commentary_accession'):
 if x.text:print('ACCESSION',x.text,ET.tostring(x.getparent(),encoding='unicode')[:500] if False else '')
for x in e.iter('Gene-commentary'):
 acc=x.findtext('Gene-commentary_accession')
 typ=x.find('Gene-commentary_type')
 if typ is not None and typ.attrib.get('value')=='mRNA' and acc:
  print('MRNA',acc,x.findtext('Gene-commentary_version'),x.findtext('Gene-commentary_text'))
