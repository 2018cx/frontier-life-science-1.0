import requests,json,pathlib,re
p=pathlib.Path('/app/data/GSE270837');p.mkdir(exist_ok=True)
s=requests.Session()
for fmt in ['reports','annot','raw']:
 r=s.get('https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi',params={'acc':'GSE270837','view':'quick','targ':fmt,'form':'text'},timeout=90)
 print(fmt,r.status_code,len(r.content),r.text[:1000]);p.joinpath(fmt+'.txt').write_text(r.text)
r=s.get('https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi',params={'acc':'GSE270837','targ':'self','form':'text','view':'full'},timeout=90)
p.joinpath('soft.txt').write_text(r.text)
print('SOFT',len(r.content));print(re.sub(r'\n!',' !',r.text)[:14000])
r=s.get('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE270nnn/GSE270837/',timeout=90)
print('FTP',r.status_code,len(r.content),r.text[:8000]);p.joinpath('ftp_index.html').write_text(r.text)
r=s.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi',params={'db':'gds','id':'200270837','retmode':'json'},timeout=90)
p.joinpath('esummary.json').write_bytes(r.content);print('esummary',r.text)
