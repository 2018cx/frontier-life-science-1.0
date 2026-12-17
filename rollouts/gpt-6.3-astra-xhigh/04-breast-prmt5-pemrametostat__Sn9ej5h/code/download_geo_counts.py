import requests,os
os.makedirs('/app/analysis/data/geo_counts',exist_ok=True)
files=[]
for gsm,name in [('GSM7548847','MCF7_WT1'),('GSM7548848','MCF7_WT2'),('GSM7548849','MCF7_WT3'),('GSM7548850','MCF7_RBKO1'),('GSM7548851','MCF7_RBKO2'),('GSM7548852','MCF7_RBKO3'),('GSM7548853','T47D_WT1'),('GSM7548854','T47D_WT2'),('GSM7548855','T47D_WT3'),('GSM7548856','T47D_RBKO1'),('GSM7548857','T47D_RBKO2'),('GSM7548858','T47D_RBKO3'),('GSM7548859','MCF7_RBKO_siNC1'),('GSM7548860','MCF7_RBKO_siNC2'),('GSM7548861','MCF7_RBKO_siNC3'),('GSM7548862','MCF7_RBKO_siPRMT5_1'),('GSM7548863','MCF7_RBKO_siPRMT5_2'),('GSM7548864','MCF7_RBKO_siPRMT5_3'),('GSM7548865','T47D_RBKO_siNC1'),('GSM7548866','T47D_RBKO_siNC2'),('GSM7548867','T47D_RBKO_siNC3'),('GSM7548868','T47D_RBKO_siPRMT5_1'),('GSM7548869','T47D_RBKO_siPRMT5_2'),('GSM7548870','T47D_RBKO_siPRMT5_3')]:
 url=f'https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM7548nnn/{gsm}/suppl/{gsm}_' + (('MCF-7_WT' if name.startswith('MCF7_WT') else 'MCF-7_RBKO' if name.startswith('MCF7_RBKO') else 'T47D_WT' if name.startswith('T47D_WT') else 'T47D_RBKO'))
 # find the precise generated GEO filename by querying ftp dir; it has original labels
 page=requests.get(f'https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM7548nnn/{gsm}/suppl/',timeout=30).text
 import re
 match=re.search(r'href="([^"]+gene_counts\.txt\.gz)"',page)
 if not match: raise RuntimeError((gsm,page[:500]))
 url='https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM7548nnn/'+gsm+'/suppl/'+match.group(1)
 p=f'/app/analysis/data/geo_counts/{gsm}_{name}.txt.gz'
 if not os.path.exists(p) or os.path.getsize(p)==0:
  r=requests.get(url,timeout=60);r.raise_for_status();open(p,'wb').write(r.content)
 print(gsm,name,os.path.getsize(p),url,flush=True)
