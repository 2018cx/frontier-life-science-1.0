import requests,concurrent.futures
url='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
terms=['asthma AND (IL13 OR IL-13) AND epithelial','(IL4R OR dupilumab) AND (epithelial OR IL13)','(IL4R OR Il4ra) AND asthma AND (knockout OR deficiency)']
def run(t):
 ids=requests.get(url+'esearch.fcgi',params={'db':'gds','term':t,'retmode':'json','retmax':85},timeout=14).json()['esearchresult']['idlist']; ids=[i for i in ids if i.startswith('200')]; j=requests.get(url+'esummary.fcgi',params={'db':'gds','id':','.join(ids),'retmode':'json'},timeout=14).json()['result']; print(t,[(j[i]['accession'],j[i]['title']) for i in j['uids']],flush=True)
with concurrent.futures.ThreadPoolExecutor(3) as p: list(p.map(run,terms))
