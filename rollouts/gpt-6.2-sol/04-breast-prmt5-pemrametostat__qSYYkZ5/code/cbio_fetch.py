import requests,concurrent.futures,pathlib,json
D=pathlib.Path('/app/data/raw'); p='ccle_broad_2019'; host='https://www.cbioportal.org/api/molecular-profiles/'+p+'_'; dt={'esr1':('rna_seq_mrna',2099),'rb1':('rna_seq_mrna',5925),'mtap':('rna_seq_mrna',4507),'rb1cna':('cna',5925),'mtapcna':('cna',4507),'rb1prot':('protein_quantification',5925),'rb1mut':('mutations',5925),'mtapmut':('mutations',4507)}
def get(x):
 k,(profile,gene)=x; end='mutations' if profile=='mutations' else 'molecular-data'; r=requests.get(host+profile+'/'+end,params={'sampleListId':p+'_all','entrezGeneId':gene,'projection':'SUMMARY'},timeout=30);r.raise_for_status();j=r.json();(D/f'ccle_{k}.json').write_bytes(r.content); print(k,len(j),[(q['sampleId'],q.get('value'),q.get('mutationType')) for q in j if q['sampleId'].endswith('_BREAST')][:6],flush=True)
with concurrent.futures.ThreadPoolExecutor() as ex:list(ex.map(get,dt.items()))
