import sys, os, json, time, hashlib
sys.path.insert(0,'/app/analysis'); import net; net.install()
import requests
RAW='/app/analysis/raw'; os.makedirs(RAW,exist_ok=True)
manifest=[]
def save(url,path,method='get',**kw):
 r=getattr(requests,method)(url,timeout=90,**kw)
 print(path,r.status_code,len(r.content),r.url)
 if r.status_code!=200: print(r.text[:500]); return None
 p=os.path.join(RAW,path); os.makedirs(os.path.dirname(p),exist_ok=True); open(p,'wb').write(r.content)
 manifest.append({'file':path,'url':url,'final_url':r.url,'status':r.status_code,'bytes':len(r.content),'sha256':hashlib.sha256(r.content).hexdigest()})
 return r
# Canonical and key human protease/cascade/HAE proteins
acc={'KLKB1':'P03952','F12':'P00748','KNG1':'P01042','PLG':'P00747','SERPING1':'P05155','KLK1':'P06870','KLK2':'P20151','F11':'P03951','F9':'P00740','F10':'P00742','F7':'P08709','F2':'P00734','PRSS1':'P07477','ACE':'P12821','HGF':'P14210','ANGPT1':'Q15389','MYOF':'Q9NZM1'}
for name,a in acc.items(): save(f'https://rest.uniprot.org/uniprotkb/{a}.json',f'uniprot/{name}_{a}.json')
# RCSB searches using exact full text labels and species/homolog searches
queries={
 'rcsb_lanadelumab': {'query':{'type':'terminal','service':'full_text','parameters':{'value':'lanadelumab'}},'return_type':'entry','request_options':{'paginate':{'start':0,'rows':100}}},
 'rcsb_plasma_kallikrein': {'query':{'type':'terminal','service':'full_text','parameters':{'value':'plasma kallikrein'}},'return_type':'entry','request_options':{'paginate':{'start':0,'rows':200}}},
 'rcsb_DX2930': {'query':{'type':'terminal','service':'full_text','parameters':{'value':'DX-2930'}},'return_type':'entry','request_options':{'paginate':{'start':0,'rows':100}}},
 'rcsb_KLKB1': {'query':{'type':'terminal','service':'full_text','parameters':{'value':'KLKB1'}},'return_type':'entry','request_options':{'paginate':{'start':0,'rows':200}}},
}
for n,b in queries.items(): save('https://search.rcsb.org/rcsbsearch/v2/query',f'rcsb_search/{n}.json',method='post',json=b)
open('/app/analysis/raw/manifest.json','w').write(json.dumps(manifest,indent=2))
