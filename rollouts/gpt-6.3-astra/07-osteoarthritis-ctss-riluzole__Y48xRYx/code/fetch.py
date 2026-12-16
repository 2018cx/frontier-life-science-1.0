import requests,concurrent.futures as cf,os
os.chdir('/app/analysis')
def fetch(t):
 f,u=t
 try:
  r=requests.get(u,timeout=60,stream=True);print(f,r.status_code,r.headers.get('Content-Length'),flush=True)
  if r.ok:
   with open(f,'wb') as h:
    for c in r.iter_content(262144):h.write(c)
 except Exception as e: print(f,e)
def batch(d):list(cf.ThreadPoolExecutor(8).map(fetch,d.items()))
def geo(i,s='suppl/') :return f'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE{str(i)[:-3]}nnn/GSE{i}/{s}'
if __name__=='__main__':batch({**{str(i):geo(i) for i in [104782,169454,152805,114007,51588,57218,220243,210749,129147,168505,8077,130347]},**{i+'.pdb':f'https://files.rcsb.org/download/{i}.pdb' for i in ['2FQ9','1MS6','2HH5','3IEJ','4P6G','2OP3']},'ril.sdf':'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/5070/SDF','ctss':'https://rest.uniprot.org/uniprotkb/P25774.json'})
