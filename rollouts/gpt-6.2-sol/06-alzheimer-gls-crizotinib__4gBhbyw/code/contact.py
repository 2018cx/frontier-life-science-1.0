import requests, numpy as np, pathlib, concurrent.futures,collections
p=pathlib.Path('data/raw')
items={'2WGJ':['VGH'],'2XP2':['VGH'],'3CZD':['GLU'],'3UO9':['04A'],'5JYO':['63J']}
def inspect(q):
 pid,ligs=q; u='https://files.rcsb.org/download/'+pid+'.pdb'; r=requests.get(u,timeout=40);r.raise_for_status();(p/(pid+'.pdb')).write_text(r.text)
 protein=[];lig=collections.defaultdict(list)
 for l in r.text.splitlines():
  if not l.startswith(('ATOM  ','HETATM')) or l[76:78].strip() in ('H','D'): continue
  aa=l[17:20].strip(); atom=l[12:16].strip(); chain=l[21]; n=l[22:27].strip(); xyz=[float(l[s:s+8]) for s in (30,38,46)]
  if l.startswith('ATOM'): protein.append((aa,chain,n,atom,xyz))
  elif aa in ligs:lig[(aa,chain,n)].append((atom,xyz))
 x=np.array([a[-1] for a in protein]); out=[]
 for k,v in lig.items():
  z=np.array([a[1] for a in v]); d=np.sqrt(((x[:,None,:]-z[None,:,:])**2).sum(2)); ix=np.unravel_index(d.argmin(),d.shape); contacts=sorted({(a[1],a[2],a[0]) for a,dd in zip(protein,d.min(1)) if dd<=4.0});out.append((k,len(v),round(d[ix],3),protein[ix[0]][:4],v[ix[1]][0],len(contacts),contacts))
 return pid,out
with concurrent.futures.ThreadPoolExecutor() as e:
 for entry,o in e.map(inspect,items.items()):print(entry,*o,sep='\n')
