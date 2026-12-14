import requests,json,time,pathlib,itertools
root=pathlib.Path('/app/data');out=pathlib.Path('/app/analysis')
aorta=['rs2283294','rs3819526','rs3819530','rs3819532','rs3819533','rs3819534','rs3819535','rs1544502','rs7979389','rs7295590','rs2283301']
tibial=['rs7970066','rs2283270','rs2283275','rs2238020','rs4765889']
pairs=[('rs2239046',x) for x in aorta+tibial]+[('rs55935819',x) for x in aorta+tibial]+[('rs2239079',x) for x in ['rs2239046','rs55935819','rs2283294','rs7970066']]
pops=['1000GENOMES:phase_3:CEU','1000GENOMES:phase_3:EUR','1000GENOMES:phase_3:ALL','1000GENOMES:phase_3:EAS']
s=requests.Session();s.headers.update({'User-Agent':'evidence-rebuild/1.0'})
res=[]
for a,b in pairs:
 for pop in pops:
  url=f'https://grch37.rest.ensembl.org/ld/human/pairwise/{a}/{b}'
  val=None
  for attempt in range(4):
   try:
    r=s.get(url,params={'population_name':pop,'content-type':'application/json'},timeout=(20,90))
    if r.status_code==200:val=r.json();break
    if r.status_code==400:break
    r.raise_for_status()
   except Exception as e:print(a,b,pop,'retry',attempt,type(e).__name__,str(e)[:100],flush=True);time.sleep(2**attempt)
  if val:
   for row in val:res.append({'variant1':a,'variant2':b,**row})
  print(a,b,pop,'ok' if val else 'NA',flush=True)
json.dump(res,open(out/'ld_key_pairs.json','w'),indent=2)
for r in res:print(r)
