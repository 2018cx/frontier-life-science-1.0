import json,time,pathlib,requests,csv
root=pathlib.Path('/app/data'); out=pathlib.Path('/app/analysis')
eq=json.load(open(root/'gtex_CACNA1C_eqtl_v8.json'))
rows=[]
for tissue,x in eq.items():
 for d in x.get('data',[]): rows.append({'tissue':tissue,**d})
byid={}
for r in rows: byid.setdefault(r['snpId'],r)
ids=sorted(byid)
print('unique_eqtl_rsids',len(ids),flush=True)
s=requests.Session();s.headers.update({'User-Agent':'evidence-rebuild/1.0'})
mapped={}
for i,rsid in enumerate(ids):
 r0=byid[rsid]; chrom=r0['chromosome'].replace('chr',''); start=int(r0['pos'])
 val=None
 for attempt in range(4):
  try:
   r=s.get(f'https://grch37.rest.ensembl.org/variation/human/{rsid}',params={'content-type':'application/json'},timeout=(20,90))
   if r.status_code==200: val=r.json();break
   if r.status_code==400: break
   r.raise_for_status()
  except Exception as e: print(rsid,'retry',attempt,type(e).__name__,str(e)[:100],flush=True);time.sleep(2**attempt)
 if val is None:
  url=f'https://rest.ensembl.org/map/human/GRCh38/{chrom}:{start}:{start}/GRCh37'
  for attempt in range(4):
   try:
    r=s.get(url,params={'content-type':'application/json'},timeout=(20,90));r.raise_for_status();val={'coordinate_map':r.json(),'source':'coordinate_liftover'};break
   except Exception as e: print(rsid,'map retry',attempt,type(e).__name__,str(e)[:100],flush=True);time.sleep(2**attempt)
 mapped[rsid]=val
 json.dump(mapped,open(root/'gtex_eqtl_rsid_grch37.json','w'),indent=2)
 print(rsid,'ok' if val else 'FAILED',flush=True)
 time.sleep(.1)
flat=[]
for r in rows:
 m=mapped.get(r['snpId']) or {}; maps=[x for x in m.get('mappings',[]) if x.get('assembly_name')=='GRCh37' and x.get('seq_region_name')=='12']
 x=dict(r)
 if maps:
  x.update({'grch37_start':maps[0]['start'],'grch37_end':maps[0]['end'],'allele_string':maps[0].get('allele_string'),'ancestral_allele':maps[0].get('ancestral_allele'),'minor_allele':m.get('minor_allele'),'most_severe_consequence':m.get('most_severe_consequence'),'mapping_source':'rsid'})
 elif m.get('coordinate_map'):
  cm=m['coordinate_map'][0] if isinstance(m['coordinate_map'],list) else m['coordinate_map']
  x.update({'grch37_start':cm.get('start'),'grch37_end':cm.get('end'),'allele_string':r['variantId'].split('_')[-2]+'/'+r['variantId'].split('_')[-1],'ancestral_allele':None,'minor_allele':None,'most_severe_consequence':None,'mapping_source':'coordinate_liftover'})
 flat.append(x)
with open(out/'gtex_eqtl_mapped_grch37.tsv','w') as f:
 w=csv.DictWriter(f,fieldnames=sorted(set().union(*(r.keys() for r in flat))),delimiter='\t');w.writeheader();w.writerows(flat)
for x in flat: print(x['tissue'],x['snpId'],x.get('grch37_start'),x['variantId'],x['pValue'],x['nes'],x.get('most_severe_consequence'),flush=True)
for attempt in range(4):
 try:
  r=s.get('https://grch37.rest.ensembl.org/lookup/symbol/homo_sapiens/CACNA1C',params={'content-type':'application/json'},timeout=60);r.raise_for_status();gene=r.json();json.dump(gene,open(root/'ensembl_CACNA1C_grch37.json','w'),indent=2);print('GENE_GRCH37',gene,flush=True);break
 except Exception as e: print('gene retry',attempt,type(e).__name__,str(e)[:100],flush=True);time.sleep(2**attempt)
