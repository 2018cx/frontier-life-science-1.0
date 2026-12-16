from pathlib import Path
import requests,concurrent.futures,pandas as pd,gzip,json
from pyliftover import LiftOver
T=Path('analysis/tables');R=Path('data/raw'); L=LiftOver(gzip.open(R/'chain','rb'))
want={41890929:'rs12939810',41909233:'rs2304496',41870918:'rs2353029',41925424:'rs9905315',41921511:'rs4796621',41876010:'rs34667330'}
coords={}
with gzip.open(T/'chr17.tsv.gz','rt') as f:
 for l in f:
  if l.startswith('#'):continue
  a=l.split('\t',6); rs=a[2];
  if rs in want.values():
   conv=L.convert_coordinate('chr17',int(a[1])-1)
   if conv and want.get(conv[0][1]+1)==rs:coords[rs]=(a[1],a[3],a[4]);
print('lookups',coords,flush=True)
def get(z):
 rs,(pos,ref,alt)=z
 try:
  r=requests.get(f'https://pheweb.org/UKB-SAIGE/api/variant/17-{pos}-{ref}-{alt}',timeout=12);r.raise_for_status();j=r.json();(R/(rs+'_SAIGE.json')).write_bytes(r.content);print(rs,j['consequence'],j['ref'],j['alt'],flush=True)
  return [dict(rs=rs,pos37=int(pos),ref=ref,alt=alt,**x) for x in j['phenos'] if x['phenocode'] in ['411','411.2','411.4']]
 except Exception as e:print(rs,e,flush=True);return []
with concurrent.futures.ThreadPoolExecutor(8) as e:rows=[r for rs in e.map(get,coords.items()) for r in rs]
if rows:
 d=pd.DataFrame(rows);d.to_csv(T/'UKB_SAIGE_lookup.tsv',sep='\t',index=False);print(d[['rs','pos37','ref','alt','phenocode','phenostring','num_cases','num_controls','beta','sebeta','pval','trait_is_bad']].to_string(index=False))
