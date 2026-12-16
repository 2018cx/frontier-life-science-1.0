from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import json, math, re
import pandas as pd
import pysam
A=Path(__file__).resolve().parent
BASE='https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/'
GENES=['CALCA','CALCB','CALCRL','RAMP1','TRPM8']
TRAITS=['G6_MIGRAINE','G6_MIGRAINE_NO_AURA','G6_MIGRAINE_WITH_AURA']
WIN=[0,100_000,250_000,500_000]
def genes(build):
 out={}
 for g in GENES:
  x=json.loads((A/f'ensembl_{g}{"_38" if build==38 else ""}.json').read_text());assert x['assembly_name']==f'GRCh{build}'
  out[g]=(str(x['seq_region_name']),x['start'],x['end'])
 return out
def fin(t):
 path=A/f'{t}_regional.tsv.gz'
 if path.exists():
  return pd.read_csv(path,sep='\t',dtype={'chrom':str})
 name=f'finngen_R12_{t}.gz'; chunks=[]
 with pysam.TabixFile(BASE+name,index=str(A/'indexes'/f'{name}.tbi')) as tab:
  for c,s,e in genes(38).values():
   chunks.extend(x.split('\t') for x in tab.fetch(c,s-WIN[-1]-1,e+WIN[-1]))
  d=pd.DataFrame(chunks,columns=tab.header[0].lstrip('#').split('\t')).drop_duplicates(subset=['chrom','pos','ref','alt'])
 d=d.rename(columns={'rsids':'id','nearest_genes':'annotation','pval':'p','sebeta':'se','af_alt':'eaf','alt':'ea','ref':'oa'})
 d=d.astype({k:float for k in ['p','beta','se','eaf']}).astype({'pos':int}); d.to_csv(path,sep='\t',index=False)
 return d
def ihgc(name):
 d=pd.read_csv(A/(name+'.download'),sep='\t',dtype={'chromosome':str}).rename(columns={'rs_number':'id','chromosome':'chrom','position':'pos','reference_allele':'ea','other_allele':'oa','p.value':'p','p-value':'p'})
 return d

def one(name,d,build):
 summaries=[]
 for g,(c,s,e) in genes(build).items():
  for w in WIN:
   q=d[(d.chrom==c)&d.pos.between(s-w,e+w)&d.eaf.between(.01,.99)&d.p.notna()].sort_values('p')
   info={'dataset':name,'gene':g,'flank':w,'start':s-w,'end':e+w,'n_rows':len(q)}
   if len(q):
    a=q.iloc[0]; info.update(a[[c for c in ('chrom','pos','id','ea','oa','annotation','eaf','p','beta','se','i2','effects') if c in a]].to_dict()); info['OR']=math.exp(a.beta); info['OR_low']=math.exp(a.beta-1.96*a.se); info['OR_high']=math.exp(a.beta+1.96*a.se)
    if build==38: info['p_within_window_bonf']=min(1,len(q)*a.p)
   summaries.append(info)
 return summaries

def main():
 with ThreadPoolExecutor() as p: ff=dict(zip(TRAITS,p.map(fin,TRAITS)))
 names=['ihgc2022','ihgc2016','ihgc2016_MA','ihgc2016_MO']; ih={n:ihgc(n) for n in names}
 for n,d in ih.items(): print(n,'TOTAL',len(d),'max_p',d.p.max())
 out=pd.DataFrame(sum([one(n,d,38) for n,d in ff.items()]+[one(n,d,37) for n,d in ih.items()],[]))
 out.to_csv(A/'locus_summary.tsv',index=False,sep='\t'); print(out[['dataset','gene','flank','n_rows','id','pos','annotation','p','p_within_window_bonf']].to_string(index=False))
 ds=ih['ihgc2022']; _,s,e=genes(37)['CALCA']; sel=ds[(ds.chrom=='11')&ds.pos.between(s-500_000,e+500_000)&ds.eaf.between(.01,.99)].copy()
 sel['distance']=sel.pos.map(lambda v:max(s-v,v-e,0)); print('IHGC CALCA CLOSEST AND LEADS',sel.sort_values('distance').head(5).to_string(index=False),sel.sort_values('p').head(5).to_string(index=False),sep='\n')
 # Show allele strings for the anchor lookups, including multiallelic records.
 anchor=['rs1003194','rs1573541','rs3061019','rs11172113','rs10166942']+list(sel.sort_values('distance').id.head(3)); seen=set()
 for v in anchor:
  if v in seen:continue
  seen.add(v); print('\nANCHOR',v)
  for name,d in {**ih,**ff}.items():
   q=d[d.id.map(lambda x:v in re.split(r'[;,]',str(x)))];
   if len(q): print(name,q[['id','chrom','pos','ea','oa','eaf','beta','se','p']].to_string(index=False,header=False))
 print('\nALLELE-ALIGNED ANCHORS')
 for v in ['rs5242','rs1003194']:
  discovery=ds[ds.id==v].iloc[0]
  for name,d in {'ihgc2022':ds,**ff}.items():
   row=d[d.id==v].iloc[0]
   alleles=(row.ea,row.oa); target=(discovery.ea,discovery.oa)
   if alleles == target:
    beta=row.beta
   elif alleles[::-1] == target:
    beta=-row.beta
   else:
    raise ValueError((v,name,alleles,target))
   ci=[math.exp(beta+z*row.se) for z in (0,-1.96,1.96)]
   print(v,name,target,'beta',beta,'OR and 95% CI',*[round(x,5) for x in ci],'p',row.p)
 print('\nFINNGEN INCLUDING LOW-FREQUENCY VARIANTS, ±500 KB')
 for name,d in ff.items():
  for g,(c,s,e) in genes(38).items():
   row=d[(d.chrom==c)&d.pos.between(s-500_000,e+500_000)].sort_values('p').iloc[0]
   print(name,g,row.id,'p',row.p,'effect allele frequency',row.eaf)
if __name__=='__main__':main()
