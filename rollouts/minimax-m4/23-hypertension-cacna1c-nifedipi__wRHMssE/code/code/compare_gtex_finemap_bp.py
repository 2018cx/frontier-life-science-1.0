#!/usr/bin/env python3
import json,sys,pandas as pd
sys.path.insert(0,'/app/analysis/data/pyliftover-0.4.1')
from pyliftover import LiftOver
lo=LiftOver('/app/analysis/data/hg38ToHg19.over.chain.gz')
x=json.load(open('/app/analysis/data/gtex_v8_finemap_CACNA1C_Artery_Tibial.json'))['data']
names=['MarkerName','Allele1','Allele2','Freq1','Effect','StdErr','P','TotalSampleSize','N_effective']
g={}
for t in ['SBP','DBP','PP']:
 p=f'/app/analysis/data/gwas_CACNA1C_{t}_hg19.tsv';first=open(p).readline().split()[0];d=pd.read_csv(p,sep=r'\s+',header=0 if first=='MarkerName' else None,names=None if first=='MarkerName' else names);d['pos']=d.MarkerName.str.split(':').str[1].astype(int);d['a1']=d.Allele1.str.upper();d['a2']=d.Allele2.str.upper();g[t]=d
rows=[]
for r in x:
 _,pos,ref,alt,_=r['variantId'].split('_'); pos=int(pos); m=lo.convert_coordinate('chr12',pos); pos19=int(m[0][1]); row={'set':r['setId'],'pip':r['pip'],'variant':r['variantId'],'pos19':pos19}
 for t,d in g.items():
  z=d[(d.pos==pos19)&(((d.a1==alt)&(d.a2==ref))|((d.a1==ref)&(d.a2==alt)))]
  row[t+'_p']=z.P.iloc[0] if len(z) else None
 rows.append(row)
out=pd.DataFrame(rows);print(out.to_string(index=False));print('\n95% PIP sets')
for s,g2 in out.groupby('set'):
 g2=g2.sort_values('pip',ascending=False); cs=g2[g2.pip.cumsum()<=0.95]
 print('set',s,'n',len(g2),'sum',g2.pip.sum(),'95% n',len(cs),'range',cs.pos19.min(),cs.pos19.max(),'SBP minp',cs.SBP_p.min(),'DBP minp',cs.DBP_p.min(),'PP minp',cs.PP_p.min())
out.to_csv('/app/analysis/results/gtex_v8_tibial_finemap_bp_overlap.tsv',sep='\t',index=False)
