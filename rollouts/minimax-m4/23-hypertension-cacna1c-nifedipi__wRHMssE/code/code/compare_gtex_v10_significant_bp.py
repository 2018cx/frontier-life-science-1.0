#!/usr/bin/env python3
import json,sys,pandas as pd,numpy as np
sys.path.insert(0,'/app/analysis/data/pyliftover-0.4.1')
from pyliftover import LiftOver
lo=LiftOver('/app/analysis/data/hg38ToHg19.over.chain.gz')
x=json.load(open('/app/analysis/data/gtex_v10_association_singleTissueEqtl_CACNA1C.json'))['data']
names=['MarkerName','Allele1','Allele2','Freq1','Effect','StdErr','P','TotalSampleSize','N_effective']
g={}
for t in ['SBP','DBP','PP']:
 p=f'/app/analysis/data/gwas_CACNA1C_{t}_hg19.tsv';first=open(p).readline().split()[0];d=pd.read_csv(p,sep=r'\s+',header=0 if first=='MarkerName' else None,names=None if first=='MarkerName' else names);d['pos']=d.MarkerName.str.split(':').str[1].astype(int);d['a1']=d.Allele1.str.upper();d['a2']=d.Allele2.str.upper();g[t]=d
cs=json.load(open('/app/analysis/results/gwas_locus_summary.json'))
rows=[]
for r in x:
 if r['tissueSiteDetailId'] not in ['Artery_Aorta','Artery_Tibial']: continue
 _,pos,ref,alt,_=r['variantId'].split('_');pos=int(pos);pos19=int(lo.convert_coordinate('chr12',pos)[0][1]);row={'tissue':r['tissueSiteDetailId'],'variant':r['variantId'],'rsid':r['snpId'],'pos19':pos19,'eqtl_p':r['pValue'],'eqtl_nes':r['nes']}
 for t,d in g.items():
  z=d[(d.pos==pos19)&(((d.a1==alt)&(d.a2==ref))|((d.a1==ref)&(d.a2==alt)))]
  if len(z):
   sign=1 if z.a1.iloc[0]==alt else -1; row[t+'_p']=z.P.iloc[0]; row[t+'_beta_alt']=z.Effect.iloc[0]*sign; row[t+'_in_cs95']=pos19 in set(cs[t]['cs95_w0.4']['positions'])
  else: row[t+'_p']=np.nan;row[t+'_beta_alt']=np.nan;row[t+'_in_cs95']=False
 rows.append(row)
out=pd.DataFrame(rows);out.to_csv('/app/analysis/results/gtex_v10_significant_eqtl_bp_overlap.tsv',sep='\t',index=False)
for tissue,g2 in out.groupby('tissue'):
 print('\n',tissue,'significant eQTL variants',len(g2),'pos range',g2.pos19.min(),g2.pos19.max())
 for t in ['SBP','DBP','PP']:
  print(t,'min BP p',g2[t+'_p'].min(),'n p<0.05',(g2[t+'_p']<.05).sum(),'n in BP 95% set',g2[t+'_in_cs95'].sum())
 print(g2.sort_values('eqtl_p').head(15).to_string(index=False))
