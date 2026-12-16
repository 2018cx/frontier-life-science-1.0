#!/usr/bin/env python3
import json,sys,pandas as pd,numpy as np
from scipy import stats
sys.path.insert(0,'/app/analysis/data/pyliftover-0.4.1')
from pyliftover import LiftOver
root='/app/analysis/data/'
lo=LiftOver(root+'hg38ToHg19.over.chain.gz')
ind=json.load(open(root+'gtex_gtex_v8_independentEqtl.json'))['data']
names=['MarkerName','Allele1','Allele2','Freq1','Effect','StdErr','P','TotalSampleSize','N_effective']
gwas={}
for trait in ['SBP','DBP','PP']:
 p=root+f'gwas_CACNA1C_{trait}_hg19.tsv'; first=open(p).readline().split()[0]
 d=pd.read_csv(p,sep=r'\s+',header=0 if first=='MarkerName' else None,names=None if first=='MarkerName' else names)
 d['pos']=d.MarkerName.str.split(':').str[1].astype(int); d['a1']=d.Allele1.str.upper(); d['a2']=d.Allele2.str.upper(); gwas[trait]=d
rows=[]
for r in ind:
 if r['tissueSiteDetailId'] not in ['Artery_Aorta','Artery_Tibial']: continue
 vid=r['variantId']; _,pos,ref,alt,_=vid.split('_'); pos=int(pos); m=lo.convert_coordinate('chr12',pos); pos19=int(m[0][1])
 n=387 if r['tissueSiteDetailId']=='Artery_Aorta' else 584
 t=stats.norm.isf(r['pValue']/2); se_x=abs(r['nes'])/t; F=t*t
 for trait,d in gwas.items():
  x=d[(d.pos==pos19)&(((d.a1==alt)&(d.a2==ref))|((d.a1==ref)&(d.a2==alt)))]
  if len(x)!=1: continue
  y=x.iloc[0]; sign=1 if y.a1==alt else -1; beta_y=y.Effect*sign; se_y=y.StdErr
  ratio=beta_y/r['nes']; se_ratio=np.sqrt((se_y**2/r['nes']**2)+(beta_y**2*se_x**2/r['nes']**4)); z=ratio/se_ratio; p=2*stats.norm.sf(abs(z))
  rows.append({'tissue':r['tissueSiteDetailId'],'variant':vid,'rsid':r['snpId'],'pos19':pos19,'ref':ref,'alt':alt,'eqtl_n':n,'eqtl_beta_alt':r['nes'],'eqtl_se':se_x,'eqtl_p':r['pValue'],'eqtl_F':F,'trait':trait,'gwas_beta_alt':beta_y,'gwas_se':se_y,'gwas_p':y.P,'wald_ratio':ratio,'wald_se':se_ratio,'wald_p':p})
out=pd.DataFrame(rows); print(out.to_string(index=False)); out.to_csv('/app/analysis/results/independent_eqtl_wald_ratios.tsv',sep='\t',index=False)
