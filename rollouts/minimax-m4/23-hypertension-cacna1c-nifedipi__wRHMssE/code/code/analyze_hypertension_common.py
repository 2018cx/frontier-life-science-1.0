#!/usr/bin/env python3
import pandas as pd,numpy as np,json
from scipy import stats
root='/app/analysis/data/'
h=pd.read_csv(root+'gwas_hypertension_CACNA1C_UKB_hg19.tsv',sep='\t')
h=h.replace([np.inf,-np.inf],np.nan).dropna(subset=['beta','standard_error','p_value']); h=h[h.standard_error>0]
lead=h.loc[h.p_value.idxmin()]
print('UKB hypertension locus variants',len(h),'lead',lead.to_dict(),'n p<5e-8',int((h.p_value<5e-8).sum()),'n p<1e-5',int((h.p_value<1e-5).sum()))
print(h.sort_values('p_value').head(20)[['variant_id','base_pair_location','effect_allele','other_allele','effect_allele_frequency','beta','standard_error','p_value']].to_string(index=False))
names=['MarkerName','Allele1','Allele2','Freq1','Effect','StdErr','P','TotalSampleSize','N_effective']
for trait in ['SBP','DBP','PP']:
 p=root+f'gwas_CACNA1C_{trait}_hg19.tsv'; first=open(p).readline().split()[0]
 d=pd.read_csv(p,sep=r'\s+',header=0 if first=='MarkerName' else None,names=None if first=='MarkerName' else names)
 d['pos']=d.MarkerName.str.split(':').str[1].astype(int); d['a1']=d.Allele1.str.upper(); d['a2']=d.Allele2.str.upper()
 h['a1']=h.effect_allele.str.upper(); h['a2']=h.other_allele.str.upper(); h['pos']=h.base_pair_location
 same=d.merge(h,left_on=['pos','a1','a2'],right_on=['pos','a1','a2'])
 flip=d.merge(h,left_on=['pos','a1','a2'],right_on=['pos','a2','a1'])
 flip['beta']=-flip.beta
 m=pd.concat([same,flip],ignore_index=True).drop_duplicates(subset=['pos','a1','a2'])
 m['z_bp']=m.Effect/m.StdErr; m['z_htn']=m.beta/m.standard_error
 print('\n',trait,'shared variants',len(m),'Pearson z',stats.pearsonr(m.z_bp,m.z_htn),'Spearman',stats.spearmanr(m.z_bp,m.z_htn))
 sig=m[m.P<5e-8]
 print('BP p<5e-8 shared',len(sig),'same sign',int((np.sign(sig.z_bp)==np.sign(sig.z_htn)).sum()),'HTN p<0.05',int((sig.p_value<0.05).sum()),'HTN p<5e-8',int((sig.p_value<5e-8).sum()))
 for pos in [2434419,2436837,2438810,2521579]:
  x=m[m.pos==pos]
  print('position',pos,x[['pos','a1','a2','Effect','P','beta','p_value','z_bp','z_htn']].to_dict('records'))
# credible-set lookup
cs=json.load(open('/app/analysis/results/gwas_locus_summary.json'))
for trait in ['SBP','DBP','PP']:
 pos=set(cs[trait]['cs95_w0.4']['positions'])
 x=h[h.pos.isin(pos)]
 print('\n',trait,'95% credible positions represented in hypertension',len(x),'of',len(pos),'HTN p<0.05',int((x.p_value<0.05).sum()),'min p',x.p_value.min() if len(x) else None)
