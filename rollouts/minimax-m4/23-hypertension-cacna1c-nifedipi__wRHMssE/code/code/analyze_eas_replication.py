#!/usr/bin/env python3
import pandas as pd,numpy as np,json
from scipy import stats
p='/app/analysis/data/gwas_CACNA1C_SBP_EAS_hg19.tsv'
d=pd.read_csv(p,sep='\t')
d=d.replace([np.inf,-np.inf],np.nan).dropna(subset=['beta','standard_error','p_value']); d=d[d.standard_error>0]
lead=d.loc[d.p_value.idxmin()]
print('EAS SBP locus variants',len(d),'lead',lead.to_dict(),'n p<5e-8',int((d.p_value<5e-8).sum()),'n p<1e-5',int((d.p_value<1e-5).sum()))
print(d.sort_values('p_value').head(20).to_string(index=False))
# lookup exact European lead positions
for pos in [2434419,2436837,2438810,2521579]:
 x=d[d.base_pair_location==pos]
 print('position',pos,'EAS rows',x.to_dict('records'))
# correlation of signed Z at shared positions with European SBP
e=pd.read_csv('/app/analysis/data/gwas_CACNA1C_SBP_hg19.tsv',sep=r'\s+')
e['pos']=e.MarkerName.str.split(':').str[1].astype(int); e['a1']=e.Allele1.str.upper(); e['a2']=e.Allele2.str.upper()
d['a1']=d.effect_allele.str.upper(); d['a2']=d.other_allele.str.upper()
m=e.merge(d,left_on=['pos','a1','a2'],right_on=['base_pair_location','a1','a2'],suffixes=('_eur','_eas'))
m['z_eur']=m.Effect/m.StdErr; m['z_eas']=m.beta/m.standard_error
print('shared exact allele variants',len(m),'Pearson z',stats.pearsonr(m.z_eur,m.z_eas),'Spearman',stats.spearmanr(m.z_eur,m.z_eas))
# also harmonize flipped alleles
m2=e.merge(d,left_on=['pos','a1','a2'],right_on=['base_pair_location','a2','a1'],suffixes=('_eur','_eas'))
m2['z_eur']=m2.Effect/m2.StdErr; m2['z_eas']=-m2.beta/m2.standard_error
m3=pd.concat([m,m2],ignore_index=True).drop_duplicates(subset=['pos','a1','a2'])
print('shared harmonized variants',len(m3),'Pearson z',stats.pearsonr(m3.z_eur,m3.z_eas),'Spearman',stats.spearmanr(m3.z_eur,m3.z_eas))
# sign concordance among European genome-wide significant variants present in EAS
sig=m3[m3.P<5e-8]
print('European p<5e-8 shared',len(sig),'same sign',int((np.sign(sig.z_eur)==np.sign(sig.z_eas)).sum()),'EAS nominal p<0.05',int((sig.p_value<0.05).sum()))
print(sig[['pos','a1','a2','Effect','StdErr','P','beta','standard_error','p_value','z_eur','z_eas']].head(40).to_string(index=False))
# lead European variant in EAS
for pos in [2434419,2438810,2521579]:
 x=m3[m3.pos==pos]
 print('harmonized lead lookup',pos,x[['pos','a1','a2','Effect','P','beta','p_value','z_eur','z_eas']].to_dict('records'))
