import json, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
# 1 locus
d=pd.read_csv('/app/analysis/results/GCST90984669_TYK2_200kb_with_1000G_EUR_LD.tsv',sep='\t')
fig,ax=plt.subplots(figsize=(9,4.5))
x=d.base_pair_location/1e6;y=-np.log10(d.p_value)
ax.scatter(x,y,s=10,c='#4C78A8',alpha=.65,label='marginal')
ax.scatter(d.loc[d.rsid=='rs34536443','base_pair_location']/1e6,-np.log10(d.loc[d.rsid=='rs34536443','p_value']),s=90,c='#E45756',label='P1104A rs34536443',zorder=5)
ax.scatter(d.loc[d.rsid=='rs12720356','base_pair_location']/1e6,-np.log10(d.loc[d.rsid=='rs12720356','p_value']),s=60,c='#F58518',label='I684S rs12720356',zorder=5)
ax.axvspan(10.350528,10.380608,color='grey',alpha=.15,label='TYK2')
ax.axhline(-np.log10(5e-8),ls='--',c='k',lw=.8)
ax.set_xlabel('chr19 position (Mb, GRCh38)');ax.set_ylabel(r'$-\log_{10}(P)$');ax.set_title('Psoriasis GWAS GCST90984669: TYK2 locus')
ax.legend(fontsize=8,frameon=False);fig.tight_layout();fig.savefig('/app/analysis/figures/tyk2_locus.png',dpi=180);plt.close(fig)
# 2 DMS abundance
s=pd.read_csv('/app/analysis/data/00001271-a-1_scores.csv');s['alt']=s.hgvs_pro.str.extract(r'p\.[A-Za-z]{3}\d+([A-Za-z]{3})$')[0]
miss=s[s.alt!='Ter'].score.dropna();stop=s[s.alt=='Ter'].score.dropna()
fig,ax=plt.subplots(figsize=(8,4.5))
ax.hist(miss,bins=100,color='#9ecae9',edgecolor='none',label='missense')
ax.axvline(stop.median(),c='k',ls='--',lw=1.5,label=f'stop median {stop.median():.3f}')
for v,c,lab in [('p.Pro1104Ala','#E45756','P1104A'),('p.Ile684Ser','#F58518','I684S'),('p.Ala928Val','#54A24B','A928V')]:
 r=s[s.hgvs_pro==v].iloc[0];ax.axvline(r.score,c=c,lw=2,label=f'{lab} {r.score:.3f}')
ax.set_xlabel('TYK2 VAMP-DMS abundance score (variant minus WT midpoint)');ax.set_ylabel('variants');ax.set_title('TYK2 deep mutational scan: protein abundance')
ax.legend(fontsize=8,frameon=False);fig.tight_layout();fig.savefig('/app/analysis/figures/tyk2_dms_abundance.png',dpi=180);plt.close(fig)
# 3 NCGC qHTS curves
q=json.load(open('/app/analysis/results/ncgc_jak_qhts_analysis.json'))
fig,axes=plt.subplots(1,2,figsize=(10,4.2),sharex=True)
for r in q['1645849']['target']['replicates']:
 axes[0].plot(r['x_uM'],r['y_pct_activity'],'o-',label=f"rep {r['replicate']} fit IC50 {r['independent_4pl_fit']['ic50_uM']:.3f} µM")
 axes[0].plot(np.array(r['x_uM']),np.array(r['y_pct_activity']),alpha=0)
for r in q['1645850']['target']['replicates']:
 axes[1].plot(r['x_uM'],r['y_pct_activity'],'o-',label=f"rep {r['replicate']}")
for a,t in zip(axes,['Type-I IFN → HLA-B reporter','CellTiter-Glo viability counterscreen']):
 a.set_xscale('log');a.axhline(0,c='k',lw=.6);a.set_xlabel('deucravacitinib (µM)');a.set_title(t);a.legend(fontsize=7,frameon=False)
axes[0].set_ylabel('% activity vs control');fig.tight_layout();fig.savefig('/app/analysis/figures/deucravacitinib_qhts.png',dpi=180);plt.close(fig)
print('figures written')
