import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np, pandas as pd

# Fig 1: potency across H1 assays vs off-targets
cols=['aid','sid','cid','acname','acvalue','aidname']
c=pd.read_csv('/app/analysis/results/cid2725_all.tsv',sep='|',header=None,names=cols,dtype=str)
c['v']=pd.to_numeric(c.acvalue,errors='coerce')
h1_aids={'1063784':'[3H]pyrilamine disp. (Ki)','86586':'[3H]mepyramine GP cortex (IC50)',
'87519':'rat brain membrane (Ki)','87521':'rat brain [3H]pyrilamine (Ki)','87525':'rat brain displacement (Ki)',
'591511':'H1 binding (Ki)','351895':'human CHO HRH1 [3H]pyrilamine (IC50)','1961766':'human HRH1 filtration (AC50)',
'1961765':'human HRH1 FLIPR antagonist (AC50)','1961764':'human HRH1 FLIPR AGONIST mode (AC50)'}
h1=c[c.aid.isin(h1_aids)&c.v.notna()].drop_duplicates('aid').set_index('aid').loc[list(h1_aids)]
fig,ax=plt.subplots(1,2,figsize=(13,5.2))
y=np.arange(len(h1))[::-1]
colors=['#c0392b' if a=='1961764' else '#2471a3' for a in h1.index]
ax[0].barh(y,h1.v,color=colors)
ax[0].set_yticks(y); ax[0].set_yticklabels([h1_aids[a] for a in h1.index],fontsize=8.5)
ax[0].set_xscale('log'); ax[0].set_xlabel('PubChem-standardized activity value (uM, log scale)')
ax[0].set_title('Chlorpheniramine (CID 2725) at histamine H1 assays')
ax[0].axvline(0.1,ls='--',c='grey',lw=1); ax[0].text(0.11,0,'0.1 uM=100 nM',fontsize=8,rotation=90,va='bottom')
for yi,v in zip(y,h1.v): ax[0].text(v*1.1,yi,f'{v:g}',va='center',fontsize=8)

# Fig 2: HRH1 expression detection across cell datasets
labels=['human DRG\ncluster H10','human DRG\ncluster H11','human DRG\nall neurons','mouse TG\nSST neurons',
'lung bronchial\nvessel EC','lung vein\nEC','lung artery\nEC','lung capillary\nEC','nasal brushing\nall cells','nasal keratinizing\nepithelium']
pct=[76.0,81.2,32.0,24.9,37.7,28.6,25.0,9.3,1.47,14.76]
cols2=['#1e8449']*3+['#27ae60']+['#2e86c1']*4+['#7f8c8d']*2
ax[1].bar(range(len(labels)),pct,color=cols2)
ax[1].set_xticks(range(len(labels))); ax[1].set_xticklabels(labels,rotation=40,ha='right',fontsize=8)
ax[1].set_ylabel('% cells with >=1 HRH1 UMI')
ax[1].set_title('HRH1 transcript detection across raw single-cell datasets')
plt.tight_layout(); plt.savefig('/app/analysis/figures/fig_potency_and_expression.png',dpi=130)
print('saved fig1')

# Fig 3: GWAS locus
w=pd.read_csv('/app/analysis/data/finngen_hrh1_window.tsv',sep='\t')
fig,ax=plt.subplots(figsize=(11,4.5))
ax.scatter(w.pos/1e6,-np.log10(w.pval),s=6,color='#34495e',alpha=.6)
ax.axhline(-np.log10(5e-8),color='red',ls='--',lw=1,label='genome-wide 5e-8')
ax.axvspan(11.137093,11.263731,color='orange',alpha=.15,label='HRH1 gene body')
ax.set_xlabel('chr3 position (Mb, GRCh38)'); ax.set_ylabel('-log10 p')
ax.set_title('FinnGen R10 allergic rhinitis GWAS (12,240 cases): HRH1 locus')
ax.legend(); plt.tight_layout(); plt.savefig('/app/analysis/figures/fig_gwas_hrh1.png',dpi=130)
print('saved fig2')
