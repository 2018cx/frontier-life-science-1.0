import pandas as pd,numpy as np,json,xml.etree.ElementTree as ET
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
raw=Path('/app/analysis/raw');fig=Path('/app/analysis/figures')
# Standard colors neutral red for controls red/blue for categories not intended prior associations
keys=['Kidney_Cortex','Kidney_Medulla','Small_Intestine_Terminal_Ileum','Heart_Left_Ventricle','Heart_Atrial_Appendage','Muscle_Skeletal']
expr={g:{x['tissueSiteDetailId']:x['median'] for x in json.load(open(raw/f'gtex_v8_{g}.json'))['data']} for g in ['SLC5A2','SLC5A1']}
f,axs=plt.subplots(1,3,figsize=(13,5),gridspec_kw={'width_ratios':[1.0,1.0,1.0]})
x=np.arange(len(keys));w=.36
for j,g in enumerate(['SLC5A2','SLC5A1']):
 ax=axs[0] if False else axs[0]
 ax.bar(x+(j-.5)*w,[expr[g][k] for k in keys],w,label=g,color=['#80b1d3','#f4a582'][j])
axs[0].set_yscale('symlog',linthresh=.05);axs[0].set_ylabel('GTEx v8 median TPM (symlog)');axs[0].set_xticks(x,keys,rotation=30,ha='right',fontsize=8);axs[0].set_title('Tissue specificity');axs[0].legend()
# Based on global_name significance only plot expression with data over n and abundance units explicitly
x=pd.read_csv(raw/'GSE116250_rpkm.txt.gz',sep='\t',index_col=1).drop(columns='Gene')
for gene,axis in [('SLC5A2',axs[1]),('SLC5A1',axs[2])]:
 y=x.loc[gene].astype(float);groups=pd.Series([('NF' if n[:2]=='NF' else 'DCM' if n[:3]=='DCM' else 'ICM') for n in y.index],index=y.index);rng=np.random.default_rng(421)
 for i,g in enumerate(['NF','DCM','ICM']):
  yy=y[groups==g]; axis.scatter(rng.normal(i,.045,len(yy)),yy,alpha=.65,s=10,color=['#222222','#377eb8','#4daf4a'][i]);axis.scatter([i],[yy.median()],marker='_',s=350,color='black')
 axis.set_xticks([0,1,2],['Non-failing\n(n=14)','DCM\n(n=37)','Ischemic\n(n=13)']);axis.set_yscale('symlog',linthresh=.01);axis.set_title(gene);axis.set_ylabel('RPKM (symlog)')
f.tight_layout();f.savefig(fig/'disease_raw_expression.png',dpi=180);plt.close(f)
contact=pd.read_csv('/app/analysis/tables/8HEZ_contacts.tsv',sep='\t');s=contact[contact.contact_4A].groupby(['residue','aa']).distance_A.min()
p=s.sort_values(ascending=False)
f,ax=plt.subplots(figsize=(7.5,4));ax.barh([f'{a}{r}' for (r,a) in p.index],p,color='#80b1d3');ax.set_xlabel('Closest dapagliflozin–protein atom distance (Å)');ax.set_title('PDB 8HEZ: model contact envelope (≤4 Å)');ax.tick_params(axis='y',labelsize=8);ax.invert_yaxis();f.tight_layout();f.savefig(fig/'pocket_contacts.png',dpi=180)
