"""Make a compact residue-level summary figure from the executed tables."""
import pandas as pd, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
D='/app/data'; out='/app/proof/myh7_variant_pocket.png'
u=pd.read_csv(D+'/clinvar_MYH7_unique.tsv',sep='\t',low_memory=False)
import re
pat=re.compile(r'p\.\(?([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2}|Ter|=)'); ex=u.Name.str.extract(pat); u['ppos']=pd.to_numeric(ex[1],errors='coerce')
u['hcm']=u.PhenotypeList.fillna('').str.contains('hypertrophic cardiomyopathy',case=False,regex=False);u['plp']=u.ClinicalSignificance.isin(['Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic'])
h=u[u.hcm&u.plp&u.ppos.notna()]
contacts=[164,167,168,666,710,711,712,713,721,722,770,774]
fig,ax=plt.subplots(figsize=(12,3.2))
for a,b,c,label in [(32,81,'#c9d6ea','SH3-like'),(85,778,'#b7e0c2','motor'),(781,810,'#f3d7a5','IQ'),(839,1935,'#d9d9d9','coiled-coil tail')]:
 ax.axvspan(a,b,color=c,alpha=.55,lw=0); ax.text((a+b)/2,1.03,label,ha='center',va='bottom',fontsize=8)
ax.scatter(h.ppos,np.random.default_rng(7).normal(.5,.035,len(h)),s=9,c='#444444',alpha=.55,label='ClinVar HCM P/LP')
ax.scatter(contacts,np.full(len(contacts),.78),s=38,c='#c0392b',marker='v',label='mavacamten contact residues')
ax.set_xlim(1,1935);ax.set_ylim(0,1.18);ax.set_yticks([]);ax.set_xlabel('MYH7 residue (UniProt P12883)');ax.set_title('MYH7 HCM P/LP variation and the mavacamten pocket')
ax.legend(loc='upper right',fontsize=8,frameon=False,ncol=2);fig.tight_layout();fig.savefig(out,dpi=180);print(out)
