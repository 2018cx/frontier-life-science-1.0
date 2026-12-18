from pathlib import Path
import numpy as np,pandas as pd
import matplotlib.pyplot as plt
ROOT=Path('/app');D=ROOT/'data/derived'
v=pd.read_csv(D/'ClinVar_GLA_missense_all.tsv',sep='\t')
plp=v[v.classification.isin(['Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic'])]
others=v[~v.classification.isin(['Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic'])]
pocket=[47,92,93,134,142,143,168,170,203,206,207,227,231,266,267]
fig,ax=plt.subplots(figsize=(12,4.6),constrained_layout=True)
ax.scatter(others.pos,others.classification.map(lambda x:'other clinical classification'),s=13,c='#98a1b3',alpha=.65,linewidth=0,label='VUS / conflicting / benign')
ax.scatter(plp.pos,['P / LP']*len(plp),s=22,c='#b34235',alpha=.8,linewidth=0,label='P / LP protein projection')
for x in pocket:
 ax.axvspan(x-1,x+1,color='#95bfda',alpha=.35,lw=0)
 ax.text(x,1.53,str(x),ha='center',fontsize=7,rotation=90,color='#315d7a')
ax.axvspan(1,31,color='#f3c280',alpha=.55,lw=0)
ax.text(15,-.65,'signal\n1–31',ha='center',fontsize=8)
ax.text(230,-.65,'mature chain 32–429; no +31 shift',ha='center',fontsize=8)
ax.set_xlim(0,432);ax.set_yticks([0,1]);ax.set_yticklabels(['other clinical classification','P / LP index annotations'])
ax.set_xlabel('P06280 precursor residue, map aligned to 3S5Y on raw coordinates')
ax.set_title('ClinVar P/LP GLA substitutions map across the fold—not only the DGJ pocket',loc='left',fontsize=12)
ax.set_ylim(-.9,1.9); ax.set_ylabel('')
ax.set_xticks([1,32,93,134,170,203,231,267,323,367,421,429]);ax.tick_params(labelsize=8)
ax.spines[['top','right','left']].set_visible(False)
ax.text(1,1.82,'blue: own-chain DGJ 5Å pocket residues; orange: signal peptide',fontsize=9)
fig.savefig(ROOT/'proof/variant_map.svg');fig.savefig(ROOT/'proof/variant_map.png',dpi=170)
print('total illuminated LD',len(plp),'positions',plp.pos.nunique(),'others',len(others))
print('figure written')
