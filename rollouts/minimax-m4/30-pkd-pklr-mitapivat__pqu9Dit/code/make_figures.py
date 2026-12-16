#!/usr/bin/env python3
import json,re,os
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
R=json.load(open('/app/data/raw/clinvar_pkLR_esummary.json'))['records']
pat=re.compile(r'p\.([A-Z][a-z]{2})(\d+)([A-Za-z=*]+)')
cats={'Pathogenic':'#b2182b','Likely pathogenic':'#ef8a62','Pathogenic/Likely pathogenic':'#b2182b','Uncertain significance':'#999999','Likely benign':'#67a9cf','Benign':'#2166ac','Benign/Likely benign':'#2166ac','Conflicting classifications of pathogenicity':'#762a83'}
ys={'Pathogenic':4,'Likely pathogenic':3,'Pathogenic/Likely pathogenic':4,'Uncertain significance':2,'Likely benign':1,'Benign':0,'Benign/Likely benign':0,'Conflicting classifications of pathogenicity':2.5}
pts=[]
for k,r in R.items():
 m=pat.search(r.get('title',''))
 if not m: continue
 sig=r.get('germline_classification',{}).get('description')
 if sig not in ys: continue
 pts.append((int(m.group(2)),ys[sig],cats[sig],sig))
fig,ax=plt.subplots(figsize=(12,3.6))
for x,y,c,s in pts: ax.scatter(x,y,color=c,s=16,alpha=.75,edgecolors='none')
for x in [116,118,120,156,157,163,250,313,315,338,339,371]: ax.axvline(x,color='#1b7837',lw=.6,alpha=.55)
for x in [475,476,477,478,479,480,525,532,559,560,561,562,563,564]: ax.axvline(x,color='#5aae61',lw=.6,alpha=.55)
for x in [69,70,73,354,357,358,396,397,431,432,433,436,437,440]: ax.axvline(x,color='#762a83',lw=.8,alpha=.7,ls='--')
ax.set_xlim(1,574); ax.set_ylim(-.6,4.6); ax.set_yticks([0,1,2,3,4]); ax.set_yticklabels(['benign','likely benign','VUS/conflict','likely pathogenic','pathogenic'])
ax.set_xlabel('PKLR/P30613 amino-acid position'); ax.set_title('ClinVar protein-position map (current E-utilities snapshot)\n green: UniProt substrate/ATP/metal sites; light green: FBP sites; dashed purple: mitapivat-contact union')
ax.grid(axis='x',alpha=.15); fig.tight_layout(); os.makedirs('/app/analysis/figures',exist_ok=True); fig.savefig('/app/analysis/figures/pkLR_variant_map.png',dpi=180); print('saved',len(pts))
