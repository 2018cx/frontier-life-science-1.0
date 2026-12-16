import json,pandas as pd,numpy as np
import matplotlib.pyplot as plt
from pathlib import Path
B=Path('/app/analysis');P=Path('/app/proof');P.mkdir(exist_ok=True)
# Receptor interface map
interfaces={}
for name,file in [('Dupilumab Fab','dupilumab_IL4R_contacts.csv'),('IL-4','IL4_IL4R_contacts.csv'),('IL-13','IL13_IL4R_contacts.csv')]:
 d=pd.read_csv(B/file);interfaces[name]=set(d.resi)
fig,ax=plt.subplots(figsize=(10,3.4))
shared=interfaces['Dupilumab Fab']
ys={'Dupilumab Fab':2,'IL-4':1,'IL-13':0}
for name,y in ys.items():
 vals=sorted(interfaces[name]);ax.scatter(vals,[y]*len(vals),s=55,color='#222222',zorder=3)
 sh=sorted(interfaces[name]&shared if name!='Dupilumab Fab' else shared)
 ax.scatter(sh,[y]*len(sh),s=130,facecolors='none',edgecolors='#d62728',linewidths=1.8,zorder=4)
ax.set_yticks(list(ys.values()),list(ys.keys()));ax.set_ylim(-.7,2.7);ax.set_xlim(20,145);ax.set_xlabel('IL-4Rα residue number (mature-protein numbering used in PDB entries)')
ax.grid(axis='x',alpha=.18);ax.spines[['top','right','left']].set_visible(False)
ax.scatter([],[],s=55,color='#222222',label='Residue with any atom ≤4 Å across interface')
ax.scatter([],[],s=130,facecolors='none',edgecolors='#d62728',linewidths=1.8,label='Also in dupilumab interface')
ax.legend(loc='lower center',bbox_to_anchor=(.5,-.55),frameon=False,fontsize=9)
fig.tight_layout();fig.savefig(P/'interfaces.png',dpi=220,bbox_inches='tight');plt.close(fig)
# MR forest plot
j=json.load(open(B/'genetic_lead_and_coloc_results.json'));f=json.load(open(B/'finngen_lead_and_coloc_results.json'))
rows=[]
for tissue in ['lung','blood']:
 for source,d in [('GCST90476024',j),('FinnGen R12',f)]:
  x=d[tissue+'_lead'];rows.append({'tissue':tissue,'source':source,'or':x['Wald_OR'],'lo':x['Wald_OR_CI'][0],'hi':x['Wald_OR_CI'][1]})
fig,ax=plt.subplots(figsize=(8.2,3.8))
for i,r in enumerate(rows):
 y=3-i;color='#1f77b4' if r['tissue']=='lung' else '#ff7f0e'
 ax.plot([r['lo'],r['hi']],[y,y],color=color,lw=2);ax.scatter(r['or'],y,s=65,color=color)
 ax.text(max(r['hi']*1.02,1.015),y,f"{r['or']:.3f} [{r['lo']:.3f}, {r['hi']:.3f}]",va='center',fontsize=9)
ax.axvline(1,color='#555555',ls='--',lw=1);ax.set_yticks(range(4),[f"{r['tissue'].title()} | {r['source']}" for r in rows[::-1]])
ax.set_xscale('log');ax.set_xlabel('Wald-ratio asthma OR per 1 SD higher genetically predicted IL4R expression')
ax.set_xlim(.68,1.12);ax.grid(axis='x',which='both',alpha=.2);ax.spines[['top','right','left']].set_visible(False)
fig.tight_layout();fig.savefig(P/'mr_forest.png',dpi=220,bbox_inches='tight');plt.close(fig)
print(rows)
