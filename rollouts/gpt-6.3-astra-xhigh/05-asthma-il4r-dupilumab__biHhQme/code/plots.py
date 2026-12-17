from regional import *
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
plt.rcParams.update({'font.size':10,'axes.spines.right':False,'axes.spines.top':False,'axes.spines.left':False,'axes.spines.bottom':False,'text.color':'#182938','axes.labelcolor':'#182938','xtick.color':'#47576a','ytick.color':'#47576a'})
fig,axes=plt.subplots(5,1,sharex=True,figsize=(9,8));fig.subplots_adjust(left=.09,top=.89,bottom=.09,hspace=.53,right=.97)
notes=['Th2 RNA  ·  rs11334116','Coding  ·  rs144651842','Transcript  ·  rs3024655'];colors=['#167e76','#b44932','#7451a3'];variants=[(27333888,'CT','C'),(27344903,'G','A'),(27358181,'A','G')];fig.text(.085,.961,'Asthma and IL4R regulation on chromosome 16',fontsize=16,weight='bold');
for i,label in enumerate(notes):fig.text(.09+i*.30,.925,label,color=colors[i],weight='bold')
for ax,tag,f in zip(axes,['FinnGen  /  asthma','UK Biobank  /  J45','UK Biobank  /  self-reported asthma','CD4+ CD161+ Th2  /  IL4R RNA','Lung  /  ENST00000563886 RNA'],['J10_ASTHMA_EXMORE','icd10-J45-both_sexes.38','categorical-20002-both_sexes-1111.38','QTD000668','QTD000273.cc']):
 if f.startswith('Q'):
  d=pd.read_table('tables/'+f+'.tsv',skiprows=3,header=None,usecols=[0,2,3,4,8]);d.columns=['id','pos','ref','alt','pval'];d=d[d.id.isin([gene,'ENST00000563886'])]
 else:d=pd.read_table('tables/'+f+'.tsv')
 d=d[d.pos.between(27200000,27450000)].copy();d['y']=-np.log10(d.pval);ax.set_title(tag,loc='left',fontsize=10,fontweight='bold',pad=2);ax.axvspan(27.313462,27.365558,color='#eaf0f4');ax.scatter(d.pos/1e6,d.y,c='#556b81',s=8,alpha=.6,lw=0)
 for col,(pos,r,a) in zip(colors,variants):
  ax.axvline(pos/1e6,c=col,lw=.7,ls=':',alpha=.85);z=d[(d.pos==pos)&(d.ref==r)&(d.alt==a)];ax.scatter(z.pos/1e6,z.y,s=40,edgecolor='white',lw=.6,color=col,zorder=5)
 ax.grid(axis='y',color='#849aaa',alpha=.17);ax.set_ylim(-.3,d.y.max()*1.12);ax.tick_params(length=0)
axes[-1].set_xlim(27.2,27.45);axes[-1].set_xlabel('GRCh38 position (Mb)   ·   shading: IL4R gene span');fig.text(.018,.5,'−log₁₀ P   (separate scales)',rotation=90,va='center');fig.savefig('figures/region.png',dpi=165);plt.close(fig)
d=pd.read_table('tables/contact.tsv');coords=sorted(d.loc[d.PDB.isin(['6WGL','3BPN','3BPO']),'P24394'].unique());r=''.join((base/'P24394.fasta').read_text().splitlines()[1:]);fig,ax=plt.subplots(figsize=(10,2.95));fig.subplots_adjust(top=.74,left=.19,right=.985,bottom=.27);fig.text(.035,.88,'Contacts on IL-4Rα',fontsize=15,fontweight='bold');fig.text(.35,.89,'One column per contacted residue, in precursor numbering',fontsize=10)
for j,(p,cl) in enumerate(zip(['6WGL','3BPN','3BPO'],['#7451a3','#167e76','#2886ac'])):
 for i,u in enumerate(coords):
  val=d[(d.PDB==p)&(d.P24394==u)].dist.min();ax.add_patch(Rectangle((i-.46,j-.44),.92,.88,color=cl if val>0 else '#edf1f6',lw=0))
  if val>0:ax.text(i,j,f'{val:.1f}',ha='center',va='center',color='white',fontsize=7)
  if j==0 and {'6WGL','3BPN','3BPO'}<=set(d[d.P24394==u].PDB):ax.plot(i,-.68,marker='o',color='#b44932',ms=4)
ax.set_xlim(-.6,len(coords)-.4);ax.set_ylim(2.5,-.93);ax.set_xticks(range(len(coords)),[r[x-1]+str(x) for x in coords],rotation=65,fontsize=8);ax.set_yticks(range(3),['Dupilumab · 6WGL','IL-4 · 3BPN','IL-13 · 3BPO']);ax.tick_params(length=0);fig.text(.035,.027,'Values: closest heavy atoms (Å), through 4.5 Å. Dots mark contacts in all three complexes. Blank cells: no contact at this cutoff.',fontsize=9);fig.savefig('figures/contact.png',dpi=165)
