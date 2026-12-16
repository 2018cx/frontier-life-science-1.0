import pandas as pd,numpy as np,matplotlib.pyplot as plt,os
out='/app/analysis/figures'; os.makedirs(out,exist_ok=True)
plt.rcParams.update({'font.size':9,'figure.dpi':150})
# 1 DepMap
m=pd.read_csv('/app/analysis/candi_depmap_bub1_merged.csv')
x=m.loc[m.is_mpm,'BUB1_chronos'].dropna(); y=m.loc[~m.is_mpm,'BUB1_chronos'].dropna()
fig,ax=plt.subplots(figsize=(5,3.2)); ax.boxplot([y,x],labels=['non-MPM cancer\n(n=1038)','MPM\n(n=16)'],showfliers=False,patch_artist=True,boxprops=dict(facecolor='#cfe3f3'),medianprops=dict(color='black')); ax.axhline(-0.5,color='gray',ls='--',lw=1); ax.set_ylabel('BUB1 Chronos gene effect'); ax.set_title('DepMap 21Q4: BUB1 is broadly essential'); fig.tight_layout(); fig.savefig(out+'/depmap_bub1.png'); plt.close(fig)
# 2 KO set scores
s=pd.read_csv('/app/analysis/gse292620_set_scores.csv')
fig,ax=plt.subplots(figsize=(5,3.2));
for name,sub in s.groupby('set'):
 ax.plot(sub.cell,sub.log2FC,marker='o',label=name)
ax.axhline(0,color='gray',lw=1); ax.set_ylabel('KO - Renilla control (mean log2CPM)'); ax.set_title('BUB1 KO RNA-seq signatures'); ax.legend(fontsize=6); fig.tight_layout(); fig.savefig(out+'/bub1_ko_sets.png'); plt.close(fig)
# 3 TCGA
m=pd.read_csv('/app/analysis/tcga_meso_bub1_aneuploidy.csv')
m['prolif_score']=m[[g for g in ['MKI67','PCNA','CCNB1','CCNA2','AURKA','PLK1','CDC20'] if g in m.columns]].mean(axis=1)
fig,ax=plt.subplots(figsize=(4.5,3.4)); sc=ax.scatter(m.BUB1,m.weighted_abs,c=m.prolif_score,cmap='viridis',s=18); ax.set_xlabel('BUB1 log2(TPM+1)'); ax.set_ylabel('Weighted |segment mean| (autosomes)'); cb=fig.colorbar(sc,ax=ax); cb.set_label('Proliferation score'); ax.set_title('TCGA-MESO: BUB1 and copy-number instability'); fig.tight_layout(); fig.savefig(out+'/tcga_bub1_cin.png'); plt.close(fig)
# 4 expression datasets summary
rows=[]
for f,label,cols in [('/app/analysis/gse34499_bub1_probe.csv','GSE34499 paired ratio','log2_mpm_vs_normal'),('/app/analysis/gse42977_bub1.csv','GSE42977 tissue','ILMN_10590')]:
 d=pd.read_csv(f)
 if label.startswith('GSE34499'): vals=d[d.gene=='BUB1'][cols]
 else:
  # file has rows samples, group
  vals=d[d.group=='MPM'][cols]-d[d.group=='normal_pleura'][cols].mean()
 rows.append((label,vals))
fig,ax=plt.subplots(figsize=(5,3.2));
for i,(lab,vals) in enumerate(rows): ax.scatter(np.repeat(i,len(vals)),vals,s=14,alpha=.8); ax.text(i,np.nanmax(vals)+.1,lab,ha='center',fontsize=7)
ax.axhline(0,color='gray',lw=1); ax.set_xticks([]); ax.set_ylabel('MPM - normal (log2 scale)'); ax.set_title('BUB1 expression is dataset/context dependent'); fig.tight_layout(); fig.savefig(out+'/bub1_expression.png'); plt.close(fig)
print(os.listdir(out))
