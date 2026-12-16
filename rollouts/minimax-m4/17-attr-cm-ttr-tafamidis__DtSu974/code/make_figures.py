import pandas as pd,numpy as np,matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from pathlib import Path
out=Path('/app/analysis/figures'); out.mkdir(exist_ok=True)
plt.rcParams.update({'font.size':9,'figure.dpi':160})
# tissue
x=pd.read_csv('/app/analysis/tables/pride_ttr_tissue_quantities.tsv',sep='\t')
fig,ax=plt.subplots(figsize=(5.2,3.4))
groups=['AL','ATTR','Pooled Reference']; colors=['#8c8c8c','#b2182b','#2166ac']
for i,g in enumerate(groups):
 y=np.log10(x.loc[x.Case_Type==g,'TTR'].dropna().values)
 ax.scatter(np.random.default_rng(i).normal(i,0.06,len(y)),y,s=10,alpha=.65,color=colors[i],label=g)
 ax.boxplot([y],positions=[i],widths=.45,showfliers=False,patch_artist=True,boxprops=dict(facecolor='none',edgecolor=colors[i]),medianprops=dict(color=colors[i]))
ax.set_xticks(range(3),groups);ax.set_ylabel('log10 TTR protein quantity');ax.set_title('PXD058715 cardiac amyloid tissue proteome')
ax.text(0.02,0.95,'ATTR vs AL: 14.4-fold median, p=2.8e-11',transform=ax.transAxes,fontsize=8,va='top')
fig.tight_layout();fig.savefig(out/'fig_ttr_tissue.png');plt.close(fig)
# structural burial
p=pd.read_csv('/app/analysis/tables/PLP_structural_metrics_apo.tsv',sep='\t');g=pd.read_csv('/app/analysis/tables/gnomAD_structural_metrics_apo.tsv',sep='\t')
fig,ax=plt.subplots(figsize=(5.2,3.4))
for i,(df,lab,col) in enumerate([(p,'ClinVar P/LP','#b2182b'),(g,'gnomAD-only','#2166ac')]):
 y=df.rel_sasa.dropna().values; ax.scatter(np.random.default_rng(i+4).normal(i,.06,len(y)),y,s=9,alpha=.55,color=col); ax.boxplot([y],positions=[i],widths=.45,showfliers=False,patch_artist=True,boxprops=dict(facecolor='none',edgecolor=col),medianprops=dict(color=col))
ax.set_xticks([0,1],['ClinVar P/LP','gnomAD-only']);ax.set_ylabel('relative residue SASA (apo 1F41)');ax.set_title('Pathogenic variants are more buried');ax.text(.02,.95,'median 0.147 vs 0.292; MW p=8.37e-6',transform=ax.transAxes,fontsize=8,va='top');fig.tight_layout();fig.savefig(out/'fig_variant_burial.png');plt.close(fig)
# tafamidis structures
s=pd.read_csv('/app/analysis/tables/tafamidis_structure_summary.tsv',sep='\t');core=s[s.pdb.isin(['3TCT','4HIS','6E6Z','6E72','6E74','6E77','6FFT'])]
fig,ax=plt.subplots(figsize=(6.2,3.5)); xx=np.arange(len(core)); ax.bar(xx-.18,core.mean_buried_fraction*100,width=.35,label='ligand SASA buried (%)',color='#4daf4a');ax.bar(xx+.18,core.mean_occupancy*100,width=.35,label='mean ligand occupancy (%)',color='#984ea3');ax.set_xticks(xx,core.pdb,rotation=30);ax.set_ylabel('%');ax.set_ylim(0,105);ax.legend(fontsize=8);ax.set_title('Tafamidis (3MI) in canonical tetrameric TTR structures');fig.tight_layout();fig.savefig(out/'fig_tafamidis_structures.png');plt.close(fig)
# DE counts
r=pd.read_csv('/app/analysis/tables/GSE294021_deseq_contrasts.tsv',sep='\t');r=r[r.contrast.str.endswith('_vs_negative control')].copy(); r['treatment']=r.contrast.str.replace('_vs_negative control','',regex=False)
counts=r.groupby(['cell','treatment']).apply(lambda d:(d.padj<.05).sum(),include_groups=False).reset_index(name='n_fdr05')
fig,ax=plt.subplots(figsize=(6.2,3.4)); cells=['HUVEC ECs','hiPSC-CMs','hiPSC-FBs']; tr=['WT','V122I','V30M']; w=.25
for j,t in enumerate(tr):
 vals=[counts[(counts.cell==c)&(counts.treatment==t)].n_fdr05.iloc[0] for c in cells]
 ax.bar(np.arange(3)+(j-1)*w,vals,width=w,label=t)
ax.set_xticks(range(3),cells);ax.set_ylabel('genes with DESeq2 padj<0.05');ax.set_title('GSE294021 TTR-fibril perturbation');ax.legend(fontsize=8);fig.tight_layout();fig.savefig(out/'fig_gse294021_de.png');plt.close(fig)
# HDX
h=pd.read_csv('/app/analysis/tables/hdx_ligand_vs_unbound.tsv',sep='\t');h=h[h.time!='all'];h['t']=h.time.str.replace('s','').astype(int)
fig,ax=plt.subplots(figsize=(5.6,3.5))
for (v,l),d in h[h.variant.isin(['WT','V30M'])].groupby(['variant','ligand']):
 d=d.sort_values('t');ax.plot(d.t,d.median_dpct,marker='o',label=f'{v} {l}')
ax.set_xscale('log');ax.set_xlabel('HDX time (s)');ax.set_ylabel('median ligand − unbound %D');ax.axhline(0,color='k',lw=.5);ax.legend(fontsize=7);ax.set_title('PXD071902: stabilizers reduce exchange');fig.tight_layout();fig.savefig(out/'fig_hdx_ligand.png');plt.close(fig)
print('figures written')
