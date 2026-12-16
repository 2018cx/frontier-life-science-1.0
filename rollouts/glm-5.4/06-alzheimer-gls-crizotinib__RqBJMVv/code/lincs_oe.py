# LINCS L1000 (GSE70138): crizotinib signatures vs gene-overexpression (trt_xpr) signatures in matched cell lines.
# Expectation for a direct inhibitor: inverse (negative cosine) to overexpression of its target, and positive/near-zero for unrelated genes.
import h5py, numpy as np, pandas as pd, gzip
f=h5py.File('/app/data/raw/lincs/lincs_l5.gctx','r'); M=f['0/DATA/0/matrix']
col=[x.decode() for x in f['0/META/COL/id'][:]]; row=[x.decode() for x in f['0/META/ROW/id'][:]]
sig=pd.read_csv('/app/data/raw/lincs/GSE70138_Broad_LINCS_sig_info_2017-03-06.txt.gz',sep='\t').set_index('sig_id').loc[col]
gi_lm=pd.read_csv('/app/data/raw/lincs/GSE70138_Broad_LINCS_gene_info_2017-03-06.txt.gz',sep='\t'); lm=np.isin(row, gi_lm.loc[gi_lm.pr_is_lm==1,'pr_gene_id'].astype(str).values)
def zs(v): v=v[:,lm]; return (v-v.mean(1,keepdims=True))/(v.std(1,keepdims=True)+1e-9)
ci=np.where(sig.pert_iname.values=='crizotinib')[0]; oi=np.where(sig.pert_type.values=='trt_xpr')[0]
Cz=zs(M[np.sort(ci),:]); Oz=zs(M[np.sort(oi),:]); Cs=sig.iloc[np.sort(ci)]; Os=sig.iloc[np.sort(oi)]
print('OE genes:',Os.pert_iname.nunique(),'| GLS OE signatures:',(Os.pert_iname=='GLS').sum(), Os.loc[Os.pert_iname=='GLS',['cell_id','pert_itime']].values.tolist())
print('crizotinib cell lines:',sorted(Cs.cell_id.unique()))
# per cell line: crizotinib 10 uM 24h mean signature vs each OE signature in same cell line (cosine on landmark genes)
rows=[]
for cell in sorted(set(Cs.cell_id)&set(Os.cell_id)):
    cm=Cz[(Cs.cell_id.values==cell)&(Cs.pert_idose.values=='10.0 um')&(Cs.pert_itime.values=='24 h')].mean(0); cm/=np.linalg.norm(cm)
    om=(Os.cell_id.values==cell)
    sims=Oz[om]@cm; g=Os.pert_iname.values[om]; t=Os.pert_itime.values[om]
    for s_,g_,t_ in zip(sims,g,t): rows.append(dict(cell=cell,oe_gene=g_,time=t_,cos=s_))
R=pd.DataFrame(rows); R.to_csv('/app/analysis/tables/lincs_criz_vs_all_OE.csv',index=False)
# summarize per gene across cells (mean cosine)
G=R.groupby('oe_gene').cos.agg(['mean','min','max','count']).sort_values('mean')
print('\nMost INVERSE OE signatures (negative cosine) to crizotinib:'); print(G.head(20).round(3).to_string())
print('\nGLS / glutamine genes:'); print(G.loc[[g for g in ['GLS','GLUL','GLS2','SLC1A2','SLC38A1','SLC38A2','SLC7A11','GOT1','GOT2','GLUD1','MET','ALK','ROS1'] if g in G.index]].round(3).to_string())
n=len(G); print('\nGLS rank among',n,'OE genes by mean cosine (1 = most inverse):',int((G['mean']<G.loc['GLS','mean']).sum())+1)
# per-cell-line table for GLS and kinases
P=R[R.oe_gene.isin(['GLS','MET','ALK','ROS1','GLUL','SLC1A2'])].pivot_table(index='oe_gene',columns='cell',values='cos').round(3); print('\n',P.to_string()); P.to_csv('/app/analysis/tables/lincs_criz_vs_OE_per_cell.csv')
# within-cell percentile of GLS OE cosine
for cell in sorted(R.cell.unique()):
    r=R[R.cell==cell]; g=r[r.oe_gene=='GLS'].cos.mean(); print(cell,'GLS cos',round(g,3),'percentile among OE in cell',round(100*(r.cos<g).mean(),1),'n',len(r))
