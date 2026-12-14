import pandas as pd, numpy as np, scipy.stats as st

comp=pd.read_csv('Repurposing_Public_24Q2_Extended_Primary_Compound_List.csv')
vem=comp[comp['Drug.Name'].astype(str).str.upper()=='VEMURAFENIB']
print('compound row for vemurafenib:'); print(vem.to_string(index=False)[:500])
brd=vem.iloc[0]['IDs']

mat=pd.read_csv('Repurposing_Public_24Q2_Extended_Primary_Data_Matrix.csv', index_col=0)
print('\nmatrix:', mat.shape, '| metric = collapsed log2 fold-change viability, 2.5uM, 5d, DMSO-normalized')
row=mat.loc[[brd]]
print('vemurafenib row(s):', row.index.tolist())
s=row.iloc[0].rename('vem_LFC').reset_index().rename(columns={'index':'DepMap_ID'})

si=pd.read_csv('sample_info.csv')[['DepMap_ID','stripped_cell_line_name','lineage','lineage_subtype']]
mut=pd.read_csv('mut_braf_nras_nf1.csv', dtype=str).drop_duplicates(
    subset=['DepMap_ID','Hugo_Symbol','Protein_Change'])
def status(did):
    m=mut[mut.DepMap_ID==did]
    bp=m[m.Hugo_Symbol=='BRAF'].Protein_Change.fillna('')
    return pd.Series({'BRAF_V600':bp.str.contains('V600').any(),'BRAF_any':len(bp)>0,
                      'NRAS_Q61':m[m.Hugo_Symbol=='NRAS'].Protein_Change.fillna('').str.contains('Q61').any(),
                      'NF1_mut':(m.Hugo_Symbol=='NF1').any()})
stt=pd.DataFrame({'DepMap_ID':si.DepMap_ID.unique()})
stt=pd.concat([stt, stt.DepMap_ID.apply(status)],axis=1)
d=si.merge(stt,on='DepMap_ID').merge(s,on='DepMap_ID',how='inner').dropna(subset=['vem_LFC'])
d['vem_LFC']=d.vem_LFC.astype(float)
def grp(r):
    if r.BRAF_V600: return 'BRAF_V600'
    if r.BRAF_any: return 'BRAF_other'
    if r.NRAS_Q61: return 'NRAS_Q61'
    if not r.NF1_mut: return 'BRAF_NRAS_NF1_WT'
    return 'other'
d['group']=d.apply(grp,axis=1)
mel=d[(d.lineage=='skin')&(d.lineage_subtype=='melanoma')]
print('\n== vemurafenib LFC in melanoma models ==')
t=mel.groupby('group').vem_LFC.agg(['count','median',lambda x:x.quantile(.25),lambda x:x.quantile(.75)]).round(3)
t.columns=['n','median_LFC','Q1','Q3']; print(t.to_string())
def rbc(x,y):
    x=np.asarray(x);y=np.asarray(y)
    gt=((x[:,None]-y[None,:])>0).sum();lt=((x[:,None]-y[None,:])<0).sum()
    return (gt-lt)/(len(x)*len(y)), st.mannwhitneyu(x,y).pvalue
v=mel[mel.group=='BRAF_V600'].vem_LFC; w=mel[mel.group=='BRAF_NRAS_NF1_WT'].vem_LFC; q=mel[mel.group=='NRAS_Q61'].vem_LFC
r1,p1=rbc(v,w); r2,p2=rbc(v,q)
print('\nmelanoma V600 vs WT: median %.2f vs %.2f | MWU p=%.2e rbc=%.3f'%(v.median(),w.median(),p1,r1))
print('melanoma V600 vs NRAS-Q61: median %.2f vs %.2f | MWU p=%.2e rbc=%.3f'%(v.median(),q.median(),p2,r2))
print('fraction V600 melanoma with LFC<=-1 (>=50%% viability loss): %.2f'%((v<=-1).mean()))
# pan-cancer
pv=d[d.BRAF_V600].vem_LFC; pw=d[(~d.BRAF_any)&(~d.NRAS_Q61)&(~d.NF1_mut)].vem_LFC
r3,p3=rbc(pv,pw)
print('\nPAN-CANCER V600 n=%d median %.2f vs WT n=%d median %.2f | p=%.2e rbc=%.3f'%(len(pv),pv.median(),len(pw),pw.median(),p3,r3))
# lineage-level: skin vs others among V600
print('\nV600 models by lineage (median vem LFC, n):')
print(d[d.BRAF_V600].groupby('lineage').vem_LFC.agg(['median','count']).sort_values('median').head(8).round(2).to_string())
mel.to_csv('/app/analysis/results/prism_melanoma_vemurafenib.csv',index=False)
