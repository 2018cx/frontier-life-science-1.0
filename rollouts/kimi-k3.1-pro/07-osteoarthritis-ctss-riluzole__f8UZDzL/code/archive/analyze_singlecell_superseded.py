from pathlib import Path
import numpy as np,pandas as pd
from scipy import sparse,stats
from scipy.io import mmread
from statsmodels.stats.multitest import multipletests
root=Path('/app/data/singlecell');out=Path('/app/analysis/results')
meta=pd.read_csv('/app/data/geo/GSE255460_metadata.csv.gz')
names=['C1','C2','C3']+[f'OA{i}-{j}' for i in range(1,9) for j in range(1,3)]
genes=['CTSS','CTSB','CTSL','MMP13','MMP3','MMP1','ADAMTS4','ADAMTS5','ACAN','COL2A1','COL1A1','COL10A1','SOX9','PRG4','PTH1R','EPYC','CHAD','POSTN','FAP','COL3A1','HTRA1','FMOD','S100A4','CD74','PTPRC','MKI67','PCNA']
blocks=[];mobs=[];qcs=[]
for name in names:
    prefix=root/name
    import gzip
    barcodes=[line.strip() for line in gzip.open(prefix/f'{name}_barcodes.tsv.gz','rt') if line.strip()]
    features=pd.read_csv(prefix/f'{name}_features.tsv.gz',sep='\t',header=None,names=['Ensembl','gene','kind'])
    obs=meta.loc[meta.new_ID==name].copy()
    cellbarcodes=obs.X.str.split('.',n=1).str[-1].str.rsplit('-',n=1).str[0]
    assert cellbarcodes.is_unique
    cleanbarcodes=pd.Series(barcodes).str.replace(r'-1$','',regex=True)
    order=pd.Index(cleanbarcodes).get_indexer(cellbarcodes)
    assert set(cellbarcodes).issubset(set(cleanbarcodes))
    rawpath=prefix/f'{name}_matrix_verified.mtx.gz'
    if not rawpath.exists() or not Path(str(rawpath)+'.valid').exists():raise FileNotFoundError(name)
    print('Loading',name,len(obs),flush=True)
    X=mmread(rawpath).tocsc()[:,order].tocsr()
    total=np.asarray(X.sum(axis=0)).ravel();detected=np.asarray((X>0).sum(axis=0)).ravel()
    drop=(total-obs.nCount_RNA.to_numpy())/total
    assert np.all((drop>=-.00000001)&(drop<.15)),(name,np.quantile(drop,[0,.5,.99,1]))
    qcs.append({'ID':name,'n_cells':len(obs),'relative_UMI_drop_min':drop.min(),'relative_UMI_drop_median':np.median(drop),'relative_UMI_drop_max':drop.max(),'extra_detected_genes_median':np.median(detected-obs.nFeature_RNA)})
    obs.nCount_RNA=total;obs.nFeature_RNA=detected
    idx=[i for i,g in enumerate(features.gene) if g in genes]
    assert len(idx)==len(genes)
    counts=pd.DataFrame(X[idx,:].T.toarray(),columns=genes,index=obs.X.to_numpy())
    blocks.append(counts);mobs.append(obs)
    print('Loaded',name,'fraction dropped',np.median(drop),'counts CTSS nonzero',int((counts.CTSS>0).sum()),flush=True)
obs=pd.concat(mobs).set_index('X')
counts=pd.concat(blocks)
assert len(obs)==len(counts)==135896
assert np.array_equal(obs.index.to_numpy(),counts.index.to_numpy())
obs=obs.join(counts)
for g in genes:obs['cp10k_'+g]=obs[g]/obs.nCount_RNA*1e4
obs.to_pickle(out/'GSE255460_selected_cells.pkl')
obs[['ID','sample','trait','group','celltype','nCount_RNA','nFeature_RNA','CTSS','cp10k_CTSS']].to_csv(out/'singlecell_observed_ctss.csv.gz',index=False)
pd.DataFrame(qcs).to_csv(out/'singlecell_QC_report.csv',index=False)
# distribution metrics per biological strata: RNA level is sparse, so detection and donor medians are separate.
rows=[]
for (ct,trait),z in obs.groupby(['celltype','trait'],observed=True):
    rows.append({'celltype':ct,'trait':trait,'n_cells':len(z),'n_donors':z['sample'].nunique(),'detect_pct':100*np.mean(z.CTSS>0),'cp10k_mean':z.cp10k_CTSS.mean(),'cp10k_median':z.cp10k_CTSS.median(),'cp10k_nonzero_median':z.loc[z.CTSS>0,'cp10k_CTSS'].median()})
r=pd.DataFrame(rows).sort_values(['trait','cp10k_mean'],ascending=[True,False]);r.to_csv(out/'singlecell_celltype_detection.csv',index=False)
print('CELL TYPES\n',r.to_string(index=False),flush=True)
# independent sample units (donor x zone) and QC drop control.
p=obs.groupby(['ID','sample','trait','group','celltype'],observed=True).agg(n_cells=('CTSS','size'),detection_pct=('CTSS',lambda z:100*np.mean(z>0)),mean_cp10k=('cp10k_CTSS','mean'),median_cp10k=('cp10k_CTSS','median'),mean_logcp10k=('cp10k_CTSS',lambda z:np.log1p(z).mean()),mean_CMkp=('MMP13','mean'),mean_log_depth=('nCount_RNA',lambda z:np.log(z).mean())).reset_index()
p=p[p.n_cells>=20].copy();p['log_mean_cp10k']=np.log1p(p.mean_cp10k)
p.to_csv(out/'singlecell_sample_celltype_pseudobulk.csv',index=False)
# OA WB/NWB within-donor differences exclude controls. In each cell type all 8 donors represented.
rows=[]
for ct,z in p[p.trait=='OA'].groupby('celltype'):
    wide=z.pivot_table(index='sample',columns='group',values=['log_mean_cp10k','detection_pct','mean_log_depth'],aggfunc='mean')
    for metric in ['log_mean_cp10k','detection_pct']:
        if set(wide[metric].columns)<={'NWB','WB'} and len(wide)>=4:
            d=wide[metric]['NWB']-wide[metric]['WB']
            w=stats.wilcoxon(d.to_numpy()) if len(d)>0 else None
            rows.append({'celltype':ct,'metric':metric,'comparison':'NWB_minus_WB_within_donor','n_donors':len(d),'mean_delta':np.mean(d),'median_delta':np.median(d),'p_wilcoxon':w.pvalue,'delta_values':d.to_dict()})
r=pd.DataFrame(rows)
if len(r):
    r['BH_23_test_family']=multipletests(r.p_wilcoxon,method='fdr_bh')[1]
    r.to_csv(out/'singlecell_within_donor_zone.csv',index=False)
    print('WITHIN-DONOR OA ZONES\n',r.to_string(index=False),flush=True)
# Group comparison restricted to types present in all 3 controls and 8 OA individuals; Kruskal not appropriate, permutation donor trait.
# Stronger comparisons are within weight-bearing status at donor level; WB data exist in every donor.
for zone in ['WB','NWB']:
    pooled=p[(p.group==zone)|(p.trait=='Control')]
    rows=[]
    for ct,z in pooled.groupby('celltype'):
        a=z[z.trait=='OA']['log_mean_cp10k'];b=z[z.trait=='Control']['log_mean_cp10k']
        if min(len(a),len(b))>=3:
            # Mann Whitney test equivalent to all individual-label permutation ranks
            u=stats.mannwhitneyu(a,b,alternative='two-sided')
            rows.append({'zone':zone,'celltype':ct,'OA_n':len(a),'Control_n':len(b),'median_diff_OA_minus_Control':np.median(a)-np.median(b),'p_MannWhitney':u.pvalue})
    r=pd.DataFrame(rows)
    if len(r):
        r['BH_across_celltypes']=multipletests(r.p_MannWhitney,method='fdr_bh')[1]
        r.to_csv(out/f'singlecell_{zone}_vs_control_pseudobulk.csv',index=False)
        print('ZONE vs CONTROL',zone,'\n',r.to_string(index=False),flush=True)
# explicit per-cell type marker Spearman, collapsed independently to nearest sample zones
rows=[]
for ct,z in obs.groupby('celltype'):
    for (donor,zone),x in z.groupby(['sample','group']):
        if len(x)>=20:
            for g in ['MMP13','MMP3','ADAMTS4','ADAMTS5','POSTN','FAP']:
                rows.append({})
    for g in ['MMP13','MMP3','ADAMTS4','ADAMTS5','POSTN','FAP']:
        t=z.groupby(['sample','group'])[['CTSS',g]].apply(lambda x:np.log1p((x/x.nCount_RNA*1e4).mean()))
        t=t.groupby(level=0).size().rename('n').to_frame().join(t)
        t=t[t.n>=20]
        if len(t)<5:continue
        rho,pv=stats.spearmanr(t.CTSS,t[g])
        rows[-1]={'celltype':ct,'gene':g,'n_donor_zones':len(t),'rho':rho,'p':pv}
r=pd.DataFrame([x for x in rows if x]);r.to_csv(out/'singlecell_donor_celltype_marker_spearman.csv',index=False)
print('Cell/donors/cell types:',len(obs),obs['sample'].nunique(),obs.celltype.nunique(),flush=True)
print('LAST',r.to_string(index=False),flush=True)
