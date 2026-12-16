import numpy as np,pandas as pd
from scipy.stats import pearsonr,spearmanr,ttest_ind
import statsmodels.formula.api as smf

meta=pd.read_json('/app/analysis/outputs/GSE188469_sample_metadata.json')
counts=pd.read_pickle('/app/analysis/outputs/GSE188469_counts.pkl')
ann=pd.read_csv('/app/analysis/outputs/GSE188469_gene_annotation.tsv',sep='\t',index_col=0)
# DESeq-style median-of-ratios size factors.
positive=(counts>0).all(axis=1)
geo=np.exp(np.log(counts.loc[positive]).mean(axis=1))
sf=counts.loc[positive].div(geo,axis=0).median(axis=0)
norm=counts.div(sf,axis=1)
log= np.log2(norm+1)
log.to_pickle('/app/analysis/outputs/GSE188469_log2_normalized.pkl')
meta=meta.set_index('gsm').loc[counts.columns].reset_index().rename(columns={'index':'gsm'})
meta['size_factor']=sf.values
meta['library_size']=counts.sum(axis=0).values
meta.to_csv('/app/analysis/outputs/GSE188469_sample_metadata_processed.tsv',sep='\t',index=False)
print('size factors',sf.min(),sf.max(),'library size range',meta.library_size.min(),meta.library_size.max())
# Replicate concordance within each biological group.
rep=[]
# Build a stable biological-group label from title, removing replicate text.
def base_title(t):
    import re
    return re.sub(r' - rep [A-Z0-9]+$','',str(t))
meta['group_title']=meta.title.map(base_title)
for key,g in meta.groupby('group_title'):
    if len(g)>=2:
        vals=[]
        for i in range(len(g)):
            for j in range(i+1,len(g)):
                vals.append(pearsonr(log[g.gsm.iloc[i]],log[g.gsm.iloc[j]])[0])
        rep.append({'group_title':key,'n':len(g),'mean_replicate_r':np.mean(vals)})
rep=pd.DataFrame(rep)
print('replicate Pearson r median',rep.mean_replicate_r.median(),'min',rep.mean_replicate_r.min(),'n groups',len(rep))
# Independent A375 24 h vemurafenib response.
a375=pd.read_csv('/app/analysis/outputs/GSE190071_A375_24h_vemurafenib_differential.tsv',sep='\t').set_index('gene_id')
sig=pd.read_csv('/app/analysis/outputs/GSE190071_A375_24h_vemurafenib_signature.tsv',sep='\t')
up=sig.loc[sig.direction=='up','gene_id'].tolist();down=sig.loc[sig.direction=='down','gene_id'].tolist()
up=[g for g in up if g in log.index];down=[g for g in down if g in log.index]
print('A375 signature genes present',len(up),len(down))
meta['signature_score']=[log.loc[up,g].mean()-log.loc[down,g].mean() for g in meta.gsm]
meta['mapk_panel_score']=None
panel=['DUSP4','DUSP6','DUSP5','SPRY2','SPRY4','ETV4','ETV5','FOSL1','PHLDA1','CCND1']
sym2ids={}
for gid,row in ann.iterrows():
    if isinstance(row.gene_name,str):sym2ids.setdefault(row.gene_name,[]).append(gid)
panel_ids={s:[g for g in sym2ids.get(s,[]) if g in log.index] for s in panel}
print('MAPK panel IDs',panel_ids)
# For the panel, lower expression after inhibition is the expected direction; report mean log2FC separately.
# Cell-line treatment contrasts at 24 h (all four melanoma lines) and 18 h controls.
def contrast(cell,hours,cond='vemurafenib',control='DMSO',source='melanoma'):
    g=meta[(meta.cell_line==cell)&(meta.hours==hours)&(meta.condition.isin([cond,control]))]
    if len(g)==0:return None
    tr=log[g.loc[g.condition==cond,'gsm']].mean(axis=1);ct=log[g.loc[g.condition==control,'gsm']].mean(axis=1)
    fc=tr-ct
    expressed=((norm[g.gsm].mean(axis=1)>=10))
    shared=fc.index.intersection(a375.index).intersection(expressed.index[expressed])
    r,p=pearsonr(fc.loc[shared],a375.loc[shared,'log2FC'])
    rho,ps=spearmanr(fc.loc[shared],a375.loc[shared,'log2FC'])
    out={'cell_line':cell,'hours':hours,'genotype':g.genotype.iloc[0],'n_treated':int((g.condition==cond).sum()),'n_control':int((g.condition==control).sum()),
         'expressed_genes':int(expressed.sum()),'genes_abs_log2FC_ge1':int((fc[expressed].abs()>=1).sum()),
         'median_abs_log2FC_expressed':float(fc[expressed].abs().median()),
         'A375_response_pearson_r':r,'A375_response_pearson_p':p,'A375_response_spearman_rho':rho,
         'signature_score_delta':float(g.loc[g.condition==cond,'signature_score'].mean()-g.loc[g.condition==control,'signature_score'].mean())}
    for s,ids in panel_ids.items():
        out['MAPK_'+s]=float(fc.loc[ids].mean()) if ids else np.nan
    out['MAPK_panel_mean_log2FC']=float(np.nanmean([out['MAPK_'+s] for s in panel]))
    return out,fc
rows=[];fcs={}
for cell in ['MaMel21','MaMel63a','SBcl2','WM3438']:
    o,fc=contrast(cell,24);rows.append(o);fcs[(cell,24)]=fc
for cell in ['SBcl2','WM3438']:
    o,fc=contrast(cell,18);rows.append(o);fcs[(cell,18)]=fc
# HDF donors at 4,8,18 h use donor labels parsed from titles.
meta['donor']=meta.title.str.extract(r'^(HDF-[AB])')[0]
for donor in ['HDF-A','HDF-B']:
    for h in [4,8,18]:
        g=meta[(meta.donor==donor)&(meta.hours==h)&(meta.condition.isin(['vemurafenib','DMSO']))]
        tr=log[g.loc[g.condition=='vemurafenib','gsm']].mean(axis=1);ct=log[g.loc[g.condition=='DMSO','gsm']].mean(axis=1);fc=tr-ct
        expressed=norm[g.gsm].mean(axis=1)>=10;shared=fc.index.intersection(a375.index).intersection(expressed.index[expressed])
        r,p=pearsonr(fc.loc[shared],a375.loc[shared,'log2FC'])
        rows.append({'cell_line':donor,'hours':h,'genotype':'BRAF wild-type fibroblast','n_treated':2,'n_control':2,
                     'expressed_genes':int(expressed.sum()),'genes_abs_log2FC_ge1':int((fc[expressed].abs()>=1).sum()),
                     'median_abs_log2FC_expressed':float(fc[expressed].abs().median()),'A375_response_pearson_r':r,
                     'A375_response_pearson_p':p,'A375_response_spearman_rho':spearmanr(fc.loc[shared],a375.loc[shared,'log2FC'])[0],
                     'signature_score_delta':float(g.loc[g.condition=='vemurafenib','signature_score'].mean()-g.loc[g.condition=='DMSO','signature_score'].mean()),
                     'MAPK_panel_mean_log2FC':np.nan})
        fcs[(donor,h)]=fc
res=pd.DataFrame(rows)
res.to_csv('/app/analysis/outputs/GSE188469_vemurafenib_contrasts.tsv',sep='\t',index=False)
print('\nCONTRASTS')
print(res[['cell_line','hours','genotype','genes_abs_log2FC_ge1','median_abs_log2FC_expressed','A375_response_pearson_r','signature_score_delta','MAPK_panel_mean_log2FC']].to_string(index=False))
# Primary genotype comparison uses the four melanoma cell-line contrasts at 24 h (two biological lines per genotype).
p24=res[(res.hours==24)&res.cell_line.isin(['MaMel21','MaMel63a','SBcl2','WM3438'])].copy()
p24['mutant']=p24.cell_line.isin(['MaMel21','MaMel63a'])
for metric in ['A375_response_pearson_r','signature_score_delta','MAPK_panel_mean_log2FC','genes_abs_log2FC_ge1','median_abs_log2FC_expressed']:
    a=p24.loc[p24.mutant,metric];b=p24.loc[~p24.mutant,metric]
    print(f'PRIMARY24 {metric}: V600E lines={a.tolist()} WT lines={b.tolist()} delta_mean={a.mean()-b.mean():.4f}')
# Exact cell-line permutation test. With two biological lines per genotype the smallest
# attainable one-sided p value is 1/6; replicate-level p values would be pseudoreplication.
import itertools
perm=[]
labels=['MaMel21','MaMel63a','SBcl2','WM3438']
for metric,greater in [('A375_response_pearson_r',True),('signature_score_delta',True),('MAPK_panel_mean_log2FC',False)]:
    vals=p24.set_index('cell_line')[metric]
    obs=vals[['MaMel21','MaMel63a']].mean()-vals[['SBcl2','WM3438']].mean()
    stats=[]
    for mut in itertools.combinations(labels,2):
        wt=[x for x in labels if x not in mut]
        stats.append(vals[list(mut)].mean()-vals[wt].mean())
    p=sum((s>=obs if greater else s<=obs) for s in stats)/len(stats)
    perm.append({'metric':metric,'observed_delta':obs,'exact_one_sided_p':p,'n_permutations':len(stats)})
perm=pd.DataFrame(perm)
perm.to_csv('/app/analysis/outputs/GSE188469_primary24_exact_cell_line_permutation.tsv',sep='\t',index=False)
print('EXACT CELL-LINE PERMUTATION')
print(perm.to_string(index=False))
# Vehicle control: DMSO versus untreated HDF, paired by donor.
veh=[]
for donor in ['HDF-A','HDF-B']:
    g=meta[(meta.donor==donor)&(meta.condition.isin(['DMSO','untreated']))]
    fc=log[g.loc[g.condition=='DMSO','gsm']].mean(axis=1)-log[g.loc[g.condition=='untreated','gsm']].mean(axis=1)
    expressed=norm[g.gsm].mean(axis=1)>=10
    veh.append({'donor':donor,'genes_abs_log2FC_ge1':int((fc[expressed].abs()>=1).sum()),'median_abs_log2FC':float(fc[expressed].abs().median()),
                'signature_score_delta':float(g.loc[g.condition=='DMSO','signature_score'].mean()-g.loc[g.condition=='untreated','signature_score'].mean())})
veh=pd.DataFrame(veh);veh.to_csv('/app/analysis/outputs/GSE188469_HDF_vehicle_control.tsv',sep='\t',index=False)
print('\nVEHICLE CONTROL DMSO_vs_untreated')
print(veh.to_string(index=False))
# Save the four primary logFC vectors and a prespecified MAPK gene table.
fcout=pd.DataFrame({f'{c}_24h':fcs[(c,24)] for c in ['MaMel21','MaMel63a','SBcl2','WM3438']})
fcout=fcout.join(ann[['gene_name','gene_type']])
fcout.to_csv('/app/analysis/outputs/GSE188469_primary24_log2FC.tsv.gz',sep='\t',compression='gzip')
panel_rows=[]
for s,ids in panel_ids.items():
    for cell in ['MaMel21','MaMel63a','SBcl2','WM3438']:
        panel_rows.append({'gene':s,'cell_line':cell,'log2FC':float(fcs[(cell,24)].loc[ids].mean()) if ids else np.nan})
pd.DataFrame(panel_rows).to_csv('/app/analysis/outputs/GSE188469_MAPK_panel_log2FC.tsv',sep='\t',index=False)
print('\nMAPK PANEL')
print(pd.DataFrame(panel_rows).pivot(index='gene',columns='cell_line',values='log2FC').to_string())
