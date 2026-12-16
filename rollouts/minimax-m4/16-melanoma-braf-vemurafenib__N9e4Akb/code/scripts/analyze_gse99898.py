import io,re
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import pearsonr,spearmanr

# Archive metadata in series order maps SAMPLE 1..38 to GSM2663924..GSM2663961.
# This mapping was checked against each GSM's normalized table (best-correlation sample matched series order).
meta=pd.read_json('/app/analysis/outputs/GSE99898_sample_metadata.json')
meta['sample_column']=[f'SAMPLE {i}' for i in range(1,len(meta)+1)]
meta['patient']=meta.title.str.extract(r'Patient\s+(\d+)').astype(int)
meta['timepoint']=meta.title.str.extract(r'\b(PRE|EDT|PROG)\b')
meta['drug']=np.select([meta.title.str.contains('vemurafenib',case=False),meta.title.str.contains('dabtrafenib',case=False)&meta.title.str.contains('trametinib',case=False),meta.title.str.contains('dabrafenib',case=False)],
                       ['vemurafenib','dabrafenib+trametinib','dabrafenib'],default='other')
raw=pd.read_csv('/app/analysis/data/GSE99898_Non-normalized_data.txt.gz',sep='\t',encoding='latin1',dtype=str)
sample_cols=meta.sample_column.tolist()
pval_cols=[]
for i,c in enumerate(sample_cols):
    pc='Detection Pval' if i==0 else f'Detection Pval.{i}'
    pval_cols.append(pc)
for c in sample_cols+pval_cols:raw[c]=pd.to_numeric(raw[c],errors='coerce')
raw=raw.dropna(subset=sample_cols).copy()
raw=raw.set_index('ID_REF')
X=raw[sample_cols].copy();P=raw[pval_cols].copy();P.columns=sample_cols
# Log2 and quantile normalisation of raw intensities.
L=np.log2(X+1)
order=np.sort(L.to_numpy(),axis=0)
rank_mean=order.mean(axis=1)
def qnorm(col):
    ranks=col.rank(method='min').astype(int)-1
    return pd.Series(rank_mean[ranks.to_numpy()],index=col.index)
Q=L.apply(qnorm,axis=0)
Q.columns=meta.gsm.tolist();P.columns=meta.gsm.tolist()
# Platform annotation.
text=Path('/app/analysis/data/GSE99898_all.soft').read_text(errors='replace')
s=text.index('^PLATFORM = GPL10558');a=text.index('!platform_table_begin',s)+len('!platform_table_begin');b=text.index('!platform_table_end',a)
ann=pd.read_csv(io.StringIO(text[a:b].strip()),sep='\t',usecols=['ID','Symbol','Probe_Type'],low_memory=False)
ann=ann.drop_duplicates('ID').set_index('ID').reindex(Q.index)
ann.to_csv('/app/analysis/outputs/GSE99898_probe_annotation.tsv',sep='\t')
print('raw probes retained',len(Q),'malformed rows dropped',47325-len(Q),'probes with symbol',int(ann.Symbol.notna().sum()))
# Gene-level expression: use the highest-mean-intensity probe per symbol.
Qsym=Q.join(ann[['Symbol','Probe_Type']])
Qsym=Qsym[Qsym.Symbol.notna() & (Qsym.Symbol.astype(str).str.strip()!='')]
probe_mean=Qsym[meta.gsm.tolist()].mean(axis=1)
Qsym=Qsym.assign(probe_mean=probe_mean).sort_values('probe_mean',ascending=False).drop_duplicates('Symbol').set_index('Symbol')
G=Qsym[meta.gsm.tolist()].copy()
Pgene=P.join(ann[['Symbol']]).groupby('Symbol').min().reindex(G.index)
G.to_csv('/app/analysis/outputs/GSE99898_gene_level_quantile_normalized.tsv.gz',sep='\t',compression='gzip')
meta.to_csv('/app/analysis/outputs/GSE99898_sample_metadata_processed.tsv',sep='\t',index=False)
# Independent A375 signature mapped to symbols.
a375=pd.read_csv('/app/analysis/outputs/GSE190071_A375_24h_vemurafenib_differential.tsv',sep='\t')
gmap=pd.read_csv('/app/analysis/data/ensembl_gene_map.tsv',sep='\t');gmap.columns=['gene_id','gene_name','gene_type']
a375=a375.merge(gmap[['gene_id','gene_name']],on='gene_id',how='left').dropna(subset=['gene_name'])
a375=a375.groupby('gene_name').agg(log2FC=('log2FC','mean'),padj=('padj','min')).sort_index()
sig=pd.read_csv('/app/analysis/outputs/GSE190071_A375_24h_vemurafenib_signature.tsv',sep='\t').merge(gmap[['gene_id','gene_name']],on='gene_id',how='left').dropna(subset=['gene_name'])
up=sig.loc[sig.direction=='up','gene_name'].unique().tolist();down=sig.loc[sig.direction=='down','gene_name'].unique().tolist()
up=[g for g in up if g in G.index];down=[g for g in down if g in G.index]
print('A375 signature symbols on array',len(up),len(down))
score=G.loc[up].mean(axis=0)-G.loc[down].mean(axis=0)
panel=['DUSP4','DUSP6','DUSP5','SPRY2','SPRY4','ETV4','ETV5','FOSL1','PHLDA1','CCND1']
panel=[g for g in panel if g in G.index]
# Paired early on-treatment contrasts.
rows=[];fc_vectors={}
for patient,g in meta.groupby('patient'):
    if not {'PRE','EDT'}.issubset(set(g.timepoint)):continue
    pre=g.loc[g.timepoint=='PRE','gsm'].iloc[0];edt=g.loc[g.timepoint=='EDT','gsm'].iloc[0]
    fc=G[edt]-G[pre]
    expressed=(Pgene[pre]<0.05)|(Pgene[edt]<0.05)
    shared=fc.index.intersection(a375.index).intersection(expressed.index[expressed])
    r,p=pearsonr(fc.loc[shared],a375.loc[shared,'log2FC']);rho,ps=spearmanr(fc.loc[shared],a375.loc[shared,'log2FC'])
    rows.append({'patient':patient,'drug':g.drug.iloc[0],'pre_gsm':pre,'edt_gsm':edt,
                 'detected_genes':int(expressed.sum()),'genes_abs_log2FC_ge1':int((fc[expressed].abs()>=1).sum()),
                 'A375_response_pearson_r':r,'A375_response_spearman_rho':rho,
                 'signature_score_delta':float(score[edt]-score[pre]),
                 'MAPK_panel_mean_log2FC':float(fc.loc[panel].mean())})
    for gene in panel:rows[-1]['MAPK_'+gene]=float(fc[gene])
    fc_vectors[patient]=fc
res=pd.DataFrame(rows).sort_values(['drug','patient'])
res.to_csv('/app/analysis/outputs/GSE99898_paired_early_ontreatment_contrasts.tsv',sep='\t',index=False)
print('\nPAIRED EARLY ON-TREATMENT')
print(res[['patient','drug','detected_genes','genes_abs_log2FC_ge1','A375_response_pearson_r','signature_score_delta','MAPK_panel_mean_log2FC']].to_string(index=False))
vem=res[res.drug=='vemurafenib']
print('\nVEMURAFENIB EARLY PAIRS n',len(vem))
for metric in ['A375_response_pearson_r','signature_score_delta','MAPK_panel_mean_log2FC','genes_abs_log2FC_ge1']:
    print(metric,vem[metric].tolist(),'mean',vem[metric].mean())
print('\nMAPK PANEL VEMURAFENIB')
print(vem[['patient']+['MAPK_'+g for g in panel]].to_string(index=False))
# Save the two vemurafenib logFC vectors.
pd.DataFrame({f'patient_{p}':fc_vectors[p] for p in vem.patient}).to_csv('/app/analysis/outputs/GSE99898_vemurafenib_early_log2FC.tsv.gz',sep='\t',compression='gzip')
