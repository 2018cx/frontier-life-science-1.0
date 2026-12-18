from pathlib import Path
import re, tarfile
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

ROOT=Path('/app')
ARCHIVE=ROOT/'data/raw/PXD047324_BA09_searches.tgz'
def read(name):
 with tarfile.open(ARCHIVE) as a:
  return pd.read_csv(a.extractfile('Erika_BA09_searches_Uniprot202004_DeqMS_phospho_v2-3_20200929_11.55/'+name),sep='\t',na_values='NA')
protein=read('proteins_table.txt');ptm=read('ptm_peptidetable.txt')
meta=pd.DataFrame([
('DLB',1),('DLB',1),('PDD',1),('Control',1),('Control',1),('PDD',1),('AD',1),('AD',1),
('PDD',2),('Control',2),('DLB',2),('PDD',2),('DLB',2),('AD',2),('Control',2),('AD',2),
('DLB',3),('PDD',3),('AD',3),('DLB',3),('Control',3),('AD',3),('Control',3),('PDD',3),
('AD',4),('Control',4),('Control',4),('DLB',4),('PDD',4),('AD',4),('PDD',4),('AD',4)],
columns=['group','set'])
channels_order=['127N','127C','128N','128C','129N','129C','130N','130C']*4
meta['channel']=channels_order
meta['donor']=meta['group']+'_'+meta.index.map(str)
print('BA09 donor metadata',meta.groupby('group').size().to_dict())
# PTM channels already log2 normalization as sums of pooled 126 and 131 are complementary under sum-to-zero procedure.
# Verify this with a check, and do not double-log the values.
def channel_metadata(col):
 m=re.fullmatch(r'set([1-4])_tmt10plex_(\w+)',col)
 if not m:return None
 set_id,channel=m.groups()
 if channel in ['126','131']:return {'column':col,'set':int(set_id),'channel':channel,'group':'POOLED','sample':'POOL','source':'POOL'}
 rows=meta[(meta.set==int(set_id))&(meta.channel==channel)]
 if len(rows)!=1:raise ValueError((col,rows))
 row=rows.iloc[0]
 return {'column':col,'set':int(set_id),'channel':channel,'group':'POOLED' if row['group'] is np.nan or pd.isna(row.group) else row.group,'sample':row['donor'],'source':row['donor']}
channels={c:channel_metadata(c) for c in ptm.columns if channel_metadata(c)}
print('channels',len(channels),'pools',sum(v['group']=='POOLED' for v in channels.values()))

def analyze(df,feature_col,protein_col,channels,label,label_file):
 out=[]
 for idx,row in df.iterrows():
  records=[]
  for col,m in channels.items():
   if m['group']=='POOLED':continue
   v=row.get(col)
   if pd.notna(v):records.append({**m,'value':float(v)})
  r=pd.DataFrame(records)
  if r.empty or len(r)<4 or r.group.nunique()<2:continue
  o={'index':idx,'feature':row[feature_col],'protein':row[protein_col],'n_samples':len(r),'n_donors':r['sample'].nunique(),'Control_n':sum(r.group=='Control')}
  for g in ['AD','DLB','PDD']:
   a=r[r.group==g].value;c=r[r.group=='Control'].value
   o[g+'_n']=len(a)
   if len(a)>=2 and len(c)>=2:
    o[g+'_mean_delta']=a.mean()-c.mean();o[g+'_median_delta']=a.median()-c.median()
    o[g+'_welch_p']=stats.ttest_ind(a,c,equal_var=False).pvalue
    # Additional plex-adjusted least-squares contrast. Balanced design uses aligned per-plex control mean.
    r2=r.copy();r2['control_center']=r2.groupby('set').value.transform(lambda x:np.mean(x[r2.loc[x.index,'group'].eq('Control')]) if sum(r2.loc[x.index,'group']=='Control') else np.nan)
    o[g+'_paired_adj_delta']=np.mean(r2.loc[r2.group.eq(g),'value']-r2.loc[r2.group.eq(g),'control_center'])-np.mean(r2.loc[r2.group.eq('Control'),'value'])
  out.append(o)
 out=pd.DataFrame(out)
 for g in ['AD','DLB','PDD']:
  if g+'_welch_p' in out:out[g+'_q']=multipletests(out[g+'_welch_p'].fillna(1),method='fdr_bh')[1]
 out.to_csv(ROOT/f'analysis/tables/{label_file}_all_stats.tsv',sep='\t',index=False)
 tau=out[out.protein.str.contains('P10636',na=False)].copy()
 tau.to_csv(ROOT/f'analysis/tables/{label_file}_MAPT_stats.tsv',sep='\t',index=False)
 print(label,'tested',len(out),'tau features',len(tau),'all tau',len(df[df[protein_col].str.contains('P10636',na=False)]))
 print('global ' + g if False else '',label)
 for g in ['AD','DLB','PDD']:
  if g+'_welch_p' in out:print(g,'all q<.05',sum(out[g+'_q']<.05),'min q',out[g+'_q'].min())
 cols=['feature','n_samples','Control_n','AD_n','AD_mean_delta','AD_welch_p','DLB_n','DLB_mean_delta','DLB_welch_p','PDD_n','PDD_mean_delta','PDD_welch_p']
 cols=[c for c in cols if c in tau]
 print(tau[cols].sort_values('AD_welch_p').head(35).to_string(index=False))
 if g+'_q' in out:pass

analyze(ptm,'Peptide sequence','Protein(s)',channels,'PhosphoBA09','PXD047324_phospho')

protein_channels={}
for col in protein.columns:
 m=re.match(r'([A-Za-z])_(.+)_set([1-4])_tmt10plex_(\w+)',col)
 if not m:continue
 prefix,name,set_id,channel=m.groups()
 if channel in ['126','131']:
  protein_channels[col]={'column':col,'set':int(set_id),'channel':channel,'group':'POOLED','sample':'POOL'}
  continue
 rows=meta[(meta.set==int(set_id))&(meta.channel==channel)]
 if len(rows)!=1:raise ValueError((col,rows))
 g=rows.iloc[0]['group']
 protein_channels[col]={'column':col,'set':int(set_id),'channel':channel,'group':'POOLED' if prefix=='X' else g,'sample':name}
analyze(protein,'Protein ID','Protein ID',protein_channels,'ProteinBA09','PXD047324_protein')

# AD vs non-AD dementia contrasts, reusing all phospho-features without dead-relativity restriction selection.
for g in ['DLB','PDD']:
 out=[]
 for idx,row in ptm.iterrows():
  a=[row[c] for c,m in channels.items() if m['group']=='AD' and pd.notna(row[c])]
  b=[row[c] for c,m in channels.items() if m['group']==g and pd.notna(row[c])]
  if len(a)<2 or len(b)<2:continue
  out.append({'index':idx,'feature':row['Peptide sequence'],'protein':row['Protein(s)'],'mean_AD_minus_other':np.mean(a)-np.mean(b),'p':stats.ttest_ind(a,b,equal_var=False).pvalue,'n_AD':len(a),'n_other':len(b)})
 z=pd.DataFrame(out);z['q']=multipletests(z.p,method='fdr_bh')[1]
 m=z[z.protein.str.contains('P10636',na=False)]
 print('AD vs',g,'tested MAPT',len(m),'all q<0.05',sum(z.q<.05),'MAPT q<0.05',sum(m.q<.05))
 print(m[['feature','mean_AD_minus_other','p','q','n_AD','n_other']].sort_values('p').head(15).to_string(index=False))
 z.to_csv(ROOT/f'analysis/tables/PXD047324_phospho_AD_vs_{g}.tsv',sep='\t',index=False)

print('Raw multiple-signal tau entries preserved at',ROOT/'analysis/tables/PXD047324_phospho_MAPT_stats.tsv')
