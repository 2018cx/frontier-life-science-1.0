import glob,os,re,gzip,numpy as np,pandas as pd
from scipy.stats import mannwhitneyu,spearmanr
# model prefix mapping from the reproducible map generated above
model_by_prefix={}
for line in open('/app/analysis/derived/breast_screen_map.txt'):
 p=line.rstrip('\n').split('\t')
 if len(p)==5 and p[0].startswith('SIDM') and p[1]!='HCC1428-BL' and p[1]!='HCC1395-BL':
  model_by_prefix[p[4].split('_c')[0].lower()]=p[1]
expr=pd.read_csv('/app/analysis/derived/ccle_breast_her2.tsv',sep='\t')
ev=expr.set_index('model_name')['ccle/CCLE_DepMap_18Q2_RNAseq_RPKM_20180502'].to_dict()
ce=pd.read_csv('/app/analysis/raw/CRISPR_KO_supplemental_information_20250624.csv')
ess=set(ce.loc[ce.common_essential.astype(str).str.lower().isin(['true','1']),'symbol'])
rows=[];genedata=[];qdata=[]
for f in sorted(glob.glob('/app/analysis/raw/raw_counts/*.read_count.tsv.gz')):
 try:d=pd.read_csv(f,sep='\t')
 except Exception:continue
 sc=[c for c in d if c.endswith('.sample')][0];pc=[c for c in d if c.endswith('.plasmid')][0]
 pfx=os.path.basename(f).split('_c')[0].lower();model=model_by_prefix.get(pfx,pfx)
 # relative abundance; log ratio makes read-depth of endpoint and plasmid cancel within guide
 lr=np.log2((d[sc].astype(float)+1)/(d[pc].astype(float)+1))
 ctrl=d.gene.eq('CTRL').to_numpy(); cmed=np.median(lr[ctrl]); lr=lr-cmed
 temp=pd.DataFrame({'gene':d.gene,'lr':lr})
 gs=temp.groupby('gene').lr.median(); gs=gs[~gs.index.duplicated()]
 # exclude only non-gene controls from null distribution later
 lg=np.log2((d[sc].astype(float)+0.5)/(d[pc].astype(float)+0.5));lg-=np.median(lg[ctrl]);tmp=pd.DataFrame({'gene':d.gene,'lr':lg});gs05=tmp.groupby('gene').lr.median()
 lg2=np.log2((d[sc].astype(float)+2)/(d[pc].astype(float)+2));lg2-=np.median(lg2[ctrl]);tmp=pd.DataFrame({'gene':d.gene,'lr':lg2});gs2=tmp.groupby('gene').lr.median()
 e=gs.get('ERBB2',np.nan)
 rows.append({'file':os.path.basename(f),'screen':os.path.basename(f).split('.')[0],'model':model,'rna_rpkm':ev.get(model,np.nan),'ERBB2_score':e,'ERBB2_p05':gs05.get('ERBB2',np.nan),'ERBB2_p2':gs2.get('ERBB2',np.nan),'essential_median':gs.reindex(list(ess)).median(),'ctrl_guide_median':0,'n_guides_ERBB2':int((d.gene=='ERBB2').sum())})
 genedata.append(pd.DataFrame({'screen':os.path.basename(f),'model':model,'gene':gs.index,'score':gs.values}))
 qdata.append({'file':os.path.basename(f),'model':model})
s=pd.DataFrame(rows)
# line-level median across replicate screens, then the two-component RNA definition from CCLE breast lines
e=expr.copy();vv=np.log2(e.iloc[:,1]+1).to_numpy().reshape(-1,1)
from sklearn.mixture import GaussianMixture
gm=GaussianMixture(2,random_state=0,n_init=20).fit(vv);hi=gm.means_.ravel().argmax();e['rna_high']=gm.predict(vv)==hi
s=s.merge(e[['model_name','rna_high']],left_on='model',right_on='model_name',how='left').drop(columns='model_name')
line=s.groupby(['model','rna_high'],dropna=False).agg(rna_rpkm=('rna_rpkm','first'),ERBB2_score=('ERBB2_score','median'),ERBB2_p05=('ERBB2_p05','median'),ERBB2_p2=('ERBB2_p2','median'),essential_median=('essential_median','median'),n_screens=('screen','count'),n_guides=('n_guides_ERBB2','first')).reset_index()
print('screens',len(s),'lines',len(line));print(line.sort_values('rna_rpkm',ascending=False).to_string(index=False))
hi_s=line[line.rna_high==True].ERBB2_score;lo_s=line[line.rna_high==False].ERBB2_score
print('\nHIGH vs LOW',hi_s.tolist(),lo_s.tolist());print('medians',hi_s.median(),lo_s.median(),'MWU',mannwhitneyu(hi_s,lo_s,alternative='less'),'effect_median_difference',hi_s.median()-lo_s.median())
print('RNA vs ERBB2 score Spearman',spearmanr(line.rna_rpkm,line.ERBB2_score))
print('high essential median vs high ERBB2',line[line.rna_high].essential_median.median(),line[line.rna_high].ERBB2_score.median())
print('pseudocount sensitivity high/low medians',line[line.rna_high][['ERBB2_p05','ERBB2_p2']].median().to_dict(),line[~line.rna_high][['ERBB2_p05','ERBB2_p2']].median().to_dict())
s.to_csv('/app/analysis/derived/sanger_raw_erbb2_screen_scores.tsv',sep='\t',index=False);line.to_csv('/app/analysis/derived/sanger_raw_erbb2_line_scores.tsv',sep='\t',index=False)
