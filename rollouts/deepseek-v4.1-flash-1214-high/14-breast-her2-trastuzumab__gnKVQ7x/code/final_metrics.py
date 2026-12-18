import json,os,sys,tarfile,gzip,io
import numpy as np,pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score
from statsmodels.stats.multitest import multipletests
out={}
# --- TCGA
j=json.load(open('/app/data/cbioportal_erbb2_tcga.json'))
def pr(k): return pd.DataFrame(j[k]).set_index('sampleId').value
cl=pd.DataFrame(j['clinical_gdc']).pivot(index='sampleId',columns='clinicalAttributeId',values='value')
g=pd.DataFrame({'cna':pr('brca_tcga_gdc_cna'),'tpm':pr('brca_tcga_gdc_mrna_seq_tpm'),'z':pr('brca_tcga_gdc_mrna_seq_tpm_Zscores'),'sample_type':cl['SAMPLE_TYPE']})
g=g[g.sample_type=='Primary Tumor']; x=g.dropna(subset=['cna','tpm'])
out['tcga']={'primary_n':int(len(g)),'cna_mrna_n':int(len(x)),'cna_counts':{str(k):int(v) for k,v in x.cna.value_counts().sort_index().items()},'median_tpm_by_cna':{str(k):float(v) for k,v in x.groupby('cna').tpm.median().items()},'spearman_cna_tpm':list(map(float,stats.spearmanr(x.cna,x.tpm))),'min_tpm_zgt1':float(g.loc[g.z>1,'tpm'].min()),'max_tpm_zle1':float(g.loc[g.z<=1,'tpm'].max()),'auc_cna2':float(roc_auc_score(x.cna==2,x.tpm))}
y=g.dropna(subset=['cna']); tab=[[int(((y.cna==2)&(y.z>1)).sum()),int(((y.cna==2)&(y.z<=1)).sum())],[int(((y.cna!=2)&(y.z>1)).sum()),int(((y.cna!=2)&(y.z<=1)).sum())]]; out['tcga']['z_gt1_table']=tab; out['tcga']['z_gt1_fisher']=list(map(float,stats.fisher_exact(tab)))
pan=pd.DataFrame({'gistic':pr('brca_tcga_pan_can_atlas_2018_gistic'),'rppa':pr('brca_tcga_pan_can_atlas_2018_rppa'),'ms':pr('brca_tcga_pan_can_atlas_2018_protein_quantification'),'mrna':pr('brca_tcga_pan_can_atlas_2018_rna_seq_v2_mrna')}).reindex(cl.index)
out['tcga']['pan correlations']={}
for a,b in [('gistic','rppa'),('gistic','mrna'),('gistic','ms'),('mrna','rppa')]:
 q=pan[[a,b]].dropna(); out['tcga']['pan correlations'][a+'_'+b]={'n':int(len(q)),'rho':float(stats.spearmanr(q[a],q[b]).statistic),'p':float(stats.spearmanr(q[a],q[b]).pvalue)}
out['tcga']['rppa_by_gistic']={str(k):{'n':int(v['count']),'median':float(v['median'])} for k,v in pan.dropna(subset=['gistic','rppa']).groupby('gistic').rppa.agg(['count','median']).to_dict('index').items()}
out['tcga']['ms_by_gistic']={str(k):{'n':int(v['count']),'median':float(v['median'])} for k,v in pan.dropna(subset=['gistic','ms']).groupby('gistic').ms.agg(['count','median']).to_dict('index').items()}
# --- CCLE
j2=json.load(open('/app/data/cbioportal_ccle_erbb2.json')); cl2=pd.DataFrame(j2['ccle_broad_2019_clinical']).pivot(index='sampleId',columns='clinicalAttributeId',values='value')
def p2(k): return pd.DataFrame(j2[k]).set_index('sampleId').value
cc=pd.DataFrame({'cna':p2('ccle_broad_2019_cna'),'mrna':p2('ccle_broad_2019_rna_seq_mrna'),'prot':p2('ccle_broad_2019_protein_quantification')}).reindex(cl2.index); cc['lineage']=cl2.LINEAGE
b=cc[cc.lineage=='breast']; bm=b.dropna(subset=['cna','mrna']); bp=b.dropna(subset=['mrna','prot'])
tab=pd.crosstab(bm.cna==2,bm.mrna>bm.mrna.median()); out['ccle']={'breast_cna_mrna_n':int(len(bm)),'cna_counts':{str(k):int(v) for k,v in bm.cna.value_counts().sort_index().items()},'median_mrna_by_cna':{str(k):float(v) for k,v in bm.groupby('cna').mrna.median().items()},'spearman_cna_mrna':list(map(float,stats.spearmanr(bm.cna,bm.mrna))),'auc_cna2':float(roc_auc_score(bm.cna==2,bm.mrna)),'above_median_table':tab.values.tolist(),'above_median_fisher':list(map(float,stats.fisher_exact(tab))),'breast_mrna_protein_n':int(len(bp)),'spearman_mrna_protein':list(map(float,stats.spearmanr(bp.mrna,bp.prot)))}
# --- GTEx
gt=json.load(open('/app/data/gtex_erbb2_gene_expression.json'))['data']; br=[x for x in gt if x['tissueSiteDetailId']=='Breast_Mammary_Tissue'][0]['data']; allv=[v for x in gt for v in x['data']]
out['gtex']={'breast_n':len(br),'breast_median':float(np.median(br)),'breast_p95':float(np.quantile(br,.95)),'breast_max':float(max(br)),'all_n':len(allv),'all_median':float(np.median(allv)),'all_p95':float(np.quantile(allv,.95)),'all_p99':float(np.quantile(allv,.99)),'all_max':float(max(allv))}
# --- Project Score2
D=pd.read_csv('/app/data/ProjectScore2_binary_matrix.tsv',sep='\t',header=None,dtype=str); names=D.iloc[0,3:].tolist(); ids=D.iloc[1,3:].tolist(); src=D.iloc[2,3:].tolist(); genes=D.iloc[5:,1].tolist(); vals=D.iloc[5:,3:].apply(pd.to_numeric,errors='coerce').values; e=vals[genes.index('ERBB2')]
M=pd.DataFrame({'id':ids,'name':names,'src':src,'call':e}); md=M.groupby('id').agg(name=('name','first'),dep_any=('call','max'),dep_all=('call','min'),n=('call','size'),src=('src',lambda x:','.join(sorted(set(x))))); ml=pd.read_csv('/app/data/model_list_latest.csv.gz').drop_duplicates('model_id'); md=md.merge(ml[['model_id','tissue']],left_index=True,right_on='model_id',how='left')
brs=md[md.tissue=='Breast']; out['projectscore']={'unique_models':int(len(md)),'all_dep_any':int(md.dep_any.sum()),'breast_n':int(len(brs)),'breast_dep_any':int(brs.dep_any.sum()),'breast_dep_all':int(brs.dep_all.sum())}
brs['key']=brs.name.map(lambda s:str(s).upper().replace(' ','').replace('-','').replace('_','')); cc['key']=cc.name.map(lambda s:str(s).upper().replace(' ','').replace('-','').replace('_','')) if 'name' in cc.columns else None
# add CCLE names properly
cc['NAME']=cl2.NAME; cc['key']=cc.NAME.map(lambda s:str(s).upper().replace(' ','').replace('-','').replace('_',''))
k=brs.merge(cc[cc.lineage=='breast'],on='key'); out['projectscore']['matched_breast_n']=int(len(k))
for lab,col,cond in [('cna2','cna',lambda z:z.cna==2),('mrna100','mrna',lambda z:z.mrna>100),('mrna200','mrna',lambda z:z.mrna>200)]:
 q=k.dropna(subset=[col,'dep_any']); tab=pd.crosstab(cond(q),q.dep_any); q2=k.dropna(subset=[col,'dep_all']); tab2=pd.crosstab(cond(q2),q2.dep_all); out['projectscore'][lab]={'any_table':tab.values.tolist(),'any_fisher':list(map(float,stats.fisher_exact(tab))),'all_table':tab2.values.tolist(),'all_fisher':list(map(float,stats.fisher_exact(tab2)))}
# --- GSE60182
r6=pd.read_csv('/app/analysis/GSE60182_HER2KD_DE.tsv',sep='\t',index_col=0); out['gse60182']={'raw_erbb2_fpkm_ctrl':float(116.1748871),'raw_erbb2_fpkm_kd':float(26.51000269),'erbb2':r6.loc['ERBB2'].to_dict(),'deg_abs1_fdr05':int(((r6.padj<.05)&(r6.log2FC.abs()>1)).sum())}
res7=pd.read_csv('/app/analysis/GSE71347_HER2KD_DE.tsv',sep='\t',index_col=0); out['gse71347']={'erbb2_probe_216836_s_at':res7.loc['216836_s_at'].to_dict(),'erbb2_probe_210930_s_at':res7.loc['210930_s_at'].to_dict(),'probes_abs05_fdr05':int(((res7.padj<.05)&(res7.log2FC.abs()>.5)).sum())}
# cross dataset concordance
a=res7.groupby(res7['symbol']).log2FC.mean(); bb=r6.groupby(r6.index).log2FC.mean(); common=a.index.intersection(bb.index); out['cross_kd']={'n_genes':len(common),'pearson':float(stats.pearsonr(a[common],bb[common]).statistic),'spearman':float(stats.spearmanr(a[common],bb[common]).statistic)}
sig=[s for s in r6[r6.padj<.05].index if s in a.index]; out['cross_kd']['sig_n']=len(sig); out['cross_kd']['sig_pearson']=float(stats.pearsonr(a[sig],bb[sig]).statistic)
# --- GSE284388
x=pd.read_excel('/app/data/geo/GSE284388_counts.xlsx'); cnt=x.iloc[:,7:].apply(pd.to_numeric,errors='coerce').fillna(0); cnt.index=x.SYMBOL.astype(str).str.upper(); cnt=cnt.loc[~cnt.index.duplicated()]; cols=list(cnt.columns); cpm=cnt.div(cnt.sum(axis=0),axis=1)*1e6; L=np.log2(cpm+1)
def de(g1,g2):
 A=L.loc[:,g1]; B=L.loc[:,g2]; ma=A.mean(axis=1); mb=B.mean(axis=1); va=A.var(axis=1,ddof=1)/A.shape[1]; vb=B.var(axis=1,ddof=1)/B.shape[1]; t=(ma-mb)/np.sqrt(va+vb); df=(va+vb)**2/(va**2/(A.shape[1]-1)+vb**2/(B.shape[1]-1)); p=2*stats.t.sf(abs(t),df); q=pd.Series(np.nan,index=cnt.index); q.iloc[np.isfinite(p)]=multipletests(p[np.isfinite(p)],method='fdr_bh')[1]; return pd.DataFrame({'log2FC':ma-mb,'t':t,'p':p,'padj':q})
her=[c for c in cols if c.startswith('Her')]; bios=[c for c in cols if c.startswith('Bios')]; con=[c for c in cols if c.startswith('Con')]; rh=de(her,con); rb=de(bios,con); rdir=de(her,bios)
ccgene=['AURKA','AURKB','BUB1','BUB1B','CCNA2','CCNB1','CCNE1','CDC20','CDC6','CDK1','CDCA8','CENPE','CENPF','DEPDC1','DLGAP5','KIF11','KIF14','KIF18A','KIF23','MKI67','NCAPG','NUSAP1','PLK1','PRC1','RRM2','TOP2A','TPX2','UBE2C']
out['gse284388']={'n':{'Herceptin':len(her),'Biosimilar':len(bios),'Control':len(con)},'erbb2_her_vs_ctrl':rh.loc['ERBB2'].to_dict(),'deg_fdr05_abs05':int(((rh.padj<.05)&(rh.log2FC.abs()>.5)).sum()),'deg_fdr05':int((rh.padj<.05).sum()),'cellcycle_median_log2fc':float(rh.reindex(ccgene).log2FC.median()),'cellcycle_down':int((rh.reindex(ccgene).log2FC<0).sum()),'her_vs_bio_pearson_all':float(stats.pearsonr(rh.log2FC,rb.log2FC).statistic),'her_vs_bio_spearman_top500':float(stats.spearmanr(rh.log2FC.reindex(rh.t.abs().nlargest(500).index),rb.log2FC.reindex(rh.t.abs().nlargest(500).index)).statistic),'her_vs_bio_direct_erbb2':rdir.loc['ERBB2'].to_dict()}
# --- GSE55005
out['gse55005']={}
for cell,fn in [('BT474','GSE55005_bt474.xls'),('BTR50','GSE55005_btr50.xls'),('HCC1954','GSE55005_hcc1954.xls')]:
 d=pd.read_excel('/app/data/geo/'+fn,index_col=0).apply(pd.to_numeric,errors='coerce'); fc=np.log2((d.iloc[:,1]+1)/(d.iloc[:,0]+1)); out['gse55005'][cell]={'n_samples_per_condition':1,'erbb2_counts':[float(d.loc['ERBB2'].iloc[0]),float(d.loc['ERBB2'].iloc[1])],'cellcycle_median_log2fc':float(fc.reindex(ccgene).median()),'cellcycle_down':int((fc.reindex(ccgene)<0).sum())}
# --- GSE161743
df=pd.read_excel('/app/data/geo/GSE161743_norm.xlsx',header=0,index_col=0); pairs=[(c,c[:-2]+'-R') for c in df.columns if c.endswith('-O') and c[:-2]+'-R' in df.columns]; ratios=np.log2((df.loc['ERBB2',[a for a,b in pairs]].values+1)/(df.loc['ERBB2',[b for a,b in pairs]].values+1)); out['gse161743']={'paired_n':len(pairs),'erbb2_post_pre_log2_median':float(np.median(ratios)),'wilcoxon_p':float(stats.wilcoxon(ratios).pvalue)}
# --- GSE300628
D3=pd.read_csv('/app/data/geo/GSE300628_Cuff_Gene_Counts.csv.gz',index_col=0); X3=np.log2(D3.div(D3.sum(axis=0),axis=1)*1e6+1); out['gse300628']={}
for name,hi,lo in [('HCC1954',['HCChi1','HCChi2'],['HCClo1','HCClo2']),('21NT',['NThi1','NThi2'],['NTlo1','NTlo2']),('21PT',['PThi1','PThi2'],['PTlo1','PTlo2'])]: out['gse300628'][name]={'erbb2_hi_minus_lo':float(X3.loc['ERBB2',hi].mean()-X3.loc['ERBB2',lo].mean()),'cc_median_hi_minus_lo':float(np.median(X3.reindex(ccgene)[hi].mean(axis=1)-X3.reindex(ccgene)[lo].mean(axis=1)))}
# --- GSE160018
t=tarfile.open('/app/data/geo/GSE160018_RAW.tar'); dfs=[]
for m in t.getmembers():
 b=gzip.decompress(t.extractfile(m).read()); dd=pd.read_csv(io.BytesIO(b),sep='\t',header=None,names=['gene','value']).set_index('gene')['value']; dfs.append(dd.rename(m.name.split('_')[0]))
X16=pd.concat(dfs,axis=1); out['gse160018']={}
for cell,ctrl,tr in [('SKBR3','GSM4852543','GSM4852544'),('BT474m1','GSM4852547','GSM4852548')]:
 fc=np.log2(X16[tr]+1)-np.log2(X16[ctrl]+1); out['gse160018'][cell]={'n_per_condition':1,'erbb2_log2fc':float(fc.loc['ERBB2|2064'])}
json.dump(out,open('/app/analysis/final_metrics.json','w'),indent=2,default=float)
print(json.dumps(out,indent=2,default=float))
