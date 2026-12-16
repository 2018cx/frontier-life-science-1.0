import pandas as pd,numpy as np
from scipy import stats
rows=[]
# GSE34499
x=pd.read_csv('/app/analysis/gse34499_bub1_probe.csv'); b=x[x.gene=='BUB1']; v=b.log2_mpm_vs_normal
rows.append(dict(dataset='GSE34499',comparison='20 MPM lines vs common normal mesothelial reference',n_mpm=len(v),n_normal='paired reference',metric='BUB1 probe log2(MPM/normal)',mpm_mean=v.mean(),normal_mean=0,effect=v.mean(),p_param=stats.ttest_1samp(v,0).pvalue,p_nonparam=stats.wilcoxon(v).pvalue,positive=int((v>0).sum()),note='one normal reference per array; 15/20 positive with per-array p<0.05'))
# GSE29370 main probe
x=pd.read_csv('/app/analysis/gse29370_bub1.csv'); groups=x.group; v=x['209642_at']; a=v[groups=='MPM']; n=v[groups=='normal']
rows.append(dict(dataset='GSE29370',comparison='19 MPM vs 3 normal/reactive mesothelial',n_mpm=len(a),n_normal=len(n),metric='Affymetrix 209642_at log2 intensity',mpm_mean=a.mean(),normal_mean=n.mean(),effect=a.mean()-n.mean(),p_param=stats.ttest_ind(a,n,equal_var=False).pvalue,p_nonparam=stats.mannwhitneyu(a,n).pvalue,positive='',note='BUB1 probe-average across 5 probes was not elevated'))
# GSE195568
x=pd.read_csv('/app/analysis/GSE195568_matrix.txt.gz',sep='\t'); r=x[x['Gene-Name']=='BUB1'].iloc[0]; normal=['Met5A','Met5A_ctrl_1']; mpm=[c for c in x.columns[2:] if '_ctrl_' in c and not c.startswith('Met5A')]; a=r[mpm].astype(float); n=r[normal].astype(float)
rows.append(dict(dataset='GSE195568',comparison='13 MPM control samples vs 2 Met5A controls',n_mpm=len(a),n_normal=len(n),metric='BUB1 raw counts (libraries ~20M)',mpm_mean=a.mean(),normal_mean=n.mean(),effect=np.log2((a.mean()+.5)/(n.mean()+.5)),p_param=stats.ttest_ind(a,n,equal_var=False).pvalue,p_nonparam=stats.mannwhitneyu(a,n).pvalue,positive='',note='normal n=2; descriptive only'))
# GSE2549 main probe
x=pd.read_csv('/app/analysis/gse2549_bub1.csv'); a=x.loc[x.group=='MPM_tumor','209642_at']; n=x.loc[x.group=='normal_pleura','209642_at']
rows.append(dict(dataset='GSE2549',comparison='40 MPM tumors vs 5 normal pleura',n_mpm=len(a),n_normal=len(n),metric='Affymetrix 209642_at log2(intensity+1)',mpm_mean=a.mean(),normal_mean=n.mean(),effect=a.mean()-n.mean(),p_param=stats.ttest_ind(a,n,equal_var=False).pvalue,p_nonparam=stats.mannwhitneyu(a,n).pvalue,positive='',note='other BUB1 probes were lower; five-probe mean was lower in tumors'))
# GSE12345
x=pd.read_csv('/app/analysis/gse12345_bub1.csv'); a=x.loc[x.group=='MPM','209642_at']; n=x.loc[x.group=='normal','209642_at']
rows.append(dict(dataset='GSE12345',comparison='9 MPM tumors vs 4 normal pleura',n_mpm=len(a),n_normal=len(n),metric='Affymetrix 209642_at log2 intensity',mpm_mean=a.mean(),normal_mean=n.mean(),effect=a.mean()-n.mean(),p_param=stats.ttest_ind(a,n,equal_var=False).pvalue,p_nonparam=stats.mannwhitneyu(a,n).pvalue,positive='',note='secondary BUB1 probes were at floor in normals'))
# GSE42977
x=pd.read_csv('/app/analysis/gse42977_bub1.csv'); a=x.loc[x.group=='MPM','ILMN_10590']; n=x.loc[x.group=='normal_pleura','ILMN_10590']
rows.append(dict(dataset='GSE42977',comparison='39 MPM tumors vs 7 normal pleura',n_mpm=len(a),n_normal=len(n),metric='Illumina ILMN_10590 processed signal',mpm_mean=a.mean(),normal_mean=n.mean(),effect=a.mean()-n.mean(),p_param=stats.ttest_ind(a,n,equal_var=False).pvalue,p_nonparam=stats.mannwhitneyu(a,n).pvalue,positive='',note='strong tissue association'))
out=pd.DataFrame(rows); out.to_csv('/app/analysis/disease_expression_summary.csv',index=False); print(out.to_string(index=False))
