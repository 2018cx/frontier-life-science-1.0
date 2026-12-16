import gzip, csv, json, numpy as np
from scipy import stats
path='/app/analysis/raw/gse43523_nonnorm.txt.gz'
probe='ILMN_1673953'
with gzip.open(path,'rt') as f:
    rows=[l.rstrip('\n').split('\t') for l in f if l.startswith(probe+'\t')]
assert len(rows)==1
x=rows[0]
vals=np.array([float(x[i]) for i in range(1,len(x),2)])
det=np.array([float(x[i+1]) for i in range(1,len(x),2)])
ctrl=vals[:5]; ar=vals[5:12]
res={
 'gse':'GSE43523','probe':probe,'gene':'HRH1','n_control':5,'n_AR':7,
 'raw_control':ctrl.tolist(),'raw_AR':ar.tolist(),
 'detection_p_control':det[:5].tolist(),'detection_p_AR':det[5:12].tolist(),
 'median_control':float(np.median(ctrl)),'median_AR':float(np.median(ar)),
 'mean_control':float(np.mean(ctrl)),'mean_AR':float(np.mean(ar)),
 'mean_difference_AR_minus_control':float(np.mean(ar)-np.mean(ctrl)),
 'log2_mean_difference_AR_minus_control_fixed_offset_0.25':float(np.mean(np.log2(ar+0.25))-np.mean(np.log2(ctrl+0.25))),
 'welch_t_p_two_sided':float(stats.ttest_ind(ar,ctrl,equal_var=False).pvalue),
 'mannwhitney_p_two_sided':float(stats.mannwhitneyu(ar,ctrl,alternative='two-sided').pvalue),
 'detected_detection_p_lt_0.05_control':int((det[:5]<0.05).sum()),
 'detected_detection_p_lt_0.05_AR':int((det[5:12]<0.05).sum())}
print(json.dumps(res,indent=2))
json.dump(res,open('/app/analysis/processed/gse43523_hrh1.json','w'),indent=2)
# Also verify against the submitter's normexp/quantile/log2 series matrix.
row_norm=None
with gzip.open('/app/analysis/raw/GSE43523_series_matrix.txt.gz','rt') as f:
    for line in f:
        if line.startswith('"'+probe+'"'):
            row_norm=np.array([float(v.strip('"')) for v in line.rstrip().split('\t')[1:]]);break
assert row_norm is not None
cn=row_norm[:5]; an=row_norm[5:12]
res['processed_log2_control']=cn.tolist();res['processed_log2_AR']=an.tolist()
res['processed_mean_difference_AR_minus_control']=float(an.mean()-cn.mean())
res['processed_welch_t_p_two_sided']=float(stats.ttest_ind(an,cn,equal_var=False).pvalue)
res['processed_mannwhitney_p_two_sided']=float(stats.mannwhitneyu(an,cn,alternative='two-sided').pvalue)
print('\nprocessed',json.dumps({k:res[k] for k in res if k.startswith('processed_')},indent=2))
json.dump(res,open('/app/analysis/processed/gse43523_hrh1.json','w'),indent=2)
