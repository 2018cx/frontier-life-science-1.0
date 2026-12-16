import gzip, numpy as np, json
from scipy import stats
p='/app/analysis/raw/gse288682_counts.txt.gz'
row=None; colsum=None; header=None
with gzip.open(p,'rt') as f:
    header=next(f).strip().split()
    for line in f:
        s=line.strip().split()
        if colsum is None:
            # First gene row initializes library sizes from all 36 counts
            colsum=np.zeros(len(s)-1,dtype=float)
        if s[0].startswith('"ENSG'):
            colsum += np.array(s[1:],dtype=float)
        if s[0].split('.')[0].strip('"')=='ENSG00000196639':
            row=np.array(s[1:],dtype=float)
assert header and row is not None and colsum is not None
cpm=row/colsum*1e6
lcpm=np.log2(cpm+1)
labels=[]
for geno,n in [('control',18),('AR',18)]:
    for rep in range(1,7):
        for trt in ['fresh','culture','Der_p1']:
            labels.append((geno,rep,trt))
assert len(labels)==36
def idx(geno,trt): return [i for i,(g,r,t) in enumerate(labels) if g==geno and t==trt]
out={'gse':'GSE288682','gene':'HRH1','ensembl':'ENSG00000196639',
     'raw_counts':row.astype(int).tolist(),'library_sizes':colsum.astype(int).tolist(),
     'CPM':cpm.tolist(),'log2CPM_plus1':lcpm.tolist(),'groups':{}}
for geno in ['control','AR']:
    out['groups'][geno]={}
    for trt in ['fresh','culture','Der_p1']:
        ii=idx(geno,trt)
        out['groups'][geno][trt]={
          'raw_counts':row[ii].astype(int).tolist(),
          'CPM':cpm[ii].tolist(),
          'median_CPM':float(np.median(cpm[ii])),'mean_CPM':float(np.mean(cpm[ii])),
          'median_log2CPM_plus1':float(np.median(lcpm[ii]))}
        for other in ['control','AR']:
            if other!=geno:
                jj=idx(other,trt)
                out['groups'][geno][trt]['AR_vs_control_MWU_p']=float(stats.mannwhitneyu(lcpm[ii],lcpm[jj]).pvalue) if geno=='AR' else None
                out['groups'][geno][trt]['AR_vs_control_Welch_p']=float(stats.ttest_ind(lcpm[ii],lcpm[jj],equal_var=False).pvalue) if geno=='AR' else None
# Within-genotype paired Der p1 minus culture by replicate
for geno in ['control','AR']:
    der_idx=[i for i,(g,r,t) in enumerate(labels) if g==geno and t=='Der_p1']
    cul_idx=[i for i,(g,r,t) in enumerate(labels) if g==geno and t=='culture']
    out[f'{geno}_Der_vs_culture_log2CPM_diff']=(lcpm[der_idx]-lcpm[cul_idx]).tolist()
    out[f'{geno}_Der_vs_culture_paired_Wilcoxon_p']=float(stats.wilcoxon(lcpm[der_idx],lcpm[cul_idx]).pvalue)
print(json.dumps(out,indent=2))
json.dump(out,open('/app/analysis/processed/gse288682_hrh1.json','w'),indent=2)
