import gzip,re,csv,numpy as np,pandas as pd
from scipy.stats import ttest_rel,ttest_ind,wilcoxon,spearmanr
RAW='/app/analysis/raw_api/'
# mapping GPL570 probes for BUB1
probes570=[]
with open(RAW+'GPL570_annot.csv',errors='ignore') as f:
    for line in f:
        if line.startswith(('!','^')): continue
        p=line.rstrip('\n').split('\t')
        if len(p)>10 and p[10]=='BUB1': probes570.append(p[0])
print('GPL570 BUB1 probes',probes570)
# map GPL1708 probe
probes1708=[]
with gzip.open(RAW+'GPL1708.annot.gz','rt',errors='ignore') as f:
    for line in f:
        if line.startswith(('!','^','#')): continue
        p=line.rstrip('\n').split('\t')
        if len(p)>9 and p[2]=='BUB1': probes1708.append(p[0])
print('GPL1708 BUB1 probes',probes1708)

def read_matrix(fn):
    meta={}; rows=[]; header=None; in_data=False
    with gzip.open(RAW+fn,'rt',errors='replace') as f:
        for line in f:
            if line.startswith('!series_matrix_table_begin'):
                in_data=True; header=[x.strip('"') for x in f.readline().rstrip('\n').split('\t')]; continue
            if in_data:
                if line.startswith('!series_matrix_table_end'): break
                rows.append([x.strip('\"') for x in line.rstrip('\n').split('\t')])
            elif line.startswith('!Sample_'):
                k=line.split('\t')[0]; vals=[x.strip('"') for x in line.rstrip('\n').split('\t')[1:]]
                meta.setdefault(k,[]).append(vals)
    df=pd.DataFrame(rows,columns=header); df=df.set_index(df.columns[0])
    for c in df.columns: df[c]=pd.to_numeric(df[c],errors='coerce')
    return meta,df

# GSE51024 paired MPM vs normal lung
m,d=read_matrix('GSE51024_matrix.txt.gz')
print('GSE51024',d.shape)
data=[]
for p in probes570:
    if p in d.index: data.append(d.loc[p])
# average probes
x=pd.concat(data,axis=1).mean(axis=1) if data else None
meta_chars=[' | '.join(z) for z in zip(*m['!Sample_characteristics_ch1'])]
isnorm=np.array(['Normal Paired' in z for z in meta_chars]); istumor=np.array(['Malignant Pleural' in z for z in meta_chars])
# pair by adjacent arrays as series order (alternating normal/tumor)
idxN=np.where(isnorm)[0]; idxT=np.where(istumor)[0]
print('counts norm/tumor',len(idxN),len(idxT))
# titles
titles=m['!Sample_title'][0]
# pair by index number from titles
pairs=[]; nd={}; td={}
for i,t in enumerate(titles):
    mm=re.search(r'(Normal|Malignant).*?(\d+)$',t)
    if mm:
        (nd if mm.group(1)=='Normal' else td)[int(mm.group(2))]=i
keys=sorted(set(nd)&set(td))
a=np.array([x.iloc[nd[k]] for k in keys]); b=np.array([x.iloc[td[k]] for k in keys])
print('paired n',len(keys),'normal mean',a.mean(),'tumor mean',b.mean(),'diff tumor-normal', (b-a).mean(),'paired t',ttest_rel(b,a),'wilcox',wilcoxon(b-a))
# all unpaired
print('unpaired t',ttest_ind(d.loc[probes570].loc[:,isnorm].mean().values if False else x[isnorm],x[istumor],equal_var=False))
# title-specific paired names might be Normal Paired Lung Parenchyma Tissue 1 and MPM 1 not same index yes
# GSE2549 tumor vs normal pleura
m,d=read_matrix('GSE2549_matrix.txt.gz'); print('GSE2549',d.shape)
titles=m['!Sample_title'][0]
x=pd.concat([d.loc[p] for p in probes570 if p in d.index],axis=1).mean(axis=1)
groups={'tumor':[i for i,t in enumerate(titles) if t.startswith('MPM tumor')],
        'pleura':[i for i,t in enumerate(titles) if t.startswith('Normal Pleura')],
        'lung':[i for i,t in enumerate(titles) if t.startswith('Normal Lung')],
        'cell_tumor':[i for i,t in enumerate(titles) if t.startswith('MPM cell line')],
        'met5a':[i for i,t in enumerate(titles) if 'Met-5A' in t]}
for k,v in groups.items(): print('GSE2549',k,len(v),'mean',x.iloc[v].mean(),'median',x.iloc[v].median())
print('tumor vs pleura MW',ttest_ind(x.iloc[groups['tumor']],x.iloc[groups['pleura']],equal_var=False))
# GSE34499 MPM lines vs normals, expression log ratios
m,d=read_matrix('GSE34499_matrix.txt.gz'); print('GSE34499',d.shape)
titles=m['!Sample_title'][0]; print(list(enumerate(titles)))
