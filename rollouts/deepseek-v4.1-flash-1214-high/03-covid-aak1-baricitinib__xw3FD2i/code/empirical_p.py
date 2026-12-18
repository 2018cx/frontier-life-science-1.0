import pandas as pd,numpy as np,tarfile,io,gzip

def emp(l, gene='AAK1'):
    l=l.dropna(); v=l[gene]
    p=(np.abs(l)>=abs(v)).mean()
    # two-sided rank p
    return float(v),float(p),int((l>v).sum()+1),len(l)

def bh_one(gene,p,allp):
    # BH q for gene given empirical p vector approx sorted rank
    return min(1.0,p*len(allp)/max(1,(allp<=p).sum()))

print('GSE158298 Daniloski')
t=tarfile.open('/app/analysis/raw/GSE158298_RAW.tar'); fr={}
for m in t.getmembers():
 b=t.extractfile(m).read(); fr[m.name]=pd.read_csv(io.BytesIO(b),sep='\t',compression='gzip',header=None)
n0=list(fr)[0]; df=fr[n0].rename(columns={0:'sgRNA',1:'plasmid'})
for n in list(fr)[1:]: df=df.merge(fr[n].rename(columns={0:'sgRNA',1:n.split('_',1)[1].replace('.txt.gz','')}),on='sgRNA',how='outer')
df['Gene']=df.sgRNA.str.extract(r'_([^_]+)$')[0]
pre='PreInfection.counts'
for c in [x for x in df.columns if x.startswith('SARS2')]:
 num=df[[pre,c]].fillna(0); cpm=num.div(num.sum())*1e6; x=cpm.assign(Gene=df.Gene).groupby('Gene').median(); x['n']=df.groupby('Gene').size()
 x=x[x.n>=3]; l=np.log2((x[c]+.5)/(x[pre]+.5)); v,p,r,n=emp(l)
 allp=np.array([(np.abs(l)>=abs(z)).mean() for z in l.values]); q=bh_one('AAK1',p,allp)
 print(c,'log2FC',round(v,4),'emp_p',p,'BHq',q,'higher_rank',r,'of',n)

print('\nGSE197962')
df=pd.read_csv('/app/analysis/raw/GSE197962_sgRNA_counts.txt.gz',sep='\t')
cpm=df.iloc[:,2:].div(df.iloc[:,2:].sum())*1e6; cpm['Gene']=df.Gene; g=cpm.groupby('Gene').median(); g['n']=df.groupby('Gene').size(); g=g[g.n>=3]
for cols in [['WT'],['Alpha_1','Alpha_2'],['Beta_1','Beta_2']]:
 l=np.log2((g[cols].mean(1)+.5)/(g[['Input_1','Input_2']].mean(1)+.5)); v,p,r,n=emp(l); allp=np.array([(np.abs(l)>=abs(z)).mean() for z in l.values]); q=bh_one('AAK1',p,allp)
 print(cols[0],round(v,4),p,q,'higher_rank',r,'of',n)

print('\nGSE335103')
for fn,pairs,label in [('GSE335103_H23_Raw_read_counts_matrix.txt.gz', [('Sample 7','Sample 10'),('Sample 8','Sample 11'),('Sample 9','Sample 12')],'H23'),('GSE335103_HEK293T_Raw_read_counts_matrix.txt.gz',[('Sample 2','Sample 3')],'HEK')]:
 d=pd.read_csv('/app/analysis/raw/'+fn,sep='\t',compression='gzip'); cols=[c for c in d.columns if c.startswith('Sample')]; cpm=d[cols].div(d[cols].sum())*1e6; x=cpm.assign(Gene=d.Gene).groupby('Gene').mean(); x['n']=d.groupby('Gene').size(); x=x[x.n>=3]
 ll=[]
 for a,b in pairs: ll.append(np.log2((x[a]+.5)/(x[b]+.5)))
 l=pd.concat(ll,axis=1).mean(axis=1); v,p,r,n=emp(l); allp=np.array([(np.abs(l)>=abs(z)).mean() for z in l.values]); q=bh_one('AAK1',p,allp)
 print(label,round(v,4),p,q,'higher_rank',r,'of',n)

print('\nGSE162038')
d=pd.read_csv('/app/analysis/raw/GSE162038_all.count.txt.gz',sep='\t'); sel=[c for c in d.columns if 'SARS-CoV2' in c]; ctrl=[c for c in d.columns if ('Day0' in c or 'Mock' in c)]
cpm=d[['Gene']+ctrl+sel].set_index('Gene'); counts=cpm.copy(); cpm=counts.div(counts.sum())*1e6; x=cpm.groupby('Gene').median(); x['n']=counts.groupby('Gene').size(); x=x[x.n>=3]
l=np.log2((x[sel].mean(1)+.5)/(x[ctrl].mean(1)+.5)); v,p,r,n=emp(l); allp=np.array([(np.abs(l)>=abs(z)).mean() for z in l.values]); q=bh_one('AAK1',p,allp)
print(round(v,4),p,q,'higher_rank',r,'of',n)
