# Allen Aging, Dementia & TBI: build analysis matrices (donor-level covariates, region-matched IHC, cell-type scores)
import pandas as pd, numpy as np, gzip
C=pd.read_pickle('/app/data/raw/allen_counts.pkl'); T=pd.read_pickle('/app/data/raw/allen_tpm.pkl')
man=pd.read_csv('/app/data/raw/allen_fpkm/manifest.csv')
don=pd.read_csv('/app/data/raw/allen_donor_detail.csv'); met=pd.read_csv('/app/data/raw/allen_donor_metrics.csv')
gi=pd.read_csv('/app/data/raw/Homo_sapiens.gene_info.gz',sep='\t',usecols=['GeneID','Symbol','type_of_genomic_entity'] if False else ['GeneID','Symbol','type_of_gene'])
gi=gi[gi.type_of_gene=='protein-coding'].drop_duplicates('GeneID').set_index('GeneID').Symbol
# map genes
genes=C.index.to_series(); sym=genes.map(gi)
keep=sym.notna(); print('protein-coding genes with symbol:',keep.sum())
C=C.loc[keep.values]; T=T.loc[keep.values]; sym=sym[keep.values]
C.index=sym.values; T.index=sym.values
# collapse duplicates: keep higher-mean gene
order=C.mean(1).sort_values(ascending=False).index
C=C.loc[order]; T=T.loc[order]; C=C[~C.index.duplicated()]; T=T[~T.index.duplicated()]
print(C.shape)
lib=C.sum(0); logcpm=np.log2(C.div(lib,axis=1)*1e6+1)
logtpm=np.log2(T+0.1)
# filter expressed: CPM>=1 in >=20% samples
expressed=(C.div(lib,axis=1)*1e6>=1).mean(1)>=0.2
print('expressed genes:',expressed.sum())
logcpm=logcpm.loc[expressed]; logtpm=logtpm.loc[expressed]
logcpm.columns=[int(c) for c in logcpm.columns]
# sample table
s=man.set_index('rnaseq_profile_id')
s.index=[int(i) for i in s.index]
s=s.join(don.set_index('donor_id'),on='donor_id')
m=met.copy(); 
for c in ['ihc_at8','ihc_a_beta','ihc_gfap_ffpe','ihc_iba1_ffpe','ihc_at8_ffpe','ihc_tau2_ffpe']:
    m[c]=pd.to_numeric(m[c],errors='coerce')
# met is donor x structure; match on donor_id + structure_acronym
mm=m.drop_duplicates(['donor_id','structure_acronym']).set_index(['donor_id','structure_acronym'])
for c in ['ihc_at8','ihc_a_beta','ihc_gfap_ffpe','ihc_iba1_ffpe']:
    s[c]=[mm[c].get((d,r),np.nan) for d,r in zip(s.donor_id,s.structure_acronym)]
print(s.shape); print(s[['donor_id','structure_acronym','braak','cerad','act_demented','ihc_at8','ihc_gfap_ffpe','ihc_iba1_ffpe','ihc_a_beta','rna_integrity_number']].describe().T.round(2))
print(pd.crosstab(s.braak,s.act_demented))
# cell type scores from logcpm (z per gene across samples, mean)
z=logcpm.sub(logcpm.mean(1),axis=0).div(logcpm.std(1),axis=0)
sets={'neuron':['RBFOX3','SNAP25','SYT1','NRGN','SLC17A7','GAD1','GAD2','CAMK2A','NEFL','NEFM','SYN1','SYP'],
 'astro':['AQP4','ALDH1L1','GJA1','SLC1A2','SLC1A3','S100B','SLC7A10','MLC1'],
 'reactivity':['GFAP','VIM','CD44','SERPINA3','CHI3L1','LCN2','C3','TNC','S100A8'],
 'microglia':['P2RY12','CX3CR1','AIF1','CSF1R','TMEM119','C1QA','C1QB','TYROBP','FCER1G'],
 'oligo':['MBP','PLP1','MOBP','MOG','MAG','OPALIN','CLDN11'],
 'endo':['CLDN5','FLT1','PECAM1','PDGFRB','SLCO1A2'],
 'opc':['PDGFRA','CSPG4','OLIG1','LHFPL3']}
scores=pd.DataFrame({k:z.loc[[g for g in v if g in z.index]].mean(0) for k,v in sets.items()})
print('missing markers:',{k:[g for g in v if g not in z.index] for k,v in sets.items()})
s=s.join(scores)
logcpm.to_pickle('/app/data/raw/allen_logcpm.pkl'); logtpm.to_pickle('/app/data/raw/allen_logtpm.pkl'); s.to_pickle('/app/data/raw/allen_samples.pkl')
