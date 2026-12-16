import pandas as pd,time
co=pd.read_csv('/app/analysis/outputs/depmap24q4_cutaneous_melanoma_crispr.tsv',sep='\t')
co=co[co.has_DNA_profile & co['BRAF (673)'].notna()]
sm=pd.read_csv('/app/analysis/data/depmap24q4/ScreenSequenceMap.csv')
seq=sm[(sm.Library=='Avana')&(sm.PassesQC==True)&(sm.ExcludeFromCRISPRCombined==False)&sm.ModelID.isin(co.ModelID)].copy()
seqs=seq.SequenceID.tolist()
f='/app/analysis/data/depmap24q4/AvanaRawReadcounts.csv'
t=time.time()
x=pd.read_csv(f,usecols=['Unnamed: 0']+seqs,index_col=0)
x.index.name='sgRNA'
print('shape',x.shape,'seconds',time.time()-t)
missing=[s for s in seqs if s not in x.columns]
print('missing sequences',missing)
x.to_pickle('/app/analysis/outputs/depmap24q4_melanoma_avana_rawcounts.pkl')
seq.to_csv('/app/analysis/outputs/depmap24q4_melanoma_avana_sequences.tsv',sep='\t',index=False)
print('library sizes',x.sum().describe().to_string())
