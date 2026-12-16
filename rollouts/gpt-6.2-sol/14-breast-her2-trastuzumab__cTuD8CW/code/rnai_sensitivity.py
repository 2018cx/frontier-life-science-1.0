from dependency import A, models, genes, load, summary, stats, np
m=models(); a=genes(load('demeter_combined').T); q=m.reset_index().dropna(subset=['CCLEName']).set_index('CCLEName').join(a).dropna(subset=['ERBB2','copyratio'])
for v in [1.75,2,2.5,3,4]: print(v,summary(q.assign(amp=q.copyratio>=v),'ERBB2'))
print('Spearman copy ratio vs RNAi',stats.spearmanr(q.copyratio,q.ERBB2)); u=q.loc[q.amp,'ERBB2'].to_numpy();v=q.loc[~q.amp,'ERBB2'].to_numpy(); rng=np.random.default_rng(2064); boot=np.median(rng.choice(u,(20000,len(u))),axis=1)-np.median(rng.choice(v,(20000,len(v))),axis=1); print('bootstrap median-difference interval',np.quantile(boot,[.025,.975]))
q[['ModelID','CellLineName','PatientID','copyratio','amp','ERBB2','ERBB3','EGFR','GRB7','RPA3']].to_csv(A/'tables/depmap_rnai_breast.csv')
