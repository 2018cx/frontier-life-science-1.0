import pandas as pd,numpy as np
p='/app/analysis/data/mavedb_braf_scores.csv';d=pd.read_csv(p);v=d[d.hgvs_pro.eq('p.Val600Glu')].iloc[0]
syn=d[d.hgvs_pro.str.endswith('=',na=False)].score
nonsense=d[d.hgvs_pro.str.contains('Ter',na=False)].score
miss=d[d.hgvs_pro.str.match(r'^p\.[A-Z][a-z]{2}\d+[A-Z][a-z]{2}$',na=False)].score
print('MaveDB BRAF activity baseline: score set variants',len(d),'V600E score',v.score,'replicates',v.standardized_score_replicate_1,v.standardized_score_replicate_2,v.standardized_score_replicate_3)
print('V600E empirical percentile',100*(d.score<v.score).mean(),'number greater',int((d.score>v.score).sum()))
print('synonymous n/median',len(syn),syn.median(),'nonsense n/median',len(nonsense),nonsense.median(),'missense n/median',len(miss),miss.median())
for label,x in [('synonymous',syn),('missense',miss),('nonsense',nonsense)]:
 mad=np.median(abs(x-x.median()));print('V600E relative to',label,'ratio',v.score/x.median(),'robust z',(v.score-x.median())/(1.4826*mad))
