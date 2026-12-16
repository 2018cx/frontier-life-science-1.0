import pandas as pd, numpy as np, re, json
# Only drug-free conditions are used for the P1104A disease-target analysis.
sets=['base1','base100','base100_rep','abundance']
def kind(x):
 if not isinstance(x,str): return 'other'
 m=re.match(r'p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2}|Ter)$',x)
 if not m:return 'other'
 aa3={'Ala':'A','Arg':'R','Asn':'N','Asp':'D','Cys':'C','Gln':'Q','Glu':'E','Gly':'G','His':'H','Ile':'I','Leu':'L','Lys':'K','Met':'M','Phe':'F','Pro':'P','Ser':'S','Thr':'T','Trp':'W','Tyr':'Y','Val':'V'}
 ref=m.group(1); alt=m.group(3)
 if alt=='Ter': return 'nonsense'
 if aa3.get(ref)==alt:return 'synonymous'
 return 'missense'
out={}
for s in sets:
 d=pd.read_csv('data/mave_'+s+'.csv'); d['kind']=d.hgvs_pro.map(kind)
 d=d[np.isfinite(d.score)]
 syn=d[d.kind=='synonymous'].score; non=d[d.kind=='nonsense'].score
 v=d[d.hgvs_pro=='p.Pro1104Ala']
 med=syn.median(); mad=(syn-med).abs().median()
 same=d[d.hgvs_pro.str.match(r'^p\.Pro1104(?!Ala)[A-Z][a-z]{2}$') & (d.kind=='missense')].score
 rec={'n':int(len(d)),'syn_n':int(len(syn)),'pro1104_missense_controls_n':int(len(same)),'pro1104_other_median':float(same.median()),'pro1104_other_iqr':[float(same.quantile(.25)),float(same.quantile(.75))],'syn_median':float(med),'syn_iqr':[float(syn.quantile(.25)),float(syn.quantile(.75))],
      'nonsense_median':float(non.median()),'nonsense_iqr':[float(non.quantile(.25)),float(non.quantile(.75))],
      'p1104a':[]}
 for _,r in v.iterrows():
  rec['p1104a'].append({'score':float(r.score),'se':float(r.se),'ci95':[float(r.score-1.96*r.se),float(r.score+1.96*r.se)],
      'robust_z_vs_syn':float((r.score-med)/(1.4826*mad)),'percentile_syn':float((syn<=r.score).mean()),
      'percentile_all':float((d.score<=r.score).mean()),'rank_least_damaging_among_pro1104_missense':int(1+(same>r.score).sum())})
 out[s]=rec
print(json.dumps(out,indent=2));json.dump(out,open('results/mave_p1104a.json','w'),indent=2)
