import gzip,csv,json
import pandas as pd,numpy as np
from scipy import stats
from statsmodels.stats.multitest import multipletests
# metadata parser
def meta_from_matrix(path):
 lines=gzip.open(path,'rt').read().splitlines();lines=[l for l in lines if l.startswith('!')]
 def vals(pre):
  for l in lines:
   if l.startswith(pre):return next(csv.reader([l],delimiter='\t'))[1:]
 g=vals('!Sample_geo_accession');t=vals('!Sample_title')
 return pd.DataFrame({'GSM':g,'title':t}).set_index('GSM')
def load_matrix(path):
 return pd.read_csv(path,sep='\t',comment='!',skip_blank_lines=True,index_col=0).apply(pd.to_numeric,errors='coerce')
def welch_effect(mat,a,b):
 x=mat[a].to_numpy();y=mat[b].to_numpy();d=y.mean(1)-x.mean(1)
 se=np.sqrt(x.var(1,ddof=1)/len(a)+y.var(1,ddof=1)/len(b));t=d/se;df=se**4/((x.var(1,ddof=1)/len(a))**2/(len(a)-1)+(y.var(1,ddof=1)/len(b))**2/(len(b)-1));p=2*stats.t.sf(abs(t),df)
 return d,t,p
# A549 crizotinib and TGFb internal control
a=load_matrix('/app/analysis/GSE189047_matrix.gz');am=meta_from_matrix('/app/analysis/GSE189047_matrix.gz')
veh=am.index[am.title.str.contains('Vehicle')];cri=am.index[am.title.str.contains('_Crizotinib_') & ~am.title.str.contains('TGFb')];tgf=am.index[am.title.str.endswith('TGFb_Repeat1')|am.title.str.contains('_TGFb_Repeat')]
ce,cet,cep=welch_effect(a,veh,cri);te,tet,tep=welch_effect(a,veh,tgf)
A=pd.DataFrame({'entrez':a.index.str.replace('_at$','',regex=True),'criz_effect':ce,'criz_t':cet,'criz_p':cep,'tgf_effect':te,'tgf_t':tet,'tgf_p':tep}).set_index('entrez');A['criz_q']=multipletests(A.criz_p,method='fdr_bh')[1];A['tgf_q']=multipletests(A.tgf_p,method='fdr_bh')[1]
# GLS siRNA in PAEC: six pairs
s=load_matrix('/app/analysis/GSE75793_matrix.gz');s.index=s.index.astype(str);sm=meta_from_matrix('/app/analysis/GSE75793_matrix.gz')
# title patterns: replicate and matrix
pairs=[]
for i in range(1,4):
 for condition in ['soft','stiff']:
  nc=[g for g,t in sm.title.items() if ('siNC' in t and f'replicate {i}' in t and condition in t)]
  kd=[g for g,t in sm.title.items() if ('siGLS' in t and f'replicate {i}' in t and condition in t)]
  pairs.append((nc[0],kd[0]))
D=pd.DataFrame({j:s[kd]-s[nc] for j,(nc,kd) in enumerate(pairs)})
kd_eff=D.mean(1).to_numpy();kd_t=kd_eff/(D.std(1,ddof=1).to_numpy()/np.sqrt(D.shape[1]));kd_p=2*stats.t.sf(abs(kd_t),D.shape[1]-1)
# map probe to entrez, choose highest mean-expression probe per gene
mapping=pd.read_csv('/app/analysis/GPL16686_mapped.tsv',sep='\t',dtype=str).drop_duplicates('ID').set_index('ID');M=pd.DataFrame({'entrez':mapping.reindex(s.index).entrez,'mean':s.mean(1),'kd_effect':kd_eff,'kd_t':kd_t,'kd_p':kd_p,'probe':s.index})
M=M.dropna(subset=['entrez']).sort_values('mean',ascending=False).drop_duplicates('entrez').set_index('entrez');M['kd_q']=multipletests(M.kd_p,method='fdr_bh')[1]
J=A.join(M[['kd_effect','kd_t','kd_p','kd_q','probe']],how='inner')
def corr(col,other):
 z=J[[col,other]].dropna();r=stats.spearmanr(z[col],z[other]);rp=stats.pearsonr(z[col],z[other]);return {'n':len(z),'spearman_rho':r.statistic,'spearman_p':r.pvalue,'pearson_r':rp.statistic,'pearson_p':rp.pvalue}
out={'A549_groups':{'vehicle':list(veh),'crizotinib':list(cri),'tgf':list(tgf)},'PAEC_pairs':pairs,'mapped_entrez_intersection':len(J),'GLS_direct':{'A549_criz_effect':float(A.loc['2744','criz_effect']),'A549_criz_p':float(A.loc['2744','criz_p']),'PAEC_siGLS_effect':float(M.loc['2744','kd_effect']),'PAEC_siGLS_p':float(M.loc['2744','kd_p'])}}
out['correlations']={'criz_effect_vs_GLS_knockdown':corr('criz_effect','kd_effect'),'TGFb_effect_vs_GLS_knockdown':corr('tgf_effect','kd_effect'),'criz_effect_vs_TGFb_effect':corr('criz_effect','tgf_effect')}
# sign concordance
z=J[['criz_effect','kd_effect']].dropna();out['sign_concordance']={'same_sign':int(((z.criz_effect*z.kd_effect)>0).sum()),'total':len(z),'fraction':float(((z.criz_effect*z.kd_effect)>0).mean())}
# strong-set overlap
cf=A.criz_q<.05;sf=M.kd_q<.05;genes=A.index.intersection(M.index);cset=set(genes[cf.reindex(genes,fill_value=False)]);sset=set(genes[sf.reindex(genes,fill_value=False)])
out['fdr_sets']={'A549_criz_q05':len(cset),'PAEC_GLSkd_q05':len(sset),'overlap':len(cset&sset),'intersection_universe':len(genes)}
# write full joined values
J.to_csv('/app/analysis/perturbation_signatures.tsv',sep='\t')
json.dump(out,open('/app/analysis/perturbation_results.json','w'),indent=2)
print(json.dumps(out,indent=2))
print('\nTop |criz effect|:')
print(J.reindex(J.criz_effect.abs().sort_values(ascending=False).index).head(10)[['criz_effect','criz_q','kd_effect','kd_q']].to_string())
print('\nTop |GLS si effect|:')
print(J.reindex(J.kd_effect.abs().sort_values(ascending=False).index).head(10)[['criz_effect','criz_q','kd_effect','kd_q']].to_string())
