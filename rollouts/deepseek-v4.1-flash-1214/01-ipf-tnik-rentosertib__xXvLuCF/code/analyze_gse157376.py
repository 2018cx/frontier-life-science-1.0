#!/usr/bin/env python3
import gzip,glob,os,json,math
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import spearmanr, mannwhitneyu, chi2_contingency, binomtest
import statsmodels.api as sm
base=Path('/app/analysis/gse157376_raw')
genes=['TNIK','CTHRC1','POSTN','COMP','ASPN','COL1A1','COL3A1','FN1','FAP','ACTA2','MMP11','COL10A1','TNC','VCAN','SPP1','PDGFRA','DCN','LUM','GSN','COL1A2']
core=['CTHRC1','POSTN','COMP','ASPN','COL1A1','COL3A1','FN1']
sens=['MMP11','COL10A1','TNC','VCAN','SPP1','FAP','ACTA2']
donor_rows=[]; cell_rows=[]
for fn in sorted(glob.glob(str(base/'*.csv.gz'))):
 name=os.path.basename(fn); grp='IPF' if '_IPF' in name else 'Healthy'; donor=name.split('_')[1]
 with gzip.open(fn,'rt') as f:
  hdr=f.readline().rstrip('\n').split(','); barcodes=hdr[2:]; n=len(barcodes)
  total=np.zeros(n); detected=np.zeros(n,np.uint16); vals={g:np.zeros(n) for g in genes}
  for line in f:
   p1=line.find(',');p2=line.find(',',p1+1); symbol=line[p1+1:p2]
   x=np.fromstring(line[p2+1:],sep=',')
   total+=x; detected+=(x>0)
   if symbol in vals:vals[symbol]=x
 # Normalize each cell by total observed abundance, then log1p. The same
 # scale-free transform is valid for deposited raw and normalized files.
 scale=10000/np.maximum(total,1e-12)
 def lnorm(g): return np.log1p(vals[g]*scale)
 tn=lnorm('TNIK'); pos=vals['TNIK']>0
 score=np.mean([lnorm(g) for g in core],axis=0)
 score2=np.mean([lnorm(g) for g in sens],axis=0)
 # Also normalize DNA/RNA score by a non-fibrotic mesenchymal identity score.
 lineage=np.mean([lnorm(g) for g in ['PDGFRA','DCN','LUM','GSN']],axis=0)
 # Basic per-cell QC: retain cells with at least 500 detected genes.
 qc=detected>=500
 # point-biserial relation of TNIK detection with activation and linear
 # correlation of TNIK abundance with activation among all QC cells.
 donor_rows.append({'donor':donor,'group':grp,'file':name,'cells':int(qc.sum()),'tnik_pos_rate':float(pos[qc].mean()),'tnik_mean_log':float(tn[qc].mean()),'tnik_positive_mean_log':float(tn[qc&pos].mean()) if (qc&pos).any() else np.nan,'activation_mean':float(score[qc].mean()),'activation_sensitivity_mean':float(score2[qc].mean()),'median_detected':float(np.median(detected[qc])),'median_total':float(np.median(total[qc]))})
 for i in np.where(qc)[0]:
  cell_rows.append((donor,grp,int(pos[i]),float(tn[i]),float(score[i]),float(score2[i]),float(lineage[i]),float(detected[i]),float(total[i]),int('Expr_raw' in name)))
 print(name,'cells',qc.sum(),'TNIK positive',pos[qc].sum(),'median detected',np.median(detected[qc]),'median total',np.median(total[qc]))
don=pd.DataFrame(donor_rows); cells=pd.DataFrame(cell_rows,columns=['donor','group','tnik_pos','tnik_log','activation','activation_sens','lineage','detected','total','is_raw_file'])
# Donor-level summaries avoid pretending cells from a person are independent.
for metric in ['tnik_pos_rate','tnik_mean_log','tnik_positive_mean_log','activation_mean','activation_sensitivity_mean']:
 a=don.loc[don.group=='IPF',metric].dropna();b=don.loc[don.group=='Healthy',metric].dropna()
 # exact permutation on mean difference, all assignments of 5 IPF labels among 10 donors
 vals=np.r_[a.values,b.values]; obs=a.mean()-b.mean(); cnt=0;tot=0
 import itertools
 for ix in itertools.combinations(range(len(vals)),5):
  tot+=1; mask=np.zeros(len(vals),bool);mask[list(ix)]=1
  cnt+=abs(vals[mask].mean()-vals[~mask].mean())>=abs(obs)-1e-12
 perm=cnt/tot
 u=mannwhitneyu(a,b,method='exact')
 print('DONOR',metric,json.dumps({'IPF_mean':a.mean(),'healthy_mean':b.mean(),'difference':obs,'exact_permutation_two_sided_p':perm,'Mann_Whitney_exact_p':u.pvalue},default=float))
# Pooled within-donor associations: regress activation score on TNIK and donor identity.
# Donor-level correlations are the unit-of-replication sensitivity analysis;
# a binomial sign test avoids treating thousands of cells per person as
# independent replicates.
for outcome in ['activation','activation_sens']:
 rr=[]
 for donor,g in cells.groupby('donor'):
  z=spearmanr(g.tnik_log,g[outcome]);rr.append((donor,z.statistic))
 pos=sum(x>0 for _,x in rr);sp=binomtest(pos,len(rr),.5).pvalue
 print('DONOR_SPEARMAN',outcome,json.dumps({'n_donors':len(rr),'positive_donors':pos,'median_rho':float(np.median([x for _,x in rr])),'individual':rr,'two_sided_sign_test_p':sp},default=float))
 # Partial Spearman analysis: rank residual TNIK and activation after each is
 # linearly regressed on the two cell-quality covariates within donor.
 prr=[]
 for donor,g in cells.groupby('donor'):
  Q=np.column_stack([np.ones(len(g)),np.log1p(g.detected),np.log1p(g.total)])
  rt=g.tnik_log.values-Q@np.linalg.lstsq(Q,g.tnik_log.values,rcond=None)[0]
  ry=g[outcome].values-Q@np.linalg.lstsq(Q,g[outcome].values,rcond=None)[0]
  prr.append((donor,spearmanr(rt,ry).statistic))
 ppos=sum(x>0 for _,x in prr)
 print('DONOR_PARTIAL_SPEARMAN_QC',outcome,json.dumps({'positive_donors':ppos,'median_rho':float(np.median([x for _,x in prr])),'individual':prr,'two_sided_sign_test_p':binomtest(ppos,len(prr),.5).pvalue},default=float))
X=pd.get_dummies(cells.donor,drop_first=True,dtype=float)
X['TNIK_log']=cells.tnik_log
for outcome in ['activation','activation_sens']:
 fit=sm.OLS(cells[outcome].values,sm.add_constant(X)).fit(cov_type='HC3')
 ci=fit.conf_int().loc['TNIK_log']
 print('WITHIN_DONOR CELL OLS',outcome,json.dumps({'n_cells':len(cells),'beta_per_log_TNIK_unit':fit.params['TNIK_log'],'CI95':list(ci),'p':fit.pvalues['TNIK_log']},default=float))
 # sensitivity adjusts for detected genes and per-cell total abundance via splines not available; linear log terms
 Xa=X.copy();Xa['log_detected']=np.log1p(cells.detected);Xa['log_total']=np.log1p(cells.total)
 fit2=sm.OLS(cells[outcome].values,sm.add_constant(Xa)).fit(cov_type='HC3');ci2=fit2.conf_int().loc['TNIK_log']
 print('WITHIN_DONOR CELL OLS QC-ADJUSTED',outcome,json.dumps({'beta':fit2.params['TNIK_log'],'CI95':list(ci2),'p':fit2.pvalues['TNIK_log']},default=float))
# Detection logistic model with donor fixed effects.
X2=pd.get_dummies(cells.donor,drop_first=True,dtype=float);X2['activation']=cells.activation;X2['log_detected']=np.log1p(cells.detected);X2['log_total']=np.log1p(cells.total)
lf=sm.Logit(cells.tnik_pos,sm.add_constant(X2)).fit(disp=False,maxiter=100)
ci=lf.conf_int().loc['activation']
print('TNIK DETECTION LOGIT activation coefficient',json.dumps({'log_odds_per_score':lf.params['activation'],'odds_ratio':np.exp(lf.params['activation']),'CI95_or':list(np.exp(ci)),'p':lf.pvalues['activation']},default=float))
# Strict sensitivity: only the two files explicitly labelled Expr_raw in GEO.
raw=cells[cells.is_raw_file==1].copy()
for outcome in ['activation','activation_sens']:
 Xr=pd.get_dummies(raw.donor,drop_first=True,dtype=float);Xr['TNIK_log']=raw.tnik_log;Xr['log_detected']=np.log1p(raw.detected);Xr['log_total']=np.log1p(raw.total)
 fr=sm.OLS(raw[outcome].values,sm.add_constant(Xr)).fit(cov_type='HC3');cr=fr.conf_int().loc['TNIK_log']
 print('RAW_FILES_ONLY',outcome,json.dumps({'n_cells':len(raw),'TNIK_positive':int(raw.tnik_pos.sum()),'beta':fr.params['TNIK_log'],'CI95':list(cr),'p':fr.pvalues['TNIK_log']},default=float))
don.to_csv('/app/analysis/gse157376_donor_analysis.csv',index=False)
