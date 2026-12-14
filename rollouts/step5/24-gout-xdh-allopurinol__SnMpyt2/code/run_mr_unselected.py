import pandas as pd,numpy as np,json,bisect,math
from scipy.stats import norm,chi2
import statsmodels.api as sm

exp=pd.read_csv('/app/analysis/urate_p_lt_1e-5.tsv',sep='\t')
out=pd.read_csv('/app/analysis/gout_matched_instruments.tsv',sep='\t')
for d in [exp,out]:
 d['p']=pd.to_numeric(d['p_value'],errors='coerce')
 d['beta']=pd.to_numeric(d['beta'],errors='coerce')
 d['se']=pd.to_numeric(d['standard_error'],errors='coerce')
 d['eaf']=pd.to_numeric(d['effect_allele_frequency'],errors='coerce')

def key(df):
 return df['chromosome'].astype(str)+'_'+df['base_pair_location'].astype(str)+'_'+df['effect_allele'].astype(str)+'_'+df['other_allele'].astype(str)
def swapkey(df):
 return df['chromosome'].astype(str)+'_'+df['base_pair_location'].astype(str)+'_'+df['other_allele'].astype(str)+'_'+df['effect_allele'].astype(str)
exp['key']=key(exp); exp['swapkey']=swapkey(exp)
out['key']=key(out); out['swapkey']=swapkey(out)
# Exact allele-key lookup, retaining the first row for duplicate keys.
out_by_key={}
for i,r in out.iterrows():
 out_by_key.setdefault(r['key'],(i,False))
 out_by_key.setdefault(r['swapkey'],(i,True))

def clump(df,pthr,distance):
 cand=df[df.p<pthr].sort_values('p')
 kept=[]; positions={}
 for idx,r in cand.iterrows():
  c=int(r.chromosome); pos=int(r.base_pair_location)
  arr=positions.setdefault(c,[])
  j=bisect.bisect_left(arr,pos)
  if (j==0 or pos-arr[j-1]>=distance) and (j==len(arr) or arr[j]-pos>=distance):
   arr.insert(j,pos); kept.append(idx)
 return df.loc[kept].copy()

def harmonize(inst):
 rows=[]; unmatched=0; duplicate_keys=0
 for _,r in inst.iterrows():
  hit=out_by_key.get(r['key'])
  swapped=False
  if hit is None:
   hit=out_by_key.get(r['swapkey']); swapped=True
  if hit is None:
   unmatched+=1; continue
  oi,is_swapped=hit; o=out.loc[oi]
  # If the ordered key hit, alleles are already aligned. Otherwise flip the outcome effect.
  flip=bool(is_swapped)
  if r.chromosome!=o.chromosome or r.base_pair_location!=o.base_pair_location: raise RuntimeError('position mismatch')
  if not flip and (r.effect_allele!=o.effect_allele or r.other_allele!=o.other_allele): raise RuntimeError('allele mismatch')
  if flip and (r.effect_allele!=o.other_allele or r.other_allele!=o.effect_allele): raise RuntimeError('swap mismatch')
  rows.append({'variant_id':r['variant_id'],'rs_id':o.get('rs_id'),'chromosome':int(r.chromosome),'base_pair_location':int(r.base_pair_location),'effect_allele':r.effect_allele,'other_allele':r.other_allele,'urate_beta':r.beta,'urate_se':r.se,'urate_p':r.p,'urate_eaf':r.eaf,'gout_beta':o.beta*(-1 if flip else 1),'gout_se':o.se,'gout_p':o.p,'gout_eaf':o.eaf,'gout_n':o.get('n'),'outcome_allele_flipped':flip})
 return pd.DataFrame(rows),unmatched

def ivw(df):
 x=df.urate_beta.to_numpy(); y=df.gout_beta.to_numpy(); se=df.gout_se.to_numpy(); w=1/se**2; ratios=y/x
 beta=float(np.sum(w*ratios)/np.sum(w)); Q=float(np.sum(w*(ratios-beta)**2)); dfree=len(df)-1
 phi=max(1.0,Q/dfree) if dfree>0 else 1.0
 se_beta=math.sqrt(phi/np.sum(w)); z=beta/se_beta; p=float(2*norm.sf(abs(z)))
 return {'n_instruments':len(df),'beta_per_urate_unit':beta,'se_random_effects':se_beta,'ci95_low':beta-1.96*se_beta,'ci95_high':beta+1.96*se_beta,'p_value':p,'cochran_Q':Q,'Q_df':dfree,'Q_p_value':float(chi2.sf(Q,dfree)) if dfree>0 else None,'I2':max(0.0,(Q-dfree)/Q) if Q>0 else 0.0,'mean_F':float(np.mean((x/se if False else df.urate_beta.to_numpy()/df.urate_se.to_numpy())**2)),'min_F':float(np.min((df.urate_beta.to_numpy()/df.urate_se.to_numpy())**2)),'n_F_lt_10':int(np.sum((df.urate_beta.to_numpy()/df.urate_se.to_numpy())**2<10)),'n_outcome_flipped':int(df.outcome_allele_flipped.sum())}

def weighted_median(df,boot=2000,seed=20261211):
 x=df.urate_beta.to_numpy(); y=df.gout_beta.to_numpy(); se=df.gout_se.to_numpy(); w=1/se**2; ratios=y/x
 def wm(vals,weights):
  order=np.argsort(vals); v=vals[order]; ww=weights[order]; c=np.cumsum(ww); return float(v[np.searchsorted(c,c[-1]/2)])
 est=wm(ratios,w); rng=np.random.default_rng(seed); vals=[]
 for _ in range(boot):
  idx=rng.integers(0,len(df),len(df)); vals.append(wm(ratios[idx],w[idx]))
 return {'estimate':est,'bootstrap_se':float(np.std(vals,ddof=1)),'bootstrap_ci95_low':float(np.quantile(vals,.025)),'bootstrap_ci95_high':float(np.quantile(vals,.975)),'bootstrap_p_approx':float(min(1.0,2*min(np.mean(np.array(vals)<=0),np.mean(np.array(vals)>=0))))}

def egger(df):
 X=sm.add_constant(df.urate_beta.to_numpy()); fit=sm.WLS(df.gout_beta.to_numpy(),X,weights=1/df.gout_se.to_numpy()**2).fit()
 return {'slope':float(fit.params[1]),'slope_se':float(fit.bse[1]),'slope_p':float(fit.pvalues[1]),'slope_ci95_low':float(fit.conf_int()[1,0]),'slope_ci95_high':float(fit.conf_int()[1,1]),'intercept':float(fit.params[0]),'intercept_se':float(fit.bse[0]),'intercept_p':float(fit.pvalues[0])}

def leave_one_out(df):
 vals=[]
 for i in range(len(df)):
  d=df.drop(df.index[i]); vals.append(ivw(d)['beta_per_urate_unit'])
 return {'min_beta':float(min(vals)),'max_beta':float(max(vals)),'n':len(vals)}

results={'data':{'exposure':'GCST90319906','exposure_n':677373,'exposure_ancestry':'European','exposure_genome_build':'GRCh37','outcome':'GCST90428600','outcome_n':642075,'outcome_cases':27194,'outcome_controls':614881,'outcome_ancestry':'European','outcome_genome_build':'GRCh37','exposure_beta_unit_note':'The raw metadata do not state the serum-urate unit; estimates are per one unit on the published urate scale.','outcome_beta_unit_note':'Gout summary-statistic beta is treated as log odds, consistent with case-control GWAS convention; the metadata do not explicitly label the scale.'},'primary':{},'sensitivity':[],'xdh_locus':{}}
primary_inst=clump(exp,5e-8,1_000_000)
h,unmatched=harmonize(primary_inst)
h=h[(h.urate_se>0)&(h.gout_se>0)&(h.urate_beta!=0)].reset_index(drop=True)
h.to_csv('/app/analysis/mr_harmonized_primary.tsv',sep='\t',index=False)
primary_inst.to_csv('/app/analysis/mr_instruments_primary.tsv',sep='\t',index=False)
results['data']['urate_instruments_before_clumping']=int((exp.p<5e-8).sum())
results['data']['urate_instruments_after_1Mb_clumping']=len(primary_inst)
results['data']['unmatched_instruments']=unmatched
results['data']['harmonized_instruments']=len(h)
results['primary']={'ivw':ivw(h),'weighted_median':weighted_median(h),'mr_egger':egger(h),'leave_one_out':leave_one_out(h),'urate_instruments_with_gout_p_lt_5e_8':int((h.gout_p<5e-8).sum()),'direction_concordant_significant_pairs':int(((np.sign(h.urate_beta)==np.sign(h.gout_beta))&(h.gout_p<5e-8)).sum())}
# Positive-control top urate locus (SLC2A9) and XDH-body lead.
results['positive_control_top_urate_locus']=h.sort_values('urate_p').iloc[0].to_dict()
# Sensitivity grid.
for pthr in [5e-8,1e-6]:
 for dist in [500_000,1_000_000]:
  inst=clump(exp,pthr,dist); hh,un=harmonize(inst); hh=hh[(hh.urate_se>0)&(hh.gout_se>0)&(hh.urate_beta!=0)].reset_index(drop=True)
  results['sensitivity'].append({'p_threshold':pthr,'clump_distance_bp':dist,'n_instruments':len(hh),'unmatched':un,'ivw':ivw(hh)})
# Additional controls on primary set.
controls={}
controls['exclude_MHC_chr6_25_33Mb']=ivw(h[~((h.chromosome==6)&(h.base_pair_location>=25_000_000)&(h.base_pair_location<=33_000_000))])
controls['exclude_palindromic']=ivw(h[~(((h.effect_allele=='A')&(h.other_allele=='T'))|((h.effect_allele=='T')&(h.other_allele=='A'))|((h.effect_allele=='C')&(h.other_allele=='G'))|((h.effect_allele=='G')&(h.other_allele=='C')))])
controls['eaf_difference_lt_0_2']=ivw(h[(h.urate_eaf-h.gout_eaf).abs()<0.2])
controls['exclude_top_10_urate_loci']=ivw(h.sort_values('urate_p').iloc[10:])
results['controls']=controls
# XDH body evidence from the unfiltered regional files.
ux=pd.read_csv('/app/analysis/urate_XDH_region.tsv',sep='\t'); gx=pd.read_csv('/app/analysis/gout_XDH_region.tsv',sep='\t')
ux=ux[(ux.base_pair_location>=31557187)&(ux.base_pair_location<=31637581)].copy(); ux['p']=pd.to_numeric(ux.p_value)
gx=gx[(gx.base_pair_location>=31557187)&(gx.base_pair_location<=31637581)].copy(); gx['p']=pd.to_numeric(gx.p_value)
ulead=ux.sort_values('p').iloc[0]; glead=gx.sort_values('p').iloc[0]
# Look up the urate lead in the gout regional file by position/alleles.
match=gx[(gx.base_pair_location==ulead.base_pair_location)]
results['xdh_locus']={'grch37_gene_body':'2:31557187-31637581','urate_min_p':float(ulead.p),'urate_lead':{k:(ulead[k].item() if hasattr(ulead[k],'item') else ulead[k]) for k in ['base_pair_location','effect_allele','other_allele','beta','standard_error','variant_id']},'gout_min_p':float(glead.p),'gout_lead':{k:(glead[k].item() if hasattr(glead[k],'item') else glead[k]) for k in ['base_pair_location','effect_allele','other_allele','beta','standard_error','rs_id']},'gout_at_urate_lead':match.to_dict(orient='records')}
json.dump(results,open('/app/analysis/mr_results.json','w'),indent=2,default=str)
print(json.dumps(results,indent=2,default=str))
