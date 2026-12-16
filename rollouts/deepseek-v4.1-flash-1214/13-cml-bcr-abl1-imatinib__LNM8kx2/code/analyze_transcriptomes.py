import json,gzip,re,numpy as np,pandas as pd
from scipy import stats

def metadata(path,libprefix):
 out=[]
 for gsm,lines in json.load(open(path)):
  d={}; desc=''
  for l in lines:
   if l.startswith('!Sample_description = '):
    v=l.split(' = ',1)[1]
    if v.startswith('Library name:'): d['library']=v.split(':',1)[1].strip()
    else: desc+=' '+v
   elif l.startswith('!Sample_characteristics_ch1 = '):
    v=l.split(' = ',1)[1]
    if ': ' in v:
     k,x=v.split(': ',1); d[k]=x
   elif l.startswith('!Sample_title = '): d['title']=l.split(' = ',1)[1]
  d['gsm']=gsm; d['description']=desc.strip()
  if d.get('library','').startswith(libprefix):out.append(d)
 return out

def read_counts(path):
 d=pd.read_csv(path,sep='\t')
 d['gene']=d['gene'].astype(str).str.upper()
 return d.groupby('gene').sum(numeric_only=True)

def logcpm(d,samples):
 x=d[samples].astype(float); lib=x.sum(axis=0); return np.log2(x.div(lib,axis=1)*1e6+1),lib

def bh(p):
 p=np.asarray(p); n=len(p); o=np.argsort(p); q=np.empty(n); q[o]=np.minimum(1,np.minimum.accumulate((p[o]*n/np.arange(1,n+1))[::-1])[::-1]); return q

def welch(a,b):
 return stats.ttest_ind(a,b,axis=1,equal_var=False).statistic

def effect_stats(x,c1,c2):
 fc=(x[c1].mean(axis=1)-x[c2].mean(axis=1)); p=stats.ttest_ind(x[c1],x[c2],axis=1,equal_var=False).pvalue
 return pd.DataFrame({'effect':fc,'p':p,'fdr':bh(p)},index=x.index)

def paired_stats(x,lib,contrast,base,gene_keep):
 pairs=[]
 for pat in sorted(set(lib.patient)):
  a=contrast(pat); b=base(pat)
  if a in x and b in x:pairs.append((b,a,pat))
 vals=[]
 for b,a,pat in pairs:
  s=[]
  for g in gene_keep:
   s.append(x.loc[g,a]-x.loc[g,b])
  vals.append(s)
 V=np.array(vals)
 mean=V.mean(0); sd=V.std(0,ddof=1); t=mean/(sd/np.sqrt(len(pairs))); p=2*stats.t.sf(abs(t),df=len(pairs)-1)
 return pd.DataFrame({'effect':mean,'t':t,'p':p,'fdr':bh(p),'n_pairs':len(pairs)},index=gene_keep)

def zscore_df(x):
 return x.sub(x.mean(axis=1),axis=0).div(x.std(axis=1).replace(0,np.nan),axis=0)

def signature_score(z,up,down):
 return z.loc[up].mean(axis=0)-z.loc[down].mean(axis=0)

def main():
 out={}
 # Human paired ex vivo
 hm=metadata('GSE303378_human_metadata.json','S12077')
 hd=read_counts('GSE303378_Human_raw_counts.tsv.gz'); hs=[x['library'] for x in hm]; hx,hlib=logcpm(hd,hs)
 lib=pd.DataFrame(hm).set_index('library')
 # standardize treatment labels from characteristics; GTEx name is in treatment field as BM/IMA
 hbase={x['library']:x['library'] for x in hm if x.get('treatment')=='BM' and 'untreated' in x['title'].lower()}
 hima={x['library']:x['library'] for x in hm if x.get('treatment')=='IMA'}
 hp=[]
 for a in sorted(hima):
  m={x['library']:x for x in hm if x['title'].split(',')[1].strip() in []} # unused
 # derive Patient N from title/Library names mapping
 bypat={}
 for x in hm:
  m=re.search(r'Patient\s+(\d+)',x['title']); 
  if m:bypat.setdefault(m.group(1),{})[x['treatment']]=x['library']
 hpairs=[(z['BM'],z['IMA'],p) for p,z in sorted(bypat.items()) if 'BM' in z and 'IMA' in z]
 # normalize paired logFC using common all-sample library normalization already in hx
 keep=[g for g in hx.index if (hd.loc[g,hs]>=10).sum()>=12]
 vals=np.array([[hx.loc[g,a]-hx.loc[g,b] for g in keep] for b,a,p in hpairs]); mean=vals.mean(0); sd=vals.std(0,ddof=1); t=mean/(sd/np.sqrt(len(hpairs))); p=2*stats.t.sf(abs(t),5-1)
 human=pd.DataFrame({'effect_IMA_minus_BM':mean,'t':t,'p':p,'fdr':bh(p)},index=keep).sort_values('effect_IMA_minus_BM')
 out['human_paired']={'n_pairs':len(hpairs),'pairs':[x[2] for x in hpairs],'genes_tested':len(keep),'FDR05':int((human.fdr<.05).sum()),'ABL1':human.loc['ABL1'].to_dict() if 'ABL1' in human.index else None,'BCR':human.loc['BCR'].to_dict() if 'BCR' in human.index else None}
 human.to_csv('human_imatinib_paired.tsv',sep='\t')
 # Mouse independent groups
 mm=metadata('GSE303378_mouse_metadata.json','S12076'); md=read_counts('GSE303378_Mouse_raw_counts.tsv.gz'); ms=[x['library'] for x in mm]; mx,mlib=logcpm(md,ms)
 wt=[x['library'] for x in mm if x.get('genotype')=='non-transgenic, WT']
 vh=[x['library'] for x in mm if x.get('genotype')=='p210BCR/ABL' and x.get('treatment')=='VH']
 ima=[x['library'] for x in mm if x.get('genotype')=='p210BCR/ABL' and x.get('treatment')=='IMA']
 yg={x.get('external_name') for x in json.load(open('mouse_chrY_genes.json')) if x.get('external_name')}; yg={x.upper() for x in yg}
 keepm=[g for g in mx.index if g not in yg and (md.loc[g,wt+vh+ima]>=10).sum()>=6]
 disease=effect_stats(mx.loc[keepm],vh,wt); drug=effect_stats(mx.loc[keepm],ima,vh)
 # score signature built only from VH vs WT; imatinib samples are held out for scoring
 up=list(disease.sort_values('effect',ascending=False).head(100).index); down=list(disease.sort_values('effect').head(100).index)
 zd=zscore_df(mx.loc[keepm,wt+vh+ima]); score=signature_score(zd,up,down)
 sc=pd.DataFrame({'group':['WT']*len(wt)+['BCR_ABL_VH']*len(vh)+['BCR_ABL_IMA']*len(ima),'score':list(score[wt])+list(score[vh])+list(score[ima])},index=wt+vh+ima)
 compare_rev=stats.ttest_ind(score[ima],score[vh],equal_var=False); compare_d=stats.ttest_ind(score[vh],score[wt],equal_var=False)
 # cross-species effect correlation on common uppercase gene symbols
 common=sorted(set(human.index)&set(disease.index)); hh=human.loc[common,'effect_IMA_minus_BM']; md_e=disease.loc[common,'effect']; md_drug=drug.loc[common,'effect']
 out['mouse']={'n_WT':len(wt),'n_VH':len(vh),'n_IMA':len(ima),'genes_tested':len(keepm),'disease_FDR05':int((disease.fdr<.05).sum()),'imatinib_vs_VH_FDR05':int((drug.fdr<.05).sum()),'signature_up_n':len(up),'signature_down_n':len(down),'score_WT_mean':float(score[wt].mean()),'score_VH_mean':float(score[vh].mean()),'score_IMA_mean':float(score[ima].mean()),'signature_VH_vs_WT_p':float(compare_d.pvalue),'signature_VH_vs_IMA_p':float(compare_rev.pvalue)}
 out['cross_species']={'common_genes':len(common),'spearman_human_IMA_effect_vs_mouse_BCR_disease_effect':float(stats.spearmanr(hh,md_e).statistic),'spearman_human_IMA_effect_vs_mouse_imatinib_VH_effect':float(stats.spearmanr(hh,md_drug).statistic)}
 disease.to_csv('mouse_BCR_vs_WT.tsv',sep='\t'); drug.to_csv('mouse_IMA_vs_VH.tsv',sep='\t'); sc.to_csv('mouse_signature_scores.tsv',sep='\t')
 # human transfer test: z genes in human, same mouse top up/down symbols that map
 humap=sorted(set(human.index)&set(up+down)); hu=zscore_df(hx.loc[humap,hs]); us=[g for g in up if g in hu.index]; ds=[g for g in down if g in hu.index]
 hscore=signature_score(hu,us,ds); hdiff=np.array([hscore[a]-hscore[b] for b,a,p in hpairs]); ht=stats.ttest_1samp(hdiff,0)
 out['human_transfer']={'mapped_up':len(us),'mapped_down':len(ds),'mean_score_change_IMA_minus_BM':float(hdiff.mean()),'paired_t':float(ht.statistic),'paired_p':float(ht.pvalue),'changes':[float(x) for x in hdiff]}
 json.dump(out,open('transcriptome_results.json','w'),indent=2)
 print(json.dumps(out,indent=2))
if __name__=='__main__':main()
